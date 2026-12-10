# Baseline: a language model alone decides germline referral from the same masked case-report notes.
# Any OpenAI-compatible endpoint (vLLM on Sol: scripts/sol_llm_referral.sbatch, or Ollama on a laptop):
#   LLM_ENDPOINT=http://127.0.0.1:11434/v1/chat/completions LLM_MODEL=qwen2.5:7b-instruct \
#       python evaluation/eval_llm_referral.py --half dev
#   LLM_OFFLINE=1 python evaluation/eval_llm_referral.py --half dev      # replies from the cache only
# Writes results/oncology/llm_referral/notes_<half>_<model>.csv and .md, compared with the system's
# results/oncology/predisposition_<half>_cases.csv (evaluation/eval_predisposition.py notes) when present.
import _paths  # noqa: F401  (repository root on sys.path)
import argparse
import json
import os
import re
import time
from pathlib import Path

import numpy as np
import pandas as pd

from eval_predisposition import DATA, FRESH, auc, boot, records
from hoofbeats import cancer_sets as cs
from hoofbeats.evaluate import table
from hoofbeats.llm import MedGemma, chat_many

MODEL = os.environ.get("LLM_MODEL", "Qwen/Qwen2.5-7B-Instruct")
ENDPOINT = os.environ.get("LLM_ENDPOINT", "http://127.0.0.1:8000/v1/chat/completions")
OFFLINE = os.environ.get("LLM_OFFLINE") == "1"
SYSTEM = "You are a clinical cancer geneticist. Answer with one JSON object and nothing else."
PROMPT = """Below is a clinical case report. Decide whether this patient should be referred for germline genetic \
testing for a hereditary cancer predisposition syndrome, as a genetics service would from this information alone.

Reply as JSON: {{"refer": true or false, "probability": the chance (0 to 1) that germline testing would find a \
pathogenic variant in a cancer predisposition gene, "reason": one sentence}}

Case report:
{note}"""


def without_masked(text: str) -> tuple[str, int]:
    # sentences holding a masked name are dropped: "[masked] syndrome" would tell a model what the rules reader ignores
    sents = re.split(r"(?<=[.!?])\s+", text)
    keep = [s for s in sents if "[masked]" not in s]
    return " ".join(keep), len(sents) - len(keep)


def parse(reply: str) -> dict:
    m = re.search(r"\{.*\}", reply or "", re.S)
    try:
        x = json.loads(m.group(0)) if m else {}
    except json.JSONDecodeError:
        x = {}
    refer = x.get("refer")
    if isinstance(refer, str):
        refer = refer.strip().lower() in ("true", "yes")
    try:
        p = min(1.0, max(0.0, float(x.get("probability"))))
    except (TypeError, ValueError):
        p = np.nan
    return {"llm_refer": bool(refer) if refer is not None else np.nan, "llm_probability": p,
            "llm_reason": str(x.get("reason", ""))[:300], "parsed": refer is not None}


def main():
    p = argparse.ArgumentParser(description="language-model-only germline referral on the case-report notes")
    p.add_argument("--half", choices=["dev", *FRESH], default="dev",
                   help="dev or a fresh set (the model is not tuned, so a fresh set may be used)")
    p.add_argument("--masked", choices=["drop", "keep"], default="drop",
                   help="drop sentences with a masked name (default), or keep the [masked] tokens")
    p.add_argument("--limit", type=int)
    p.add_argument("--workers", type=int, default=8)
    p.add_argument("--out", default="results/oncology/llm_referral")
    a = p.parse_args()

    notes = []
    for x in records(a.half):
        if a.limit and len(notes) >= a.limit:
            break
        text = cs.mask(x["text"])
        dropped = 0
        if a.masked == "drop":
            text, dropped = without_masked(text)
        who = ", ".join(str(v) for v in (f"age {x['age']:g}" if isinstance(x.get("age"), (int, float)) else x.get("age"),
                                         x.get("sex")) if v)
        notes.append({"case": x["id"], "paper": x.get("paper") or x["id"], "group": "syndrome" if x["label"] else "other tumour", "label": x["label"] or "",
                      "cue": bool(cs.cues(x["text"])), "dropped_sentences": dropped,
                      "prompt": PROMPT.format(note=(f"({who}) " if who else "") + text)})
    if not notes:
        raise SystemExit(f"no notes for --half {a.half} in {DATA}")
    llm = MedGemma(MODEL, ENDPOINT, max_new_tokens=400, timeout=300, cache_dir="results/llm_cache",
                   extra={"response_format": {"type": "json_object"}}, offline=OFFLINE)
    t0 = time.time()
    replies = chat_many(llm, [{"user": n["prompt"], "system": SYSTEM} for n in notes], a.workers)
    df = pd.DataFrame([{**{k: v for k, v in n.items() if k != "prompt"}, **parse(r)} for n, r in zip(notes, replies)])
    slug = re.sub(r"[^A-Za-z0-9.]+", "-", MODEL).strip("-")
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    df.to_csv(out / f"notes_{a.half}_{slug}.csv", index=False)

    system = Path("results/oncology", f"predisposition_{a.half}_cases.csv")
    if system.exists():
        sy = pd.read_csv(system)[["id", "tier", "refer"]].rename(columns={"id": "case", "refer": "system_refer"})
        df = df.merge(sy, on="case", how="inner")       # the notes the system scored (relabelled notes are left out there)
    ok = df[df.parsed]

    def rates(d, col):
        s, o = d[d.group == "syndrome"], d[d.group != "syndrome"]
        m_s, m_o = s[col].astype(bool), o[col].astype(bool)
        a1, b1 = boot(m_s, s.label), boot(~m_o, o.paper)
        return (f"{100 * m_s.mean():.1f} ({100 * a1[0]:.1f} to {100 * a1[1]:.1f})",
                f"{100 * (1 - m_o.mean()):.1f} ({100 * b1[0]:.1f} to {100 * b1[1]:.1f})")

    rows = []
    for name, d in (("all notes", ok), ("syndrome notes without a cue, all other notes", ok[(ok.group != "syndrome") | ~ok.cue])):
        rows.append([f"{MODEL} alone ({name})", *rates(d, "llm_refer")])
        if "tier" in d:
            d = d.dropna(subset=["tier"])
            rows.append([f"tier 1, same notes ({name})", *rates(d.assign(t1=d.tier.eq("criteria")), "t1")])
            rows.append([f"tiers 1 and 2, same notes ({name})", *rates(d, "system_refer")])
    syn, oth = ok[ok.group == "syndrome"], ok[ok.group != "syndrome"]
    md = "\n\n".join([
        f"# Language model alone: germline referral on the {a.half} notes ({time.strftime('%Y-%m-%d')})",
        f"{MODEL}, prompt in evaluation/eval_llm_referral.py, temperature from the server's generation config. "
        f"{len(df)} notes, {int(df.parsed.sum())} replies parsed. Masked names: {a.masked}"
        + (f" (sentences with a masked name dropped; median {df.dropped_sentences.median():.0f} per syndrome note)"
           if a.masked == "drop" else "") + f". {time.time() - t0:.0f} s. Intervals: 95% bootstrap over syndromes "
        "(sensitivity) and papers (specificity).",
        table(["referral", "sensitivity % (95% CI)", "specificity % (95% CI)"], rows),
        f"AUC of the model's probability: {auc(syn.llm_probability.dropna(), oth.llm_probability.dropna()):.2f}. "
        "The model may have read these published case reports in training, which favours it."])
    (out / f"notes_{a.half}_{slug}.md").write_text(md + "\n")
    print(md)


if __name__ == "__main__":
    main()
