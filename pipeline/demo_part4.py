"""Part 4 pipeline for one case: Stage 1 -> ranking -> evidence pack -> explanation (model, else template)
-> checks -> suggested tests (Part 3). Saves results/part4_demo.json for review_app.py.

    python pipeline/demo_part4.py examples/marfan_note.json [--drop HP:0002616 ...] [--results results/part4_results.json]
    --results: test results entered by the clinician, [{"test": ..., "result": "positive"/"negative", "details": ...}]
    model: LLM_ENDPOINT, LLM_MODEL, PROMPT_VERSION (default v3); LLM_OFFLINE=1 uses saved replies only
    Stage 1: STAGE1_ENDPOINT (a local chat URL) adds the LLM reader of configs/stage1_v1.json to rules + numbers;
    unset, or if the reader fails, Stage 1 reads with rules + numbers only
    images: VISION_MODEL (+ VISION_ENDPOINT) names a local vision model that describes them (Stage A); without one
    the images are kept with the case but not described. VISION_API_KEY, VISION_EXTRA (JSON added to each request)
    and VISION_IMAGES_PER_CALL (default 2: a case's images go to the model together) configure it.
    Online demo (PUBLIC_DEMO=1): with GEMINI_API_KEY set and no VISION_MODEL, Gemini (free tier) describes the
    images. A model that is not on this computer is only used when PUBLIC_DEMO=1, since the demo holds no real
    patient data; real patients' images go to a local model (Sol, or a hospital machine) only
"""
import _paths  # noqa: F401  (repository root on sys.path)
import argparse, json, os, re, sys, traceback
import numpy as np
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace
from hoofbeats.__main__ import load_kb
from hoofbeats.data import Extractor, load_phenopackets
from hoofbeats.intake import load_case
from hoofbeats.llm import MedGemma, require_local
from hoofbeats.model import Case, Ranking, explain
import grounding as g
from hoofbeats.workup import CALIB_IN, CALIB_T, ranker_probs
MAX_TOKENS = int(os.environ.get("LLM_MAX_TOKENS", "1500"))   # same in pipeline/llm_part4.py and pipeline/walkthrough_part4.py (cache key)

ap = argparse.ArgumentParser()
ap.add_argument("case", nargs="?", default="examples/marfan_note.json")
ap.add_argument("--drop", nargs="*", default=[], help="HPO ids the clinician removed")
ap.add_argument("--results", default=None, help="JSON file with test results entered by the clinician")
ap.add_argument("--k", type=int, default=3)
ap.add_argument("--out", default="results/part4_demo.json", help="where to save the result; temporary files go next to it")
a = ap.parse_args()
OUT, WORK = Path(a.out), Path(a.out).parent
WORK.mkdir(parents=True, exist_ok=True)

r = load_kb(SimpleNamespace(kb="data/kb", common=os.environ.get("COMMON_PROFILES", "data/kb/common_profiles.json"), common_hpo=os.environ.get("COMMON_HPO"), prior_weight=1.0, absent_weight=0.5, absent_min_freq=0.8,
                            use_onset=False, use_sex=False))
ext = Extractor(r.ont)
# rare diseases are always ranked on a knowledge base without common diseases, so the combined ranker (fitted on rare
# diseases only) still orders them when common-disease profiles are loaded; the common list comes from r
RC = r if not r.db.prior else load_kb(SimpleNamespace(kb="data/kb", common="none", prior_weight=1.0, absent_weight=0.5,
                                                      absent_min_freq=0.8, use_onset=False, use_sex=False))
try:
    from hoofbeats.workup import done_texts, load_workupper, ranker_probs, workup_json
    wk = load_workupper(r, "data/kb")             # Part 3; None if the test data is not downloaded
    wk_rare = wk if RC is r else load_workupper(RC, "data/kb")
except Exception as e:
    print(f"[part4] test suggestions unavailable: {e}")
    wk = wk_rare = None


def load_combined():
    # the diseases are ordered by the combined ranker (hoofbeats/similar.py: the ranker + how well the findings match
    # each disease's profile + published patients with the disease) and its % is calibrated for it (CombinedRanker.CALIB).
    # The explanations still list each finding's likelihood ratio from the ranker. RANKING=original: the ranker alone.
    # Its weights were chosen for rare diseases, so it ranks only the rare list (on RC); common diseases use the ranker.
    if os.environ.get("RANKING", "combined") != "combined":
        return None
    try:
        from hoofbeats import model as _model
        from hoofbeats.similar import CombinedRanker, load_library
        src = os.environ.get("LIBRARY") or next((p for p in ("data/kb/patient_library.json.gz", "data/phenopacket-store")
                                                 if Path(p).exists()), "")
        found = (load_library(src) if src.endswith(".json.gz") else load_phenopackets(src)) if src else []
        keep = _model.SERIES_PRIOR
        try:
            rc = load_kb(SimpleNamespace(kb="data/kb", common="none", prior_weight=1.0, absent_weight=0.5,
                                         absent_min_freq=0.8, use_onset=False, use_sex=False,
                                         series_prior=CombinedRanker.SERIES))
        finally:
            _model.SERIES_PRIOR = keep
        lib = [c for c in found if c.present and any(t in rc.db.names for t in c.truth)]
        if lib and rc.diseases == RC.diseases:
            return CombinedRanker(rc, lib)
        print("[part4] combined ranker unavailable (no patient library); using the ranker")
    except Exception as e:
        print(f"[part4] combined ranker unavailable ({type(e).__name__}: {e}); using the ranker")
    return None


CR = load_combined()
CALIB = CR.CALIB if CR is not None else (CALIB_T, CALIB_IN)
CALIB_COMMON = (CALIB_T, CALIB_IN)

VERSION = os.environ.get("PROMPT_VERSION", "v3")
make_prompt = {"v1": g.make_prompt, "v2": g.make_prompt_v2, "v3": g.make_prompt_v3}[VERSION]
llm = MedGemma(os.environ.get("LLM_MODEL", "Qwen/Qwen2.5-7B-Instruct"),
               os.environ.get("LLM_ENDPOINT", "http://127.0.0.1:8000/v1/chat/completions"),
               max_new_tokens=MAX_TOKENS, timeout=120, cache_dir="results/llm_cache",
               extra={"response_format": {"type": "json_object"}}, offline=os.environ.get("LLM_OFFLINE") == "1")
from hoofbeats.context import DEFAULT_CONTEXT_MODEL, DEFAULT_CONTEXT_ENDPOINT, VISION_NAMES
main_model = os.environ.get("LLM_MODEL", "Qwen/Qwen2.5-7B-Instruct")
GEMINI_ENDPOINT = "https://generativelanguage.googleapis.com/v1beta/openai/chat/completions"
GEMINI_MODEL = os.environ.get("GEMINI_MODEL", "gemini-3.8-flash")
public_demo = os.environ.get("PUBLIC_DEMO") == "1"
vision_key = os.environ.get("VISION_API_KEY") or None
vision_extra = json.loads(os.environ["VISION_EXTRA"]) if os.environ.get("VISION_EXTRA") else {}
if os.environ.get("VISION_MODEL"):
    vision_model = os.environ["VISION_MODEL"]
    vision_endpoint = os.environ.get("VISION_ENDPOINT", "http://127.0.0.1:8000/v1/chat/completions")
elif VISION_NAMES.search(main_model):
    vision_model = main_model
    vision_endpoint = os.environ.get("LLM_ENDPOINT", "http://127.0.0.1:8000/v1/chat/completions")
elif public_demo and os.environ.get("GEMINI_API_KEY"):           # online demo: Gemini's free tier (public data only)
    vision_model, vision_endpoint = GEMINI_MODEL, GEMINI_ENDPOINT
    vision_key = vision_key or os.environ["GEMINI_API_KEY"]
    vision_extra = vision_extra or {"reasoning_effort": "low"}  # Gemini 3 always thinks; keep it short
else:
    vision_model, vision_endpoint = DEFAULT_CONTEXT_MODEL, DEFAULT_CONTEXT_ENDPOINT
describer = MedGemma(vision_model, vision_endpoint, max_new_tokens=4096, timeout=float(os.environ.get("VISION_TIMEOUT", "300")),
                     vision=True, api_key=vision_key,
                     extra=vision_extra, cache_dir="results/llm_cache",
                     offline=os.environ.get("VISION_OFFLINE", os.environ.get("LLM_OFFLINE", "")) == "1")
IMAGES_PER_CALL = int(os.environ.get("VISION_IMAGES_PER_CALL", "2"))
# images of a real patient never leave this computer: a remote image model is only used in the public demo
REMOTE_BLOCKED = not describer.is_local and not public_demo

IMAGES = {"described_by": None, "note": ""}


def stage1_llm_reader():
    # STAGE1_ENDPOINT (a local OpenAI-compatible chat URL, e.g. http://127.0.0.1:8000/v1/chat/completions) turns on
    # the Stage 1 LLM reader, built as `python -m hoofbeats diagnose --llm-endpoint ...` builds it (stage1_reader:
    # configs/stage1_v1.json, reply cache results/llm_cache, require_local). Unset: rules + numbers only, as before.
    # The values below are the CLI's defaults, so replies cached by the CLI are reused (they are part of the cache key)
    endpoint = os.environ.get("STAGE1_ENDPOINT")
    if not endpoint:
        return None
    from hoofbeats.__main__ import stage1_reader
    cli = SimpleNamespace(kb="data/kb", stage1_config="configs/stage1_v1.json", llm_model=None, prompt_version=None,
                          chooser_version=None, llm=False, llm_endpoint=endpoint, llm_key_env=None, llm_vision="auto",
                          llm_extra=None, llm_cache="results/llm_cache", llm_offline=False, json_mode=False,
                          llm_max_tokens=2048, llm_rpm=None, dry_run=False, llm_timeout=600, llm_workers=32)
    try:
        reader, _ = stage1_reader(cli, r.ont)
        require_local(reader.llm)
        return reader
    except (Exception, SystemExit) as e:                  # stage1_reader exits when torch/transformers are missing
        print(f"[llm] warning: Stage 1 LLM reader not available ({e}); reading with rules + numbers only",
              file=sys.stderr)
        return None


STAGE1 = {"reader": stage1_llm_reader(), "ran": False}


def read_case(path, **kw):
    # Stage 1 on a case file, with the LLM reader when STAGE1_ENDPOINT gave one; if it fails while reading (server
    # down, bad reply), warn and read the case again with rules + numbers only
    if STAGE1["reader"] is not None:
        try:
            c = load_case(path, r.ont, ext, disease_names=r.db.names, llm_reader=STAGE1["reader"], **kw)
            STAGE1["ran"] = True
            return c
        except Exception as e:
            print(f"[llm] warning: Stage 1 LLM reader failed ({type(e).__name__}: {e}); "
                  "reading with rules + numbers only", file=sys.stderr)
            STAGE1["ran"] = False
    return load_case(path, r.ont, ext, disease_names=r.db.names, **kw)


def vision_problem(e) -> str:
    # a short reason for the clinician, without the endpoint's details
    msg = str(e)
    if "cannot reach" in msg or "connection" in msg.lower():
        return ("no image model is running here. In the online demo, the app's GEMINI_API_KEY secret turns on "
                "Gemini; elsewhere, start a local model (Ollama, or vLLM on Sol).")
    if "HTTP 401" in msg or "HTTP 403" in msg:
        return "the image model refused the API key (check the GEMINI_API_KEY secret)."
    if "HTTP 429" in msg:
        return "the image model's free limit was reached; try again in a minute."
    if "no reply within" in msg:
        return "the image model did not answer in time."
    return f"the image model gave an error ({type(e).__name__})."

def load(path):
    raw = json.loads(Path(path).read_text()) if Path(path).suffix == ".json" else {}
    if "case_id" not in raw:
        return load_phenopackets(path)[0]                               # phenopacket
    if raw.get("images") and public_demo and describer is not None and not describer.is_local \
            and r.policy == "open" and raw.get("policy") != "open" and not (raw.get("details") or {}).get("ehr"):
        # demo cases hold no patient data, so they may go to the online image model; the copy keeps image paths
        base = Path(path).resolve().parent
        imgs = [{**x, "path": str(base / x["path"])} if isinstance(x, dict) and x.get("path") else
                str(base / x) if isinstance(x, str) else x for x in raw["images"]]
        raw = {**raw, "policy": "open", "images": imgs}
        path = WORK / "_case_open.json"
        path.write_text(json.dumps(raw))
    if raw.get("images") and describer is not None and REMOTE_BLOCKED:
        IMAGES["note"] = (f"The image model ({describer.endpoint}) is not on this computer, and images are only sent "
                          "to an online model in the public demo; the images were not described.")
    elif raw.get("images") and describer is not None:                   # images described first, then Stage 1
        try:
            c = read_case(path, describer=describer, images_per_call=IMAGES_PER_CALL)
            text = (c.meta.get("described") or {}).get("text")
            IMAGES.update(described_by=describer.model if text else None,
                          note="" if text else "The image model gave no description for these images.")
            return c
        except Exception as e:
            print("[vision] " + traceback.format_exc().rstrip().replace("\n", "\n[vision] "), file=sys.stderr)
            IMAGES["note"] = "The images were not described: " + vision_problem(e)
    if raw.get("images"):                                               # no image model here: keep the images
        IMAGES["note"] = IMAGES["note"] or "No image model is running here, so the images are saved but not described."
        tmp = WORK / "_case_without_images.json"
        tmp.write_text(json.dumps({k: v for k, v in raw.items() if k != "images"}))
        return read_case(str(tmp))
    return read_case(path)                                              # note / case file -> findings (Stage 1)


ALONE = {}     # combined ranking: each shown disease's place on the findings alone (the ranker), and the ranker's first


def analyse(path, drop):
    case = load(path)
    if drop:                                                            # findings the clinician removed
        case = Case(case.case_id, [f for f in case.findings if r.ont.resolve(f.hpo_id) not in drop],
                    case.truth, case.genes, case.source_pmids, case.meta)
    ex = frozenset(case.source_pmids)                                   # leakage control
    ranking = alone = RC.score(case, ex)
    if CR is not None:                         # genes only count once a test result is entered, as for the ranker
        ranking = CR.ranking(case if RC.use_genes else replace(case, genes=[]), ex)
    calibrated = ranker_probs(ranking, CALIB) if wk is not None else None
    rare, common = [], []
    for d, _, p in ranking.top(400):
        (common if d in RC.db.prior else rare).append((d, p))
    cranking, cal_common = ranking, None
    if RC is not r:                            # common diseases: the ranker on the knowledge base with their profiles
        cranking = r.score(case, ex)
        common = [(d, p) for d, _, p in cranking.top(400) if d in r.db.prior]
        cal_common = ranker_probs(cranking, CALIB_COMMON) if wk is not None else None
    lists = {"rare": rare[:a.k], "common": common[:a.k]}
    ALONE.clear()
    if CR is not None:
        # safety net: the disease the findings alone put first is always shown, even when published patients and
        # profiles move it down (a disease with no published patient gets no help from them)
        place = {d: i + 1 for i, d in enumerate(alone.diseases[j] for j in alone.order)}
        first = alone.diseases[alone.order[0]]
        if first not in dict(lists["rare"]):
            lists["rare"].append((first, float(ranking.probs[RC.d_index[first]])))
        ALONE.update({d: place[d] for d, _ in lists["rare"]}, first=first)
    tests = {"diseases": {}, "separate": []}
    if wk is not None:
        shown = [d for lst in lists.values() for d, _ in lst]
        case.meta["done_texts"] = done_texts(path)
        if RC is r:
            w = workup_json(wk.build(case, ranking, ex, len(shown), 3, calib=CALIB, shown=shown))
            tests = {"diseases": {x["id"]: x for x in w["diseases"]}, "separate": w["separate"],
                     "virtual_panel": w.get("virtual_panel")}
        else:                                  # each list's tests from its own ranking
            rare_shown, common_shown = [d for d, _ in lists["rare"]], [d for d, _ in lists["common"]]
            w = workup_json(wk_rare.build(case, ranking, ex, len(rare_shown), 3, calib=CALIB, shown=rare_shown))
            tests = {"diseases": {x["id"]: x for x in w["diseases"]}, "separate": w["separate"],
                     "virtual_panel": w.get("virtual_panel")}
            if common_shown:
                wc = workup_json(wk.build(case, cranking, ex, len(common_shown), 3, calib=CALIB_COMMON,
                                          shown=common_shown))
                tests["diseases"].update({x["id"]: x for x in wc["diseases"] if x["id"] in common_shown})

    def prob(d, p):
        if RC is not r and d in r.db.prior:
            return float(cal_common[r.d_index[d]]) if cal_common is not None else p
        return float(calibrated[RC.d_index[d]]) if calibrated is not None else p
    ctx = {"rare": (RC, ranking, CALIB), "common": (r, cranking, CALIB_COMMON if RC is not r else CALIB)}
    return case, ex, ranking, lists, tests, prob, ctx


dropped = {r.ont.resolve(h) for h in a.drop}
case_path = a.case
followup = None
results = json.loads(Path(a.results).read_text()) if a.results and Path(a.results).exists() else []
if results and Path(a.case).suffix == ".json" and "case_id" in json.loads(Path(a.case).read_text()):
    # Part 3's follow-up: read the results, turn them into findings, and analyse the merged case again
    from hoofbeats.followup import interpret, merge
    c0, ex0, rk0, lists0, tests0, prob0, _ = analyse(a.case, dropped)
    before = {"top": [{"id": d} for lst in lists0.values() for d, _ in lst], "tests": tests0}
    terms, genes, negative, rows = interpret(wk, before, c0, ex0, results)
    orig = json.loads(Path(a.case).read_text())
    merged = merge(orig, {"test_results": results}, Path(a.case).parent.resolve(), Path(a.case).parent.resolve())
    merged["hpo_terms"] = list(merged.get("hpo_terms") or []) + terms
    merged["genes"] = list(dict.fromkeys(list(merged.get("genes") or []) + genes))
    merged["genes_negative"] = list(dict.fromkeys(list(merged.get("genes_negative") or []) + negative))
    case_path = str(WORK / "part4_followup_case.json")
    Path(case_path).write_text(json.dumps(merged, indent=1))
    r.use_genes = RC.use_genes = bool(merged["genes"])
    followup = {"results": rows, "before": {d: prob0(d, p) for lst in lists0.values() for d, p in lst}}

case, ex, ranking, lists, tests, prob, ctx = analyse(case_path, dropped)
if followup:
    followup["after"] = {d: prob(d, p) for lst in lists.values() for d, p in lst}
    followup["before"] = {d: followup["before"].get(d) for d in set(followup["before"]) | set(followup["after"])}
    # each shown disease's status as `followup` gives it (hoofbeats/followup.py statuses): a gene result classified
    # pathogenic / likely pathogenic confirms, of that gene's diseases, the best-ranked one whose inheritance fits the
    # variant's zygosity ("heterozygous" in the details: a dominant disease); the gene's other diseases fit less
    if wk_rare is not None:
        from hoofbeats.followup import statuses
        names = lambda d: RC.db.names.get(d) or r.db.names.get(d, d)
        after = {"top": [{"id": d, "name": names(d)} for lst in lists.values() for d, _ in lst], "tests": tests}
        st_ = statuses(wk_rare, before, after, rows, followup["after"])
    else:
        st_ = []
    followup["status"] = {x["id"]: {"status": x["status"], "why": x["why"]} for x in st_}
    followup["confirmed"] = [x["id"] for x in st_ if x["status"] == "confirmed"]
    followup["same_gene"] = [x["id"] for x in st_ if x["status"] == "same gene, fits less"]


def explain_with_model(pack, d, p, runner):
    try:
        require_local(llm)
        trace = g.parse_trace(llm.chat(make_prompt(r, d, p, pack, runner)))
    except Exception as e:                                              # server not running, timeout
        print(f"   model not reachable ({type(e).__name__}); using the template explanation")
        trace = {}
    if sum(len(v) for v in trace.values()):
        return trace, "model"
    return g.template_trace(pack), "template"


raw = json.loads(Path(case_path).read_text())
texts = {k: v for k, v in raw.items() if k == "note_text" and isinstance(v, str) and v}
if case.meta.get("image_context") or raw.get("image_context"):      # the imaging report (+ the images' description)
    texts["image_context"] = case.meta.get("image_context") or raw["image_context"]
prov = case.meta.get("provenance", {})
# structured inputs (labs, vitals, terms entered by the clinician) as one more document, one line per value,
# so that their evidence can be shown and highlighted like the note's
lines = list(dict.fromkeys(e["quote"] for h, es in prov.items() if h.startswith("HP:") for e in es
                           if e.get("start") is None and e.get("quote")))
if lines:
    texts["structured_data"] = "\n".join(lines)


def spans_for(hpo_id):
    out = []
    for e in prov.get(hpo_id, []):
        if e.get("field") in texts and e.get("start") is not None:
            out.append({"field": e["field"], "start": e["start"], "end": e["end"], "quote": e["quote"],
                        "cue": e.get("status_cue"), "grounding": e.get("grounding"), "source": e.get("source")})
        elif e.get("quote") and "structured_data" in texts:
            start = texts["structured_data"].find(e["quote"])
            if start >= 0:
                out.append({"field": "structured_data", "start": start, "end": start + len(e["quote"]),
                            "quote": e["quote"], "cue": None, "grounding": e.get("grounding"), "source": e.get("source")})
    return out


def item_json(i):
    d = vars(i) | {"refs": list(i.refs)}
    if i.kind == "patient":
        d["spans"] = spans_for(i.hpo_id)
    return d


def strength(lr):
    # from the finding's own likelihood ratio: the LR in the text is mixed toward 1 by the ranker's finding relevance
    # (p x LR + 1 - p, see LRRanker.relevance), so undo that before comparing with 100 / 10 / 3
    p = getattr(r, "relevance", 1.0)
    lr = (lr - (1 - p)) / p if 0 < p < 1 else lr
    return "very strong" if lr >= 100 else "strong" if lr >= 10 else "moderate" if lr >= 3 else "weak"


def key_points(pack):
    # plain-language summary straight from the evidence pack (no model): the strongest findings that fit,
    # and the usual features that are not recorded
    p_for = {i.hpo_id: i.id for i in pack.values() if i.kind == "patient"}
    fits, missing, against = [], [], []
    for i in pack.values():
        if i.kind != "knowledge":
            continue
        freq = re.search(r"~(\d+)%", i.text)
        name = r.ont.name(r.ont.resolve(i.hpo_id)) if i.hpo_id else ""
        if i.role == "for":
            lr = re.search(r"LR ([\d.]+)", i.text)
            lr = float(lr.group(1)) if lr else 1.0
            fits.append({"finding": name, "freq": int(freq.group(1)) if freq else None, "strength": strength(lr),
                         "lr": lr, "ids": [x for x in (p_for.get(i.hpo_id), i.id) if x],
                         "via": r.ont.name(i.via) if getattr(i, "via", "") else ""})
        elif i.role == "against":                               # evidence that counts against the disease
            lr = re.search(r"LR ([\d.]+)", i.text)
            against.append({"finding": name, "freq": int(freq.group(1)) if freq else None,
                            "lr": float(lr.group(1)) if lr else None, "absent": i.text.startswith("Lacks"),
                            "ids": [x for x in (p_for.get(i.hpo_id), i.id) if x]})
        elif i.role == "missing":
            missing.append({"finding": name, "freq": int(freq.group(1)) if freq else None, "ids": [i.id]})
    fits.sort(key=lambda x: -x["lr"])
    return fits, missing, against


def similar_patient(d):
    # the most similar published patient with this disease (same paper never counts), for the combined ranking;
    # library_patients: how many published patients with it could be compared, findings_rank: its place on the
    # findings alone, added: shown only because the findings alone put it first
    if CR is None or d in r.db.prior:
        return None
    near = CR.similar_patient(case, d) or {}
    lib, j, ok = CR.library, RC.d_index[d], CR.library.allowed(case)
    return {**near, "shared": [r.ont.name(t) for t in near.get("shared", [])],
            "library_patients": int(sum(1 for i, x in zip(lib.pair_case, lib.pair_disease) if x == j and ok[i])),
            "findings_rank": ALONE.get(d), "added": d == ALONE.get("first") and d not in dict(lists["rare"][:a.k])}


details = raw.get("details") or {}
out = {"ranking": "combined" if CR is not None else "ranker", "case": case.case_id, "case_path": a.case, "truth": case.truth, "dropped": sorted(dropped),
       "common_loaded": bool(r.db.prior),
       "common_sources": {"labs": bool(r.db.scope), "symptoms": bool(getattr(r.db, "common_hpo", {}).get("diseases"))},
       "n_rare": len(r.db.names) - len(r.db.prior), "n_common": len(r.db.prior),
       "calibrated": wk is not None,
       "pipeline": {"reader": "rules, number parsing and LLM reader" if STAGE1["ran"] else "rules and number parsing",
                    "kb": "knowledge base HPO " + r.ont.version.rsplit("/", 1)[-1] + ", annotations " + r.db.version},
       "patient": {"age": raw.get("age") if raw.get("age") is not None else details.get("age"), "sex": raw.get("sex") or details.get("sex")},
       "source": {"kind": "clinical note" if "note_text" in texts else "structured record", "texts": texts},
       "findings": [{"hpo_id": r.ont.resolve(f.hpo_id), "name": r.ont.name(r.ont.resolve(f.hpo_id)),
                     "status": f.status.value, "words": f.evidence or ""} for f in case.findings
                    if r.ont.resolve(f.hpo_id)],
       "images": [{"path": x["path"], "modality": x.get("modality", ""), "name": Path(x["path"]).name}
                  for x in raw.get("images") or []],
       "images_described_by": IMAGES["described_by"], "images_note": IMAGES["note"],
       "separate": tests["separate"], "virtual_panel": tests.get("virtual_panel"), "followup": followup, "can_enter_results": "case_id" in json.loads(Path(a.case).read_text()),
       "lists": {}}
for label, lst in lists.items():
    out["lists"][label] = []
    kb, rk, cal = ctx[label]                   # rare list: RC and its ranking; common list: r and the ranker's
    order = [rk.diseases[i] for i in rk.order]
    for n, (d, p) in enumerate(lst, 1):
        runner = order[order.index(d) + 1]
        only = Ranking(rk.diseases, rk.log_scores, rk.probs, np.array([kb.d_index[d]]))
        claims = explain(kb, case, only, 1, ex, max_claims=8)[0][2]
        pack = g.build_pack(kb, case, d, p, ex, runner, claims)
        trace, source = explain_with_model(pack, d, float(ranker_probs(rk, cal)[kb.d_index[d]]), runner)
        kept, removed = g.check_trace(trace, pack, kb, case, [kb.db.names[d], kb.db.names[runner]])
        fits, missing, against = key_points(pack)
        print(f"{label} {n}. {r.db.names[d]} ({d}) {prob(d, p):.1%} | {source} | kept {sum(len(v) for v in kept.values())}, "
              f"removed {len(removed)}")
        out["lists"][label].append({"id": d, "name": r.db.names[d], "probability": prob(d, p), "ranker_score": p,
                                    "rank": order.index(d) + 1,
                                    "profile": "labs" if d in r.db.scope else "symptoms" if d in r.db.prior else None,
                                    "runner_up": runner, "runner_up_name": r.db.names[runner],
                                    "explanation_source": source, "fits": fits, "missing": missing, "against": against,
                                    "pack": [item_json(i) for i in pack.values()], "explanation": kept,
                                    "similar_patient": similar_patient(d),
                                    "removed": removed, "tests": tests["diseases"].get(d)})

if os.environ.get("LIT_HIGHLIGHTS", "1") == "1":       # sentences of the cited papers that report each finding
    from literature_part4 import add_to_lists
    add_to_lists(out, r.ont, ext, exclude=ex)
ONC = {}


def oncology_card(case, ex):
    if os.environ.get("ONCOLOGY_CARD", "1") == "0":
        return None
    from dataclasses import replace
    from hoofbeats import oncology
    if not ONC:
        from hoofbeats.similar import CombinedRanker as C
        from hoofbeats.evaluate import using
        rare = RC
        ONC.update(r=rare, cr=CR, using=using, C=C)
        from hoofbeats.similar import load_library
        src = os.environ.get("LIBRARY") or next((p for p in ("data/kb/patient_library.json.gz", "data/phenopacket-store")
                                                 if Path(p).exists()), "")
        found = (load_library(src) if src.endswith(".json.gz") else load_phenopackets(src)) if src and Path(src).exists() else []
        lib = [c for c in found if c.present and any(t in rare.db.names for t in c.truth)]
        if lib and CR is None:
            ONC["cr"] = C(load_kb(SimpleNamespace(kb="data/kb", common="none", prior_weight=1.0, absent_weight=0.5,
                                                  absent_min_freq=0.8, use_onset=False, use_sex=False,
                                                  series_prior=C.SERIES)), lib)
    rr, cr, C = ONC["r"], ONC["cr"], ONC["C"]
    raw = json.loads(Path(a.case).read_text()) if Path(a.case).suffix == ".json" else {}
    family = oncology.family_meta(raw.get("family_history") or [])
    markers = (case.meta or {}).get("markers") or []
    fam = dict(oncology.FAMILY_RANKER, use_family=True) if family and oncology.FAMILY_RANKER else {}
    if markers and oncology.USE_MARKERS:
        fam["use_markers"] = True
    bare = replace(case, genes=[], meta={**(case.meta or {}), "family": family})

    def order_of(c):
        if cr is None:
            with ONC["using"](rr, **fam):
                return [rr.diseases[i] for i in rr.score(c, ex).order]
        with ONC["using"](cr.r, **C.RANKER, **fam):
            return [cr.r.diseases[i] for i in cr.order(c, ex)]
    order = order_of(bare)
    if cr is not None:
        from hoofbeats import predisposition
        with ONC["using"](cr.r, **C.RANKER, **fam):
            order = predisposition.ranked(cr, bare, ex, predisposition.relatives(bare, family))
    x = oncology.check(rr, bare, order, ex, 10, family, markers)
    cps = oncology.predisposition_diseases(rr)
    pos = {d: i for i, d in enumerate(order, 1)}
    groups = oncology.grouped(rr, order, cps)
    names = lambda ts: [rr.ont.name(t) for t in ts]

    def group_row(n, g, k):
        d = g["members"][0]
        return {"id": d, "name": rr.db.names[d], "family": g["family"], "family_rank": n, "rank": pos[d],
                "genes": sorted(set().union(*(oncology.genes(rr, m) for m in g["members"]))),
                "members": [{"id": m, "name": rr.db.names[m], "rank": pos[m]} for m in g["members"][:6]],
                "n_members": len(g["members"]), "spectrum": oncology.spectrum(rr, d, bare, ex, n=k)}
    card = {"level": x["referral"]["level"], "tier": x["referral"].get("tier"), "score": x["referral"]["score"], "share": x["cps_share"],
            "tumours": names(x["tumours"]), "panel": x["panel"], "panel_groups": x["panel_groups"], "ranking": "combined" if cr else "ranker",
            "syndromes": [group_row(n, g, 6) for n, g in enumerate(groups[:5], 1)]}
    card["syndromes_only"] = [group_row(n, g, 4) for n, g in enumerate(groups[:10], 1)]
    card["markers"], card["markers_ranked"] = markers, bool(fam.get("use_markers"))
    for m in markers:
        for f in m["families"]:
            extra = [g for g in oncology.MARKER_GENES.get(f, []) if g not in card["panel"]]
            if extra:
                card["panel"] = sorted(card["panel"] + extra)
                card["panel_groups"] = card["panel_groups"] + [{"family": f"{f} ({m['marker']})", "genes": extra}]
    card["family_rules"], card["family_ranked"] = x["referral"]["family_rules"], bool(fam.get("use_family"))
    for rule in card["family_rules"]:
        extra = [g for g in rule["genes"] if g not in card["panel"]]
        if extra:
            card["panel"] = sorted(card["panel"] + extra)
            card["panel_groups"] = card["panel_groups"] + [{"family": rule["rule"], "genes": extra}]
    card["tumour_rules"] = x["referral"].get("tumour_rules") or []
    for rule in card["tumour_rules"]:
        extra = [g for g in rule["genes"] if g not in card["panel"]]
        if extra:
            card["panel"] = sorted(card["panel"] + extra)
            card["panel_groups"] = card["panel_groups"] + [{"family": rule["rule"], "genes": extra}]
    card["patient_rules"] = x["referral"].get("patient_rules") or []
    card["premm5"] = x["referral"].get("premm5")
    card["age_evidence"] = x["referral"].get("age_evidence") or []
    card["pedigree_evidence"] = x["referral"].get("pedigree_evidence") or []
    card["expected_yield"] = x["referral"].get("expected_yield")
    for rule in card["patient_rules"]:
        extra = [g for g in rule["genes"] if g not in card["panel"]]
        if extra:
            card["panel"] = sorted(card["panel"] + extra)
            card["panel_groups"] = card["panel_groups"] + [{"family": rule["rule"], "genes": extra}]
    ch = oncology.chompret_check(rr, bare, raw.get("family_history") or [], raw.get("age"))
    if ch["relatives"] or ch["patient_tumours"]:
        card["chompret"] = ch
        if ch["met"] and "TP53" not in card["panel"]:
            card["panel"] = sorted(card["panel"] + ["TP53"])
            card["panel_groups"] = card["panel_groups"] + [{"family": "Li-Fraumeni (Chompret criteria)", "genes": ["TP53"]}]
    if case.genes:
        card["genes"] = list(case.genes)
        card["with_gene"] = [{"id": d, "name": rr.db.names[d]} for d in order_of(replace(bare, genes=case.genes))[:3]]
    return card


try:
    out["oncology"] = oncology_card(case, ex)
except Exception as e:
    print(f"[oncology] card not computed: {type(e).__name__}: {e}", file=sys.stderr)
    out["oncology"] = None
tmp = OUT.with_name(OUT.name + ".tmp")
tmp.write_text(json.dumps(out, indent=1))
os.replace(tmp, OUT)
print(f"saved {OUT}")
