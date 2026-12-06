# intake: the hoofbeats case format (notes, labs, vitals, images, genes, HPO terms) -> one fused Case
from __future__ import annotations

import json
from collections import Counter
from pathlib import Path
from typing import Literal, Optional, Union

from pydantic import BaseModel, ConfigDict, Field, ValidationError, field_validator, model_validator

from .data import DiseaseNames, Extractor, Mention
from .fusion import fuse
from .grounding import GroundedFinding, level_of, verify_provenance
from .markers import read as tumour_markers
from .numbers import age_from_text, age_years, read_numbers, read_structured_labs, read_structured_vitals
from .model import Case, Finding, Ontology, Status

FORMAT = "hoofbeats-intake/1"
StatusName = Literal["present", "absent", "uncertain", "family"]


class IntakeError(ValueError):
    # the file itself cannot be read (not JSON, not an object); field problems are warnings instead
    pass


# schema
class _Item(BaseModel):
    model_config = ConfigDict(extra="forbid")


class Lab(_Item):
    name: str
    value: float
    unit: Optional[str] = None
    ref_low: Optional[float] = None
    ref_high: Optional[float] = None


class Vitals(_Item):
    bp: Optional[str] = Field(None, pattern=r"^\s*\d{2,3}\s*/\s*\d{2,3}\s*$")
    temp_c: Optional[float] = None
    hr: Optional[float] = None
    rr: Optional[float] = None
    spo2: Optional[float] = None


class HpoTerm(_Item):
    id: str = Field(pattern=r"^HP:\d{7}$")
    status: StatusName = "present"


class ImageFinding(_Item):
    hpo_id: Optional[str] = Field(None, pattern=r"^HP:\d{7}$")
    finding: Optional[str] = None
    status: Literal["present", "absent", "uncertain"] = "present"
    image_id: Optional[str] = None
    evidence: Optional[str] = None

    @model_validator(mode="after")
    def _needs_term(self):
        if not self.hpo_id and not (self.finding or "").strip():
            raise ValueError("needs hpo_id or finding")
        return self


class Image(_Item):
    path: str = Field(min_length=1)       # relative paths are read from the case file's folder
    id: Optional[str] = None
    modality: Optional[str] = None        # e.g. "CT - noncontrast", "MR - T2", "XR"
    plane: Optional[str] = None           # e.g. axial
    location: Optional[str] = None        # body region, e.g. head


class Relative(_Item):
    relative: str = ""
    cancer: str = ""
    age: Optional[Union[int, float, str]] = None


class IntakeCase(BaseModel):
    model_config = ConfigDict(extra="ignore")
    case_id: str = Field(min_length=1)
    note_text: Optional[str] = None
    image_context: Optional[str] = None
    followup_text: Optional[str] = None   # follow-up notes and test results (followup.py), read like note_text
    labs: list[Lab] = []
    vitals: Optional[Vitals] = None
    age: Optional[Union[int, float, str]] = None
    sex: Optional[Literal["male", "female", "other", "unknown"]] = None
    genes: list[str] = []
    genes_negative: list[str] = []   # genes a negative gene test found no causal variant in (follow-up)
    hpo_terms: list[HpoTerm] = []
    image_findings: list[ImageFinding] = []
    images: list[Image] = []    # Stage A describes them; the description is read like image_context
    family_history: list[Relative] = []
    source_pmids: list[str] = []
    details: dict[str, Union[str, int, float]] = {}   # other patient details, given to the image-context model
    truth: list[str] = []      # gold disease ids, for evaluation only
    policy: Literal["open", "local_only"] = "local_only"

    @field_validator("sex", mode="before")
    @classmethod
    def _lower(cls, v):
        return v.strip().lower() if isinstance(v, str) else v


LIST_FIELDS = ("labs", "genes", "genes_negative", "hpo_terms", "image_findings", "images", "truth")


def is_intake(obj) -> bool:
    return isinstance(obj, dict) and "case_id" in obj and not {"phenotypicFeatures", "interpretations"} & obj.keys()


def _why(e: ValidationError, depth: int) -> str:
    # depth: path parts to hide (field name, plus the item index for list fields)
    return "; ".join(f"{'.'.join(map(str, x['loc'][depth:])) or 'value'}: {x['msg']}" for x in e.errors())


def validate(obj: dict, warn, default_id: str = "case", positions: dict | None = None) -> IntakeCase:
    # field by field (list fields item by item), so one bad entry never discards the rest;
    # positions (if given) receives each list field's original item indices
    clean = {}
    for k, v in obj.items():
        if k not in IntakeCase.model_fields:
            warn(f"unknown field '{k}' ignored")
        elif k in LIST_FIELDS and isinstance(v, list):
            items, kept = [], []
            for i, x in enumerate(v):
                try:
                    items += getattr(IntakeCase.model_validate({"case_id": "x", k: [x]}), k)
                    kept.append(i)
                except ValidationError as e:
                    warn(f"{k}[{i}] skipped ({_why(e, 2)})")
            clean[k] = items
            if positions is not None:
                positions[k] = kept
        elif k == "vitals" and isinstance(v, dict):
            ok = {}
            for kk, vv in v.items():
                try:
                    ok.update(IntakeCase.model_validate({"case_id": "x", k: {kk: vv}}).vitals.model_dump(exclude_none=True))
                except ValidationError as e:
                    warn(f"vitals.{kk} skipped ({_why(e, 2)})")
            clean[k] = Vitals(**ok)
        else:
            try:
                clean[k] = getattr(IntakeCase.model_validate({"case_id": "x", k: v}), k)
            except ValidationError as e:
                warn(f"{k} skipped ({_why(e, 1)})")
    if "case_id" not in clean:
        warn(f"case_id missing or invalid; using '{default_id}'")
        clean["case_id"] = default_id
    return IntakeCase(**clean)


# readers: each returns findings tagged with their source and the exact words or value behind them
def _grounded(m: Mention, source: str, field: str, status: Status | None = None, evidence: str | None = None):
    # a text mention as a finding; with status given (stated elsewhere), the text's own cue is not the reason
    return GroundedFinding(m.hpo_id, status or m.status, source, evidence or m.quote, quote=m.quote, field=field,
                           start=m.start, end=m.end, status_cue=None if status else m.cue, link=m.link,
                           grounding=m.grounding, reader="rules", section=m.section or None,
                           disease_mention=m.disease_mention)


def read_hpo_terms(items: list[HpoTerm], ont: Ontology, warn, pos=None) -> list[Finding]:
    out = []
    for i, t in zip(pos or range(len(items)), items):
        h = ont.resolve(t.id)
        if h is None:
            warn(f"hpo_terms: {t.id} is not a current HPO phenotype term; skipped")
            continue
        out.append(GroundedFinding(h, Status(t.status), "input:hpo", t.id, quote=t.id, field=f"hpo_terms[{i}].id",
                                   start=0, end=len(t.id), link=("hpo_id", t.id), grounding="strong", reader="input"))
    return out


def read_text(text: str | None, ext: Extractor, source: str, field: str | None = None, diseases=None,
              disease_mentions: list | None = None) -> list[Finding]:
    # disease_mentions (if given) receives the disease names found in the text
    if not text or not text.strip():
        return []
    found, dm = ext.analyze(text, diseases)
    if disease_mentions is not None:
        disease_mentions += [{**x, "field": field or source, "source": source} for x in dm]
    return [_grounded(m, source, field or source) for m in found]


def read_image_findings(items: list[ImageFinding], ont: Ontology, ext: Extractor, warn, pos=None) -> list[Finding]:
    out = []
    for i, x in zip(pos or range(len(items)), items):
        src, st = f"image:{x.image_id or 'unknown'}", Status(x.status)
        if x.hpo_id:
            h = ont.resolve(x.hpo_id)
            if h is None:
                warn(f"image_findings: {x.hpo_id} is not a current HPO phenotype term; skipped")
                continue
            out.append(GroundedFinding(h, st, src, x.evidence or x.hpo_id, quote=x.hpo_id, field=f"image_findings[{i}].hpo_id",
                                       start=0, end=len(x.hpo_id), link=("hpo_id", x.hpo_id), grounding="strong",
                                       reader="input"))
            continue
        hits = ext.mentions(x.finding)
        if not hits:
            warn(f"image_findings: no HPO term found for '{x.finding}'; skipped")
        out += [_grounded(m, src, f"image_findings[{i}].finding", st, x.evidence or x.finding) for m in hits]
    return out


def read_labs(items: list[Lab], warn, age: float | None = None) -> list[Finding]:
    # labs from the case file, through the numbers reader: the input reference range wins, else the default table
    return read_structured_labs(items, warn, age)


def image_records(items: list[Image], base, warn, pos=None) -> list[dict]:
    # the case's images as records; a missing file is skipped with a warning
    out = []
    for i, x in zip(pos if pos is not None else range(len(items)), items):
        p = Path(x.path)
        p = p if p.is_absolute() or base is None else Path(base) / p
        if not p.is_file():
            warn(f"images[{i}]: file not found: {p}; skipped")
            continue
        out.append({"id": x.id or p.stem, "path": str(p), "modality": x.modality or "", "plane": x.plane or "",
                    "location": x.location or ""})
    return out


def describe_images(describer, d: IntakeCase, images: list[dict], warn, max_images: int = 4,
                    per_call: int = 1) -> dict:
    # Stage A: the vision model describes the images (llm.image_context); its text is then read by Stage 1 as part
    # of image_context. A credentialed case (policy local_only) with a remote model raises llm.PolicyError.
    from .llm import image_context
    details = {"age": d.age, "sex": d.sex, **d.details}
    tmp = Case(d.case_id, [], [], meta={"policy": d.policy, "images": images, "history": d.note_text or "",
                                        "details": {k: v for k, v in details.items() if v not in (None, "")}})
    if len(images) > max_images:
        warn(f"images: only the first {max_images} of {len(images)} are described (--context-max-images)")
    parts = image_context(describer, tmp, max_images, per_call)
    for x in parts:
        if not x.text:
            warn(f"image context: {x.label} could not be read" + (" (stopped at the token limit)" if x.cut_off else "")
                 + "; not used")
    return {"model": getattr(describer, "model", ""), "text": "\n\n".join(x.text for x in parts if x.text),
            "parts": [{"images": x.images, "label": x.label, "parsed": x.parsed, "cut_off": x.cut_off, "text": x.text,
                       **({"findings_checked": x.checked, "findings_kept": x.kept} if x.checked else {})}
                      for x in parts]}


def original_texts(d: IntakeCase, pos: dict) -> dict[str, str]:
    # every input string a provenance span can point into, by field name
    texts = {"note_text": d.note_text or "", "image_context": d.image_context or ""}
    if d.vitals and d.vitals.bp:
        texts["vitals.bp"] = d.vitals.bp
    texts.update({f"hpo_terms[{i}].id": t.id for i, t in zip(pos.get("hpo_terms", []), d.hpo_terms)})
    for i, x in zip(pos.get("image_findings", []), d.image_findings):
        texts.update({f"image_findings[{i}].hpo_id": x.hpo_id or "", f"image_findings[{i}].finding": x.finding or ""})
    return texts


def parse_case(obj, ont: Ontology, ext: Extractor | None = None, *, drop_ancestors: bool = True, path=None,
               disease_names: dict[str, str] | None = None, emit_normal_vitals: bool = False, llm_reader=None,
               rules_text: bool = True, status_policy: str = "llm", describer=None, max_images: int = 4,
               images_per_call: int = 1, image_meta: list[dict] | None = None,
               region_filter: bool | None = None) -> Case:
    # image_meta: location/modality of images described elsewhere (medpix-context), for the body-part filter.
    # region_filter: drop present image_context findings outside the imaged body part (ask.body_part_roots);
    # None = the --no-image-region-filter setting (REGION_FILTER)
    # describer: the Stage A vision model. With images and a describer, the images are described first and the
    # description is added to image_context, so every Stage 1 reader reads it. Images without a describer are an
    # error (IntakeError), so they are never skipped by accident.
    # disease_names: knowledge-base names (id -> name); their mentions are recorded, never turned into findings.
    # emit_normal_vitals: normal vital signs also give absent findings; when off they are only recorded in
    # meta["provenance"]["normal_vitals"]
    # llm_reader: an LLMReader (llm_reader.py) also reads note_text and image_context; rules_text=False leaves the rule
    # text reader out (LLM only); status_policy: whose status wins when the two disagree on the same words
    if not isinstance(obj, dict):
        raise IntakeError("a case must be a JSON object")
    warnings: list[str] = []
    pos: dict = {}
    d = validate(obj, warnings.append, Path(path).stem if path else "case", pos)
    ext = ext or Extractor(ont)
    images = image_records(d.images, Path(path).parent if path else None, warnings.append, pos.get("images"))
    described = None
    if images and describer is None:
        raise IntakeError(f"{d.case_id} has images but no image-context model: pass --context-model (and --context-endpoint) so they are described")
    if images:
        if getattr(describer, "samples", 1) > 1:     # --context-samples: the consistency filter reads HPO terms
            # with the LLM reader on, the votes are on what the full Stage 1 reads, as in medpix-context
            keep = (Status.PRESENT, Status.ABSENT)
            describer.extract = (ext.findings if llm_reader is None else
                                 lambda t: [f for f in ext.findings(t) + llm_reader(t, "image_context", "image_context")
                                            if f.status in keep])
            describer.term_name = ont.name
        described = describe_images(describer, d, images, warnings.append, max_images, images_per_call)
        if described["text"]:
            d.image_context = ((d.image_context or "").strip() + "\n\n" + described["text"]).strip()
    diseases = DiseaseNames(disease_names, ext) if disease_names else None
    mentions: list[dict] = []
    age = age_years(d.age) if d.age is not None else age_from_text(d.note_text)
    w = warnings.append
    normals: list[dict] = []
    nv = {"emit_normal_vitals": emit_normal_vitals, "normals": normals}
    field = {"note": "note_text", "followup": "followup_text"}.get
    text = (lambda t, src: read_text(t, ext, src, field(src, src), diseases, mentions)) \
        if rules_text else (lambda t, src: [])
    llm = (lambda t, src: llm_reader(t, src, field(src, src))) if llm_reader else (lambda t, src: [])
    if llm_reader is not None:
        llm_reader.case_id = d.case_id
    from .ask import body_part_roots, in_body_part
    roots = body_part_roots(image_meta if image_meta is not None else images) \
        if (REGION_FILTER if region_filter is None else region_filter) else None
    outside: list[str] = []

    def in_region(fs):
        # present image findings outside the imaged body part are dropped; absent ones never hurt, so they stay
        keep = []
        for f in fs:
            if f.status == Status.PRESENT and not in_body_part(ont, f.hpo_id, roots):
                outside.append(f"{f.hpo_id} {ont.name(f.hpo_id)}")
            else:
                keep.append(f)
        return keep
    findings, prov = fuse([read_hpo_terms(d.hpo_terms, ont, w, pos.get("hpo_terms")),
                           text(d.note_text, "note"), llm(d.note_text, "note"),
                           read_numbers(d.note_text, "note", "note_text", age, w, **nv),
                           in_region(text(d.image_context, "image_context")),
                           in_region(llm(d.image_context, "image_context")),
                           read_numbers(d.image_context, "image_context", "image_context", age, w, **nv),
                           text(d.followup_text, "followup"), llm(d.followup_text, "followup"),
                           read_numbers(d.followup_text, "followup", "followup_text", age, w, **nv),
                           read_image_findings(d.image_findings, ont, ext, w, pos.get("image_findings")),
                           read_labs(d.labs, w, age), read_structured_vitals(d.vitals, w, age, **nv)], ont, drop_ancestors,
                          status_policy)
    prov["normal_vitals"] = normals
    prov["outside_body_part"] = sorted(set(outside))
    if outside:
        warnings.append("image findings outside the imaged body part, not scored: " + "; ".join(sorted(set(outside))))
    warnings += [f"{c['hpo_id']} {ont.name(c['hpo_id'])}: {c['reason']} "
                 f"({', '.join(c['contradicted_by'])}); {c['status']} {c['action']}" for c in prov["conflicts"]]
    meta = {"input_format": FORMAT, "policy": d.policy, "images": images, "age": d.age, "sex": d.sex,
            "markers": tumour_markers("\n".join(x for x in (d.note_text, d.followup_text) if x)),
            "genes_negative": list(dict.fromkeys(g.strip() for g in d.genes_negative if g.strip())),
            "details": dict(d.details), "history": d.note_text or "", "image_context": d.image_context or "",
            "followup": d.followup_text or "",
            "described": described,
            "vitals": d.vitals.model_dump(exclude_none=True) if d.vitals else {},
            "provenance": prov, "disease_mentions": mentions, "intake_warnings": warnings}
    if path:
        meta["path"] = str(path)
    case = Case(d.case_id, findings, list(dict.fromkeys(d.truth)),
                list(dict.fromkeys(g.strip() for g in d.genes if g.strip())),
                list(dict.fromkeys(d.source_pmids)), meta=meta)
    warnings += [f"provenance: {p}" for p in verify_provenance(case, original_texts(d, pos))]
    return case


REGION_FILTER = True        # --no-image-region-filter turns it off (set by load_kb)


def load_case(path, ont: Ontology, ext: Extractor | None = None, *, drop_ancestors: bool = True,
              disease_names: dict[str, str] | None = None, emit_normal_vitals: bool = False, llm_reader=None,
              rules_text: bool = True, status_policy: str = "llm", describer=None, max_images: int = 4,
              images_per_call: int = 1) -> Case:
    try:
        obj = json.loads(Path(path).read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, json.JSONDecodeError) as e:
        raise IntakeError(f"{path}: cannot read case file ({e})") from None
    return parse_case(obj, ont, ext, drop_ancestors=drop_ancestors, path=path, disease_names=disease_names,
                      emit_normal_vitals=emit_normal_vitals, llm_reader=llm_reader, rules_text=rules_text,
                      status_policy=status_policy, describer=describer, max_images=max_images,
                      images_per_call=images_per_call)


def intake_summary(c: Case, ont: Ontology) -> str:
    prov, m = c.meta.get("provenance", {}), c.meta
    st = Counter(f.status.value for f in c.findings)
    src = Counter(e["source"] for h, es in prov.items() if h.startswith("HP:") for e in es)
    src.update(e["source"] for e in prov.get("unresolved", []))
    ctx = [f"age {m['age']}" if m.get("age") is not None else "", f"sex {m['sex']}" if m.get("sex") else "",
           " ".join(f"{k} {v:g}" if isinstance(v, float) else f"{k} {v}" for k, v in m.get("vitals", {}).items()),
           f"genes {', '.join(c.genes)}" if c.genes else ""]
    lines = [f"[intake] {c.case_id}: {len(c.findings)} findings ("
             + ", ".join(f"{n} {s}" for s, n in st.most_common()) + f"); policy {m.get('policy')}",
             "  from: " + (", ".join(f"{s} {n}" for s, n in src.most_common()) or "nothing")]
    if any(ctx):
        lines.append("  context: " + "; ".join(x for x in ctx if x))
    if m.get("images"):
        dx = m.get("described")
        lines.append(f"  images: {len(m['images'])}" + (f"; described by {dx['model']} ({len(dx['text'].split())} words, "
                     "read by Stage 1 as image_context)" if dx and dx["text"] else "; not described"))
    g = Counter(level_of(f) for f in c.findings)
    lines.append("  grounding: " + ", ".join(f"{k} {g[k]}" for k in ("strong", "supported", "weak")))
    for d in m.get("disease_mentions", []):
        lines.append(f"  disease mention: '{d['quote']}' = {d['name']} ({', '.join(d['disease_ids'][:3])}"
                     f"{', ...' if len(d['disease_ids']) > 3 else ''}), {d['status']}"
                     + ("; also an HPO term, kept as a finding" if d["also_hpo"] else "; not used as a finding"))
    for h, by in prov.get("subsumed_by", {}).items():
        lines.append(f"  subsumed: {ont.name(h)} ({h}) <- " + ", ".join(f"{ont.name(b)} ({b})" for b in by))
    lines += [f"  warning: {w}" for w in m.get("intake_warnings", [])]
    return "\n".join(lines)
