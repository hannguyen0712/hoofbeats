from __future__ import annotations

import base64
import hashlib
import html
import json
import os
import re
import secrets
import time
import urllib.error
import urllib.parse
import urllib.request
from datetime import date, datetime
from pathlib import Path

SANDBOX_HOSTS = tuple(h.strip() for h in os.environ.get("EPIC_SANDBOX_HOSTS", "fhir.epic.com").split(",") if h.strip())
READ = ("Patient", "Condition", "Observation", "FamilyMemberHistory", "DocumentReference", "DiagnosticReport", "Binary")
SCOPE_EHR = "launch openid fhirUser " + " ".join(f"patient/{r}.read" for r in READ)
SCOPE_STANDALONE = "launch/patient openid fhirUser " + " ".join(f"patient/{r}.read" for r in READ)
SCOPE_BACKEND = " ".join(f"system/{r}.read" for r in READ)
CONDITION_CATEGORIES = ("problem-list-item", "encounter-diagnosis", "medical-history")
OBSERVATION_CATEGORIES = ("laboratory", "vital-signs", "genomics")
VITALS = {"8480-6": "sbp", "8462-4": "dbp", "8867-4": "hr", "9279-1": "rr", "8310-5": "temp", "59408-5": "spo2",
          "2708-6": "spo2"}
GENE_STUDIED, VARIANT_CLASS = "48018-6", "53037-8"
PATHOGENIC = re.compile(r"\b(likely )?pathogenic\b", re.I)
MAX_NOTES, MAX_NOTE_CHARS, MAX_PAGES = 5, 20000, 10


class FhirError(RuntimeError):
    pass


def fetch(method, url, headers=None, data=None, timeout=30):
    req = urllib.request.Request(url, data=data, headers=headers or {}, method=method)
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            return r.status, dict(r.headers), r.read()
    except urllib.error.HTTPError as e:
        return e.code, dict(e.headers or {}), e.read()


def _json(status, body, what):
    if status >= 400:
        raise FhirError(f"{what}: HTTP {status} {body[:300].decode('utf-8', 'replace')}")
    try:
        return json.loads(body)
    except ValueError:
        raise FhirError(f"{what}: not JSON")


def policy_for(iss: str) -> str:
    host = urllib.parse.urlparse(iss).hostname or ""
    return "open" if any(host == h or host.endswith("." + h) for h in SANDBOX_HOSTS) else "local_only"


def allowed_iss(iss: str, allow: str | None = None) -> bool:
    allow = allow if allow is not None else os.environ.get("SMART_ALLOWED_ISS", "https://fhir.epic.com/")
    iss = iss.rstrip("/") + "/"
    return iss.startswith("https://") and any(iss.startswith(a.strip().rstrip("/") + "/") for a in allow.split(",") if a.strip())


def smart_config(iss: str, get=fetch) -> dict:
    status, _, body = get("GET", iss.rstrip("/") + "/.well-known/smart-configuration", {"Accept": "application/json"})
    if status < 400:
        conf = json.loads(body)
        if conf.get("authorization_endpoint") and conf.get("token_endpoint"):
            return conf
    meta = _json(*get("GET", iss.rstrip("/") + "/metadata", {"Accept": "application/fhir+json"})[::2], "metadata")
    for rest in meta.get("rest", []):
        for ext in rest.get("security", {}).get("extension", []):
            if ext.get("url", "").endswith("oauth-uris"):
                u = {x["url"]: x.get("valueUri") for x in ext.get("extension", [])}
                return {"authorization_endpoint": u.get("authorize"), "token_endpoint": u.get("token")}
    raise FhirError("no SMART endpoints in .well-known/smart-configuration or metadata")


def pkce() -> tuple[str, str]:
    verifier = secrets.token_urlsafe(64)[:96]
    challenge = base64.urlsafe_b64encode(hashlib.sha256(verifier.encode()).digest()).rstrip(b"=").decode()
    return verifier, challenge


def authorize_url(conf, client_id, redirect_uri, scope, state, challenge, iss, launch=None) -> str:
    q = {"response_type": "code", "client_id": client_id, "redirect_uri": redirect_uri, "scope": scope, "state": state,
         "aud": iss, "code_challenge": challenge, "code_challenge_method": "S256"}
    if launch:
        q["launch"] = launch
    return conf["authorization_endpoint"] + ("&" if "?" in conf["authorization_endpoint"] else "?") + urllib.parse.urlencode(q)


def exchange_code(conf, code, verifier, client_id, redirect_uri, secret=None, post=fetch) -> dict:
    form = {"grant_type": "authorization_code", "code": code, "redirect_uri": redirect_uri, "code_verifier": verifier,
            "client_id": client_id}
    headers = {"Content-Type": "application/x-www-form-urlencoded", "Accept": "application/json"}
    if secret:
        headers["Authorization"] = "Basic " + base64.b64encode(f"{client_id}:{secret}".encode()).decode()
    status, _, body = post("POST", conf["token_endpoint"], headers, urllib.parse.urlencode(form).encode())
    tok = _json(status, body, "token")
    if not tok.get("access_token"):
        raise FhirError("token: no access_token")
    return tok


def _b64(x: bytes) -> str:
    return base64.urlsafe_b64encode(x).rstrip(b"=").decode()


def client_assertion(client_id, token_url, key_pem: bytes, kid=None, now=None) -> str:
    try:
        from cryptography.hazmat.primitives import hashes, serialization
        from cryptography.hazmat.primitives.asymmetric import padding
    except ImportError:
        raise FhirError("--backend-key needs the cryptography package (pip install cryptography)")
    now = int(now or time.time())
    head = {"alg": "RS384", "typ": "JWT", **({"kid": kid} if kid else {})}
    body = {"iss": client_id, "sub": client_id, "aud": token_url, "jti": secrets.token_hex(16), "iat": now, "nbf": now,
            "exp": now + 240}
    signing = f"{_b64(json.dumps(head).encode())}.{_b64(json.dumps(body).encode())}".encode()
    key = serialization.load_pem_private_key(key_pem, password=None)
    return signing.decode() + "." + _b64(key.sign(signing, padding.PKCS1v15(), hashes.SHA384()))


def backend_token(conf, client_id, key_pem: bytes, kid=None, scope=SCOPE_BACKEND, post=fetch) -> dict:
    form = {"grant_type": "client_credentials", "scope": scope,
            "client_assertion_type": "urn:ietf:params:oauth:client-assertion-type:jwt-bearer",
            "client_assertion": client_assertion(client_id, conf["token_endpoint"], key_pem, kid)}
    status, _, body = post("POST", conf["token_endpoint"], {"Content-Type": "application/x-www-form-urlencoded",
                                                            "Accept": "application/json"}, urllib.parse.urlencode(form).encode())
    return _json(status, body, "token")


class StateStore:
    def __init__(self, folder, ttl=600):
        self.dir, self.ttl = Path(folder), ttl
        self.dir.mkdir(parents=True, exist_ok=True)

    def put(self, data: dict) -> str:
        state = secrets.token_urlsafe(24)
        (self.dir / f"{state}.json").write_text(json.dumps({**data, "t": time.time()}))
        return state

    def pop(self, state: str) -> dict | None:
        if not re.fullmatch(r"[A-Za-z0-9_\-]{16,64}", state or ""):
            return None
        p = self.dir / f"{state}.json"
        try:
            d = json.loads(p.read_text())
            p.unlink()
        except (OSError, ValueError):
            return None
        for old in self.dir.glob("*.json"):
            if old.stat().st_mtime < time.time() - self.ttl:
                old.unlink(missing_ok=True)
        return d if time.time() - d.get("t", 0) <= self.ttl else None


class FhirClient:
    def __init__(self, base, token, get=fetch):
        self.base, self.token, self.get = base.rstrip("/"), token, get

    def _get(self, url, accept="application/fhir+json"):
        return self.get("GET", url, {"Authorization": f"Bearer {self.token}", "Accept": accept})

    def read(self, rtype, rid) -> dict:
        return _json(*self._get(f"{self.base}/{rtype}/{urllib.parse.quote(rid)}")[::2], f"{rtype}/{rid}")

    def search(self, rtype, **params) -> list[dict]:
        url, out = f"{self.base}/{rtype}?{urllib.parse.urlencode(params)}", []
        for _ in range(MAX_PAGES):
            b = _json(*self._get(url)[::2], rtype)
            out += [e["resource"] for e in b.get("entry", []) if e.get("resource", {}).get("resourceType") == rtype]
            url = next((l["url"] for l in b.get("link", []) if l.get("relation") == "next"), None)
            if not url:
                break
        return out

    def attachment(self, att: dict) -> str:
        if att.get("data"):
            return decode(base64.b64decode(att["data"]), att.get("contentType", ""))
        if not att.get("url"):
            return ""
        url = att["url"] if att["url"].startswith("http") else f"{self.base}/{att['url'].lstrip('/')}"
        status, headers, body = self._get(url, "application/fhir+json")
        if status >= 400:
            return ""
        try:
            b = json.loads(body)
            if b.get("resourceType") == "Binary":
                return decode(base64.b64decode(b.get("data", "")), b.get("contentType", ""))
        except ValueError:
            pass
        return decode(body, headers.get("Content-Type", att.get("contentType", "")))

    def patient_record(self, pid) -> dict:
        rec = {"Patient": self.read("Patient", pid), "Condition": [], "Observation": [], "FamilyMemberHistory": [],
               "DocumentReference": [], "DiagnosticReport": [], "notes": [], "reports": [], "errors": []}

        def safe(key, rtype, **p):
            try:
                rec[key] += self.search(rtype, patient=pid, **p)
            except FhirError as e:
                rec["errors"].append(str(e)[:200])
        for c in CONDITION_CATEGORIES:
            safe("Condition", "Condition", category=c)
        for c in OBSERVATION_CATEGORIES:
            safe("Observation", "Observation", category=c)
        safe("FamilyMemberHistory", "FamilyMemberHistory")
        safe("DocumentReference", "DocumentReference", category="clinical-note")
        safe("DiagnosticReport", "DiagnosticReport")
        docs = sorted(rec["DocumentReference"], key=lambda d: d.get("date", ""), reverse=True)[:MAX_NOTES]
        for d in docs:
            text = next((t for t in (self.attachment(c.get("attachment", {})) for c in d.get("content", [])) if t), "")
            if text:
                rec["notes"].append({"date": d.get("date", "")[:10], "type": _text(d.get("type")), "text": text})
        for r in rec["DiagnosticReport"]:
            if is_imaging(r):
                text = "\n".join(t for t in [r.get("conclusion", "")] +
                                 [self.attachment(a) for a in r.get("presentedForm", [])] if t)
                if text:
                    rec["reports"].append({"date": (r.get("effectiveDateTime") or r.get("issued") or "")[:10],
                                           "name": _text(r.get("code")), "text": text})
        return rec


def decode(raw: bytes, ctype: str) -> str:
    text = raw.decode("utf-8", "replace")
    if "html" in ctype or re.search(r"<\s*(html|body|div|p|br)\b", text[:2000], re.I):
        text = re.sub(r"(?is)<(script|style).*?</\1>", " ", text)
        text = re.sub(r"(?i)<\s*(br|/p|/div|/li|/tr|/h\d)\s*/?>", "\n", text)
        text = html.unescape(re.sub(r"<[^>]+>", " ", text))
    elif "rtf" in ctype or text.startswith("{\\rtf"):
        text = re.sub(r"\\par[d]?", "\n", text)
        text = re.sub(r"\{\\\*[^{}]*\}|\\[a-z]+-?\d* ?|[{}]", "", text)
    return re.sub(r"[ \t]+", " ", re.sub(r"\n\s*\n+", "\n\n", text)).strip()[:MAX_NOTE_CHARS]


def _text(cc) -> str:
    if not cc:
        return ""
    return cc.get("text") or next((c.get("display") for c in cc.get("coding", []) if c.get("display")), "") or \
        next((c.get("code") for c in cc.get("coding", []) if c.get("code")), "")


def _codes(cc) -> set[str]:
    return {c.get("code") for c in (cc or {}).get("coding", []) if c.get("code")}


def is_imaging(r: dict) -> bool:
    cats = " ".join(_text(c) + " " + " ".join(_codes(c)) for c in r.get("category", [])).lower()
    return any(w in cats for w in ("imaging", "radiology", "rad", "lp29684-5"))


def _status(cc) -> str:
    return next(iter(_codes(cc)), "")


def age_years(birth: str | None, today: date | None = None) -> int | None:
    try:
        b = datetime.strptime(birth[:10], "%Y-%m-%d").date()
    except (TypeError, ValueError):
        return None
    t = today or date.today()
    return t.year - b.year - ((t.month, t.day) < (b.month, b.day))


def _when(o: dict) -> str:
    return o.get("effectiveDateTime") or (o.get("effectivePeriod") or {}).get("start") or o.get("issued") or ""


def _qty(v) -> float | None:
    try:
        return float(v["value"])
    except (TypeError, KeyError, ValueError):
        return None


def vitals(obs: list[dict]) -> dict:
    got = {}
    for o in sorted(obs, key=_when):
        parts = [(o.get("code"), o.get("valueQuantity"))] + [(c.get("code"), c.get("valueQuantity")) for c in o.get("component", [])]
        for code, q in parts:
            for k in _codes(code):
                if k in VITALS and _qty(q) is not None:
                    v = _qty(q)
                    if VITALS[k] == "temp" and (q.get("unit", "") or q.get("code", "")).lower() in ("[degf]", "degf", "°f", "f"):
                        v = (v - 32) * 5 / 9
                    got[VITALS[k]] = v
    out = {k: round(got[k], 1) for k in ("hr", "rr", "spo2") if k in got}
    if "temp" in got:
        out["temp_c"] = round(got["temp"], 1)
    if "sbp" in got and "dbp" in got:
        out["bp"] = f"{got['sbp']:.0f}/{got['dbp']:.0f}"
    return out


def genomics(obs: list[dict]) -> tuple[list[str], list[str]]:
    genes, lines = [], []
    for o in obs:
        comps = {k: c for c in o.get("component", []) for k in _codes(c.get("code"))}
        gene = _text((comps.get(GENE_STUDIED) or {}).get("valueCodeableConcept"))
        cls = _text((comps.get(VARIANT_CLASS) or {}).get("valueCodeableConcept")) or _text(o.get("valueCodeableConcept"))
        if gene:
            sym = gene.split()[0].upper()
            if PATHOGENIC.search(cls) and not re.search(r"benign|uncertain", cls, re.I):
                genes.append(sym)
            lines.append(f"{sym}: {cls or 'result without classification'}")
    return list(dict.fromkeys(genes)), lines


def family_lines(fmh: list[dict]) -> list[str]:
    out = []
    for f in fmh:
        if f.get("status") == "entered-in-error":
            continue
        who = _text(f.get("relationship")) or "Relative"
        for c in f.get("condition", []) or [{}]:
            name = _text(c.get("code"))
            if not name:
                continue
            age = (c.get("onsetAge") or {}).get("value")
            out.append(f"{who.capitalize()}: {name}" + (f", onset at {age:g} years" if isinstance(age, (int, float)) else ""))
    return out


def family_history(fmh: list[dict]) -> list[dict]:
    out = []
    for f in fmh:
        if f.get("status") == "entered-in-error":
            continue
        who = (_text(f.get("relationship")) or "relative").lower()
        for c in f.get("condition", []) or []:
            name = _text(c.get("code"))
            if not name:
                continue
            onset = c.get("onsetAge") or {}
            age = onset.get("value") if str(onset.get("code") or onset.get("unit") or "a").lower() in ("a", "yr", "year", "years") else None
            out.append({k: v for k, v in {"relative": who, "cancer": name,
                                          "age": age if isinstance(age, (int, float)) else None}.items() if v is not None})
    return out


def to_case(rec: dict, iss: str, today: date | None = None) -> dict:
    p = rec["Patient"]
    pid = p.get("id", "")
    active, past = [], []
    for c in rec.get("Condition", []):
        if _status(c.get("verificationStatus")) in ("refuted", "entered-in-error"):
            continue
        name = _text(c.get("code"))
        if name:
            (past if _status(c.get("clinicalStatus")) in ("resolved", "inactive", "remission") else active).append(name)
    obs = rec.get("Observation", [])
    cat = lambda o: " ".join(" ".join(_codes(c)) + " " + _text(c) for c in o.get("category", [])).lower()
    labs, lab_text, latest = [], [], {}
    for o in sorted((o for o in obs if "laboratory" in cat(o) and o.get("status") != "entered-in-error"), key=_when):
        latest[_text(o.get("code")) or o.get("id")] = o
    for name, o in latest.items():
        q = o.get("valueQuantity")
        if _qty(q) is not None and name:
            rr = (o.get("referenceRange") or [{}])[0]
            labs.append({k: v for k, v in {"name": name, "value": _qty(q), "unit": (q or {}).get("unit"),
                                           "ref_low": _qty(rr.get("low")), "ref_high": _qty(rr.get("high"))}.items()
                         if v is not None})
        elif name and (val := o.get("valueString") or _text(o.get("valueCodeableConcept"))):
            lab_text.append(f"{name}: {val}")
    genes, gene_text = genomics([o for o in obs if "genomic" in cat(o)])
    blocks = [f"Clinical note ({n['type'] or 'note'}, {n['date']}):\n{n['text']}" for n in rec.get("notes", [])]
    for head, items in (("Problem list", active), ("Past medical history", past),
                        ("Family history", family_lines(rec.get("FamilyMemberHistory", []))),
                        ("Lab results", lab_text), ("Genetic testing", gene_text)):
        if items:
            blocks.append(f"{head}:\n" + "\n".join(f"- {x}" for x in dict.fromkeys(items)))
    case = {"case_id": "ehr-" + hashlib.sha256(f"{iss}|{pid}".encode()).hexdigest()[:10],
            "note_text": "\n\n".join(blocks),
            "image_context": "\n\n".join(f"{r['name'] or 'Imaging report'} ({r['date']}):\n{r['text']}" for r in rec.get("reports", [])),
            "labs": labs, "vitals": vitals([o for o in obs if "vital-signs" in cat(o)]),
            "age": age_years(p.get("birthDate"), today),
            "sex": p.get("gender") if p.get("gender") in ("male", "female", "other") else "unknown",
            "genes": genes, "family_history": family_history(rec.get("FamilyMemberHistory", [])),
            "details": {"ehr": "epic", "fhir_server": urllib.parse.urlparse(iss).hostname or ""},
            "policy": policy_for(iss)}
    return {k: v for k, v in case.items() if v not in (None, "", [], {})}


def import_patient(iss, token, patient, get=fetch, today=None) -> tuple[dict, list[str]]:
    rec = FhirClient(iss, token, get).patient_record(patient)
    return to_case(rec, iss, today), rec["errors"]


def standalone_login(iss, client_id, redirect_uri="http://localhost:8765/callback", secret=None, scope=SCOPE_STANDALONE,
                     open_browser=True) -> dict:
    import http.server
    import webbrowser
    conf = smart_config(iss)
    verifier, challenge = pkce()
    state = secrets.token_urlsafe(24)
    url = authorize_url(conf, client_id, redirect_uri, scope, state, challenge, iss)
    got = {}

    class H(http.server.BaseHTTPRequestHandler):
        def do_GET(self):
            q = urllib.parse.parse_qs(urllib.parse.urlparse(self.path).query)
            got.update({k: v[0] for k, v in q.items()})
            self.send_response(200)
            self.send_header("Content-Type", "text/plain")
            self.end_headers()
            self.wfile.write(b"Signed in. You can close this window.")

        def log_message(self, *a):
            pass
    u = urllib.parse.urlparse(redirect_uri)
    srv = http.server.HTTPServer((u.hostname, u.port or 80), H)
    print("Sign in to Epic:", url)
    if open_browser:
        webbrowser.open(url)
    while "code" not in got and "error" not in got:
        srv.handle_request()
    srv.server_close()
    if got.get("error") or got.get("state") != state:
        raise FhirError(f"sign-in failed: {got.get('error_description') or got.get('error') or 'state mismatch'}")
    return exchange_code(conf, got["code"], verifier, client_id, redirect_uri, secret)


def add_arguments(p, sub):
    s = sub.add_parser("epic-import", help="read a patient from Epic (FHIR R4, SMART on FHIR) into a case file")
    s.add_argument("--iss", required=True, help="FHIR base URL, e.g. https://fhir.epic.com/interconnect-fhir-oauth/api/FHIR/R4")
    s.add_argument("--client-id", default=os.environ.get("EPIC_CLIENT_ID"))
    s.add_argument("--patient", help="FHIR Patient id (standalone sign-in returns one)")
    g = s.add_mutually_exclusive_group(required=True)
    g.add_argument("--token", help="an access token you already have")
    g.add_argument("--login", action="store_true", help="standalone SMART sign-in in the browser (PKCE)")
    g.add_argument("--backend-key", help="PEM private key for SMART backend services (client_credentials)")
    s.add_argument("--kid", help="key id for --backend-key")
    s.add_argument("--redirect", default="http://localhost:8765/callback")
    s.add_argument("--secret", default=os.environ.get("EPIC_CLIENT_SECRET"))
    s.add_argument("--out", default="results/ehr")


def cmd_epic_import(a):
    if not a.token and not a.client_id:
        raise SystemExit("epic-import: --client-id (or EPIC_CLIENT_ID) is needed to sign in")
    if a.token:
        tok = {"access_token": a.token}
    elif a.login:
        tok = standalone_login(a.iss, a.client_id, a.redirect, a.secret)
    else:
        tok = backend_token(smart_config(a.iss), a.client_id, Path(a.backend_key).read_bytes(), a.kid)
    pid = a.patient or tok.get("patient")
    if not pid:
        raise SystemExit("epic-import: no patient (give --patient)")
    case, errors = import_patient(a.iss, tok["access_token"], pid)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    path = out / f"{case['case_id']}.json"
    path.write_text(json.dumps(case, indent=1))
    for e in errors:
        print("[epic] skipped:", e)
    print(f"[epic] wrote {path} (policy {case['policy']}); next: python -m hoofbeats diagnose {path}")


def commands(hb) -> dict:
    return {"epic-import": cmd_epic_import}
