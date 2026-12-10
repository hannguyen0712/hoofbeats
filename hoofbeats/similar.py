# two similarity signals that are added to the ranker's score (combined_scores):
#   similar patients   published patients with similar findings, and the diseases they had
#   disease profiles   how closely the patient's findings match everything a disease is annotated with
#
# Both use simGIC: each side's findings plus their HPO ancestors that some disease is annotated with, weighted by
# information content (findings seen in few diseases count more); similarity = shared weight / total weight, 0 to 1.
# A patient is never compared with one from the same paper, with itself, or with one who has exactly the same findings.
# Profiles follow the ranker's leakage rule. The weights come from the whole knowledge base.
from __future__ import annotations

import math
from collections import defaultdict

import numpy as np
from scipy import sparse

from .model import Case, LRRanker, Ranking, Status


def information_content(r: LRRanker) -> np.ndarray:
    share = np.asarray((r.M > 0).sum(axis=1)).ravel() / len(r.diseases)
    return -np.log(np.maximum(share, 1 / len(r.diseases)))


def closure(r: LRRanker, terms) -> list[int]:
    # knowledge-base rows of these terms and all their ancestors
    up = set().union(*(r.ont.ancestors(t) for t in terms)) if terms else set()
    return sorted(r.t_index[u] for u in up if u in r.t_index)


class ProfileMatcher:
    def __init__(self, r: LRRanker):
        self.r, self.ic = r, information_content(r)
        self.B = (r.M > 0).astype(float).tocsr()
        self.total = np.asarray(self.B.T @ self.ic).ravel()

    def scores(self, case: Case, exclude: frozenset[str] = frozenset()) -> np.ndarray:
        # simGIC between the case and every disease's profile, without annotations backed only by `exclude`
        r, q = self.r, closure(self.r, self.r._terms(case, Status.PRESENT))
        if not q:
            return np.zeros(len(r.diseases))
        mine, Q = self.ic[q].sum(), set(q)
        shared = np.asarray(self.B[q].T @ self.ic[q]).ravel()
        s = shared / np.maximum(self.total + mine - shared, 1e-12)
        for d in {d for ref in exclude for d in r.db.ref_index.get(ref, ())}:
            rows = {r.t_index[u] for u, f in r.implied(d, exclude)[0].items() if f > 0 and u in r.t_index}
            both = sum(self.ic[i] for i in rows & Q)
            s[r.d_index[d]] = both / max(sum(self.ic[i] for i in rows) + mine - both, 1e-12)
        return s


def combined_scores(ranker: np.ndarray, profile: np.ndarray, patient: np.ndarray, beta: float, lam: float) -> np.ndarray:
    return ranker + beta * profile + lam * patient


class CombinedRanker:
    # ranker + disease profiles + similar patients, for `diagnose --combined`. The weights were chosen on dev
    # (evaluation/eval_similar.py) for rare diseases only. The scores are not calibrated, so only the order is shown.
    BETA, LAMBDA, SERIES, GENE_LR = 48.0, 48.0, "8,0.2", 1e10
    RANKER = {"partial_weight": 0.25, "lr_floor": 0.2, "relevance": 1.0, "most_specific": False}   # as tuned
    # website %: softmax temperature and the share of the top 20 (workup.ranker_probs), fitted like workup.CALIB_T on
    # the same 400 cases. On the next 1000: top disease shown at 35.2% on average and right in 37.4%, NLL 4.05 (ranker
    # 5.10); shown 60-70% is right 88% of the time, so high values understate
    CALIB = (5.18, 0.667)

    def __init__(self, r: LRRanker, cases: list[Case]):
        known = [c for c in cases if c.present and any(t in r.db.names for t in c.truth)]
        self.r, self.profiles, self.library = r, ProfileMatcher(r), CaseLibrary(r, known)

    def base(self, case: Case, exclude: frozenset[str] = frozenset()) -> np.ndarray:
        from .evaluate import using
        with using(self.r, **self.RANKER):
            return self.r.score(case, exclude).log_scores

    def scores(self, case: Case, exclude: frozenset[str] = frozenset()) -> np.ndarray:
        patient, _ = self.library.disease_scores(case)
        s = combined_scores(self.base(case, exclude), self.profiles.scores(case, exclude), patient,
                            self.BETA, self.LAMBDA)
        for d, genes in self.r.db.disease_genes.items():
            if d in self.r.d_index and genes & set(case.genes):
                s[self.r.d_index[d]] += math.log(self.GENE_LR)
        return s

    def order(self, case: Case, exclude: frozenset[str] = frozenset()) -> np.ndarray:
        s = self.scores(case, exclude)
        return np.lexsort((np.arange(len(s)), -s))

    def ranking(self, case: Case, exclude: frozenset[str] = frozenset()) -> Ranking:
        # the combined scores as a Ranking, with calibrated probabilities (CALIB), for the website
        from .workup import ranker_probs
        s = self.scores(case, exclude)
        out = Ranking(self.r.diseases, s, np.zeros(len(s)), np.lexsort((np.arange(len(s)), -s)))
        out.probs = ranker_probs(out, self.CALIB)
        return out

    def similar_patient(self, case: Case, disease: str) -> dict | None:
        # the published patient with this disease most like the case (None if no allowed one shares a finding)
        lib, j = self.library, self.r.d_index.get(disease)
        sim, ok = lib.similarity(case), lib.allowed(case)
        rows = [i for i, d in zip(lib.pair_case, lib.pair_disease) if d == j and ok[i] and sim[i] > 0]
        if not rows:
            return None
        i = max(rows, key=lambda i: (sim[i], -i))
        mine = set(self.r._terms(case, Status.PRESENT))
        return {"case_id": lib.cases[i].case_id, "papers": list(lib.cases[i].source_pmids), "similarity": float(sim[i]),
                "shared": sorted(lib.terms[i] & mine), "n_findings": len(lib.terms[i])}

    def top(self, case: Case, exclude: frozenset[str] = frozenset(), k: int = 5) -> list[dict]:
        # the first k diseases, each with its most similar allowed patient (None if it has none)
        sim, ok, lib, best = self.library.similarity(case), self.library.allowed(case), self.library, {}
        for i, d in zip(lib.pair_case, lib.pair_disease):
            if ok[i] and sim[i] > 0 and (d not in best or sim[i] > sim[best[d]]):
                best[d] = i
        out = []
        for j in self.order(case, exclude)[:k]:
            i, d = best.get(j), self.r.diseases[j]
            near = None if i is None else {"case_id": lib.cases[i].case_id, "papers": lib.cases[i].source_pmids,
                                           "similarity": float(sim[i]),
                                           "shared": sorted(lib.terms[i] & set(self.r._terms(case, Status.PRESENT)))}
            out.append({"id": d, "name": self.r.db.names[d], "similar_patient": near})
        return out


class CaseLibrary:
    def __init__(self, r: LRRanker, cases: list[Case]):
        self.r, self.cases, self.ic = r, cases, information_content(r)
        self.terms = [frozenset(r._terms(c, Status.PRESENT)) for c in cases]
        rows, cols, pair_case, pair_disease = [], [], [], []
        self.by_paper, self.by_terms, self.by_id = defaultdict(list), defaultdict(list), defaultdict(list)
        for i, c in enumerate(cases):
            idx = closure(r, self.terms[i])
            rows += [i] * len(idx)
            cols += idx
            for d in c.truth:
                if d in r.d_index:
                    pair_case.append(i)
                    pair_disease.append(r.d_index[d])
            for p in c.source_pmids:
                self.by_paper[p].append(i)
            self.by_terms[self.terms[i]].append(i)
            self.by_id[c.case_id].append(i)
        self.X = sparse.csc_matrix((np.ones(len(rows)), (rows, cols)), shape=(len(cases), len(self.ic)))
        self.total = np.asarray(self.X @ self.ic).ravel()
        self.pair_case, self.pair_disease = np.array(pair_case, int), np.array(pair_disease, int)

    def allowed(self, case: Case) -> np.ndarray:
        # library patients this case may be compared with
        ok = np.ones(len(self.cases), bool)
        for i in (self.by_terms.get(frozenset(self.r._terms(case, Status.PRESENT)), []) + self.by_id.get(case.case_id, [])
                  + [i for p in case.source_pmids for i in self.by_paper.get(p, [])]):
            ok[i] = False
        return ok

    def similarity(self, case: Case) -> np.ndarray:
        # simGIC with every library patient (allowed or not)
        q = closure(self.r, self.r._terms(case, Status.PRESENT))
        if not q:
            return np.zeros(len(self.cases))
        shared = np.asarray(self.X[:, q] @ self.ic[q]).ravel()
        return shared / np.maximum(self.total + self.ic[q].sum() - shared, 1e-12)

    def disease_scores(self, case: Case) -> tuple[np.ndarray, np.ndarray]:
        # per disease: the similarity of its most similar allowed patient (0 if none), and whether it has one
        n, sim = len(self.r.diseases), self.similarity(case)
        use = self.allowed(case)[self.pair_case]
        d, best, member = self.pair_disease[use], np.zeros(n), np.zeros(n, bool)
        np.maximum.at(best, d, sim[self.pair_case[use]])
        member[d] = True
        return best, member

    def neighbours(self, case: Case, k: int = 5) -> list[tuple[Case, float]]:
        # the k most similar allowed patients, for display
        sim = np.where(self.allowed(case), self.similarity(case), -1.0)
        return [(self.cases[i], float(sim[i])) for i in np.argsort(-sim, kind="stable")[:k] if sim[i] > 0]


def save_library(cases: list[Case], path) -> int:
    import gzip, json
    rows = [{"id": c.case_id, "present": c.terms(Status.PRESENT), "truth": c.truth, "papers": c.source_pmids}
            for c in cases if c.present and c.truth]
    with gzip.open(path, "wt", encoding="utf-8") as f:
        json.dump(rows, f, separators=(",", ":"))
    return len(rows)


def load_library(path) -> list[Case]:
    import gzip, json
    from .model import Finding
    with gzip.open(path, "rt", encoding="utf-8") as f:
        rows = json.load(f)
    return [Case(x["id"], [Finding(t, Status.PRESENT) for t in x["present"]], x["truth"], [], x["papers"]) for x in rows]


if __name__ == "__main__":
    import sys
    from .data import load_phenopackets
    src, dst = (sys.argv[1:3] + ["data/phenopacket-store", "data/kb/patient_library.json.gz"][len(sys.argv[1:3]):])[:2]
    print(f"{save_library(load_phenopackets(src), dst)} published patients -> {dst}")
