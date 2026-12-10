import math
from pathlib import Path

OUT = Path(__file__).resolve().parents[1] / "hoofbeats" / "resources" / "age_risk.tsv"

PLSD = "Dominguez-Valentin et al., Genet Med 2020 (PLSD), Table 1 cumulative incidence; SEER 21 2013-2017 (CSR Table 6.10)"
PLSD_EC = "Dominguez-Valentin et al., Genet Med 2020 (PLSD), Table 1; SEER 2012-2016 (CSR 1975-2016 Table 7.7)"
PLSD_OV = "Dominguez-Valentin et al., Genet Med 2020 (PLSD), Table 1; SEER 2009-2013 (CSR 1975-2013 Table 21.7)"
ANTONIOU = "Antoniou et al., Am J Hum Genet 2003, Table 3 (relative risk by age)"
MAI = "Mai et al., Cancer 2016, Table 1 (first cancers in 286 TP53 carriers); SEER 21 2013-2017 (CSR Table 1.10)"

AGES = [30, 40, 50, 60, 70, 75]
# PLSD cumulative incidence (%) at ages 30..75; zero before 25 by the paper's method
CRC = {("MLH1", "female"): [0, 11.8, 20.8, 32.2, 44.1, 48.3], ("MLH1", "male"): [4.5, 16.4, 33.6, 45.2, 52.8, 57.1],
       ("MSH2", "female"): [1.9, 6.9, 16.9, 26.2, 41.9, 46.6], ("MSH2", "male"): [2.6, 9.9, 18.1, 34.1, 46.3, 51.4],
       ("MSH6", "female"): [0, 2.5, 4.4, 8.9, 20.3, 20.3], ("MSH6", "male"): [0, 6.3, 6.3, 8.9, 11.7, 18.2],
       ("PMS2", "female"): [0, 0, 0, 0, 3.4, 10.4], ("PMS2", "male"): [0, 0, 0, 0, 3.4, 10.4]}
EC = {"MLH1": [0, 1.9, 14.7, 27.3, 35.2, 37.0], "MSH2": [0, 2.3, 17.5, 38.0, 46.5, 48.9],
      "MSH6": [0, 2.3, 12.6, 28.3, 41.1, 41.1], "PMS2": [0, 0, 0, 9.3, 12.8, 12.8]}
OV = {"MLH1": [0, 2.0, 6.1, 10.1, 11.0, 11.0], "MSH2": [0, 2.2, 10.5, 12.6, 17.4, 17.4],
      "MSH6": [0, 2.3, 2.3, 2.3, 10.8, 10.8], "PMS2": [0, 0, 0, 3.0, 3.0, 3.0]}
# SEER age-specific incidence per 100,000, 5-year groups from 25-29 to 70-74
SEER_CRC = {"male": [3.0, 6.0, 11.2, 20.2, 36.1, 69.2, 80.7, 106.1, 141.0, 173.6],
            "female": [3.1, 6.1, 10.4, 18.7, 30.7, 54.6, 55.6, 71.9, 97.8, 123.2]}
SEER_EC = [1.9, 5.0, 9.7, 16.0, 26.2, 48.7, 80.0, 102.6, 116.4, 108.7]
SEER_OV = [2.4, 3.3, 4.7, 8.8, 14.4, 20.0, 24.3, 29.7, 36.9, 41.7]

BRCA_RR = {("BRCA1", "breast"): [17, 33, 32, 18, 14], ("BRCA1", "ovary"): [1.0, 49, 68, 31, 50],
           ("BRCA2", "breast"): [19, 16, 9.9, 12, 11], ("BRCA2", "ovary"): [1.0, 1.0, 6.3, 19, 8.4]}
# Mai 2016 Table 1: first cancers by age 0-17, 18-29, 30-44, 45+; SEER Table 1.10 rows they are compared with
LFS_FIRST = {"brain and nervous system": [10, 8, 2, 3], "breast": [0, 24, 42, 6], "colorectal": [0, 2, 3, 4],
             "leukemia": [3, 2, 0, 0], "lung": [0, 0, 0, 4], "bone": [11, 6, 1, 0], "prostate": [0, 0, 0, 2],
             "soft tissue": [12, 10, 9, 8]}
LFS_OTHER = [5 + 2, 0 + 7, 0 + 6, 0 + 11]                     # adrenocortical carcinoma and other, not compared
LFS_HPO = {"brain and nervous system": "HP:0100006", "breast": "HP:0003002",
           "colorectal": "HP:0003003;HP:0100743;HP:0006716;HP:0031497", "leukemia": "HP:0001909", "lung": "HP:0100526",
           "bone": "HP:0002669;HP:0010622", "prostate": "HP:0012125", "soft tissue": "HP:0030448"}
POP = {"all": (2931345, [1.0, 2.8, 4.8, 12.5, 24.4, 28.2, 18.2, 8.0]),
       "brain and nervous system": (40128, [12.1, 8.7, 7.5, 12.8, 20.4, 20.2, 13.0, 5.1]),
       "breast": (446594, [0.0, 1.9, 8.3, 19.7, 25.7, 25.5, 13.6, 5.4]),
       "colorectal": (251894, [0.3, 1.8, 4.5, 15.1, 22.4, 24.6, 19.9, 11.5]),
       "leukemia": (90658, [7.8, 4.4, 4.3, 9.5, 18.2, 24.3, 20.4, 11.1]),
       "lung": (360979, [0.0, 0.2, 0.9, 6.6, 21.8, 34.1, 26.6, 9.7]),
       "bone": (5862, [25.6, 15.1, 8.9, 11.8, 13.6, 13.0, 7.8, 4.1]),
       "prostate": (354648, [0.0, 0.0, 0.4, 8.1, 32.4, 39.9, 15.1, 4.1]),
       "soft tissue": (22087, [7.7, 9.1, 8.2, 13.1, 19.1, 19.9, 14.9, 7.9])}
MAI_AGES = [(0, 18), (18, 30), (30, 45), (45, 120)]
SEER_BANDS = [[0], [1], [2], [3, 4, 5, 6, 7]]                 # <20, 20-34, 35-44, 45+


HOW = ("carrier hazard / SEER hazard over the PLSD interval (25-30 used below 30, 70-75 from 70); "
       "1 where PLSD saw no excess")
LFS_HOW = ("share of carriers' first cancers at this age (0.5 added to each count) / share of all US cancers at this "
           "age (percentages shown as 0.0 taken as 0.05); already among cancer patients")
SITES = {"colorectal": "HP:0003003;HP:0100743;HP:0006716;HP:0031497", "endometrial": "HP:0012114",
         "ovary": "HP:0025318", "breast": "HP:0003002"}


def hazard_ratio(cum, rates, a0, a1):
    q = dict(zip([25] + AGES, [0.0] + [x / 100 for x in cum]))
    carrier = -math.log((1 - q[a1]) / (1 - q[a0])) / (a1 - a0)
    groups = [rates[(a - 25) // 5] for a in range(a0, a1, 5)]
    pop = sum(groups) / len(groups) / 1e5
    return max(1.0, carrier / pop)


def rows():
    out = []
    bands = list(zip([25] + AGES[:-1], AGES))
    shown = dict(zip(bands, zip([0] + AGES[:-2] + [70], AGES[:-1] + [120])))
    for (gene, sex), cum in CRC.items():
        for a0, a1 in bands:
            out.append((gene, "Lynch", "colorectal", SITES["colorectal"], sex, *shown[a0, a1],
                        hazard_ratio(cum, SEER_CRC[sex], a0, a1), PLSD, HOW))
    for table, site, rates, src in ((EC, "endometrial", SEER_EC, PLSD_EC), (OV, "ovary", SEER_OV, PLSD_OV)):
        for gene, cum in table.items():
            for a0, a1 in bands:
                out.append((gene, "Lynch", site, SITES[site], "female", *shown[a0, a1],
                            hazard_ratio(cum, rates, a0, a1), src, HOW))
    for (gene, site), rr in BRCA_RR.items():
        edges = [0, 30, 40, 50, 60, 120]
        for (a0, a1), v in zip(zip(edges, edges[1:]), rr):
            out.append((gene, "HBOC", site, SITES[site], "female", a0, a1, float(v), ANTONIOU,
                        "relative risk; 20-29 used below 20, 60-69 used from 70"))
    totals = [sum(v[i] for v in LFS_FIRST.values()) + LFS_OTHER[i] for i in range(4)]
    for site, counts in LFS_FIRST.items():
        for i, (a0, a1) in enumerate(MAI_AGES):
            carrier = (counts[i] + 0.5) / (totals[i] + 0.5 * (len(LFS_FIRST) + 1))
            share = lambda name: POP[name][0] * sum(max(POP[name][1][j], 0.05) for j in SEER_BANDS[i])
            pop = share(site) / share("all")
            out.append(("TP53", "Li-Fraumeni", site, LFS_HPO[site], "", a0, a1, carrier / pop, MAI, LFS_HOW))
    return out


def main():
    head = ["# How much more often carriers develop each cancer at each age than the general population, from published",
            "# carrier cohorts. kind=hazard: carrier hazard / population hazard (divided at use by the same ratio over all",
            "# cancers at that age); kind=conditional: already among cancer patients. Built by scripts/build_age_risk.py.",
            "\t".join(["gene", "syndrome", "site", "hpo", "sex", "age_from", "age_to", "ratio", "kind", "source", "how"])]
    body = ["\t".join([g, s, site, hpo, sex, str(a0), str(a1), f"{v:.3g}", "conditional" if src == MAI else "hazard", src, how])
            for g, s, site, hpo, sex, a0, a1, v, src, how in rows()]
    OUT.write_text("\n".join(head + body) + "\n")
    print(f"{len(body)} rows -> {OUT}")


if __name__ == "__main__":
    main()
