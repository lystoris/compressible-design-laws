"""Prepare assay metadata and curated run scores for the SI table builder."""
from __future__ import annotations

import os
import re
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.normpath(os.path.join(HERE, "..", ".."))
RESULTS = os.path.join(BASE, "results")
TRAJ = ["t1", "t2", "t3"]
REG = os.path.join(HERE, "landscape_registry.csv")

def med_range(med, lo, hi, nd=2):
    f = "%%.%df" % nd
    return (f + " [" + f + ", " + f + "]") % (med, lo, hi)


def check_study_labels(reg):
    """D-1: the table's study label must agree with the label the ANALYSIS uses."""
    pg = reg[reg.stream == "proteingym"]
    rx = pg["legacy_id"].str.extract(r"_([A-Za-z0-9]+_\d{4})")[0]
    # the analysis regex grabs the trailing Author_Year; normalise case/spacing to compare
    norm = lambda s: str(s).replace(" ", "").lower()
    bad = [(i, a, b) for i, a, b in zip(pg.legacy_id, pg.study_key, rx)
           if norm(a) != norm(b)]
    if bad:
        print("[FAIL] study label disagrees with the analysis regex for %d assays:" % len(bad),
              file=sys.stderr)
        for b in bad:
            print("   ", b, file=sys.stderr)
        sys.exit(1)
    print("  [ok] study labels agree with the analysis regex for all %d ProteinGym assays" % len(pg))
    print("  [ok] %d distinct ProteinGym studies (%d excluding Tsuboyama_2023); "
          "%d study-collapsed groups"
          % (pg.study_key.nunique(), (pg.study_key != "Tsuboyama_2023").pipe(
              lambda m: pg.loc[m, "study_key"].nunique()), pg.study_key.nunique()))


def main():
    if not os.path.exists(REG):
        sys.exit("landscape_registry.csv not found - run build_registry.py first.")
    reg = pd.read_csv(REG, keep_default_na=False)
    for c in ("nominal_d", "N_total", "N_analysed", "effective_d_median", "effective_d_min",
              "effective_d_max", "compressibility_r2det_median", "compressibility_r2det_min",
              "compressibility_r2det_max", "blackbox_r2det_median", "blackbox_r2det_min",
              "blackbox_r2det_max"):
        reg[c] = pd.to_numeric(reg[c], errors="coerce")

    check_study_labels(reg)

    pg = reg[reg.stream == "proteingym"].copy()
    s1 = pd.DataFrame({
        "Assay ID": pg.landscape_id,
        "Study": pg.study_key.str.replace("_", " ", regex=False),
        "DOI": pg.study_doi,
        "UniProt accession": pg.accession,
        "Organism": pg.organism,
        "Target": pg.target,
        "Phenotype measured": pg.phenotype_measured,
        "Units": pg.phenotype_units,
        "Assay": pg.assay,
        "Encoding": pg.encoding_detail,
        "N_total": pg.N_total.astype(int),
        "N_analysed": pg.N_analysed.astype(int),
        "Nominal d": pg.nominal_d.astype(int),
        "Effective d (median [min, max])": [med_range(*v) for v in zip(
            pg.effective_d_median, pg.effective_d_min, pg.effective_d_max)],
        "Compressibility R2det (median [min, max])": [med_range(*v, 3) for v in zip(
            pg.compressibility_r2det_median, pg.compressibility_r2det_min,
            pg.compressibility_r2det_max)],
        "Black-box ceiling R2det (median [min, max])": [med_range(*v, 3) for v in zip(
            pg.blackbox_r2det_median, pg.blackbox_r2det_min, pg.blackbox_r2det_max)],
        "Compresses": pg.compressibility_class,
        "_sort": pg.compressibility_r2det_median,
    }).sort_values("_sort", ascending=False).drop(columns="_sort")
    s1.to_csv(os.path.join(HERE, "assay_metadata.csv"), index=False)

    panel = {t: pd.read_csv(os.path.join(RESULTS, "panel_%s.csv" % t)).set_index("id")
             for t in TRAJ}
    idmap = dict(zip(reg.legacy_id, reg.landscape_id))
    s2 = []
    for lid in panel["t3"].index:
        d = {"Landscape ID": idmap.get(lid, lid), "Legacy ID": lid}
        for t in TRAJ:
            d["R2det_%s" % t] = round(float(panel[t].loc[lid, "r2_law"]), 3)
            d["effd_%s" % t] = round(float(panel[t].loc[lid, "eff_d"]), 2)
        s2.append(d)
    pd.DataFrame(s2).to_csv(os.path.join(HERE, "curated_runs.csv"), index=False)

    print(f"Prepared {len(s1)} assay records and {len(s2)} curated run summaries.")


if __name__ == "__main__":
    main()
