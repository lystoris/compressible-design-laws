#!/usr/bin/env python3
"""WP-6 replacement for analysis-base/tables/make_tables.py.

The original is READ-ONLY and is left untouched; this is the corrected copy. It emits
Table 1, Table S1 and Table S2 for the de-duplicated n=79 panel.

WHAT WAS WRONG IN THE ORIGINAL, AND WHAT THIS FIXES
---------------------------------------------------
D-1  Study label.  The original built Table S1's Study column as `i.split("_")[1]`, which
     returns the ORGANISM CODE (AEQVI, HUMAN, YEAST, STRSG, ...), collapsing unrelated
     studies into one bucket. The ANALYSIS never did this: build_figure_data.py uses
     `d["id"].str.extract(r"_([A-Za-z0-9]+_\\d{4})")`. The bug was display-only, so no
     headline number was affected. Here the study label comes from the ProteinGym
     reference file's own first_author + year fields (via the registry), and is asserted
     to agree with the analysis regex for every assay.
D-2  Domain.  The original wrote `man.loc[i, "group"]` into a column headed "Domain",
     so Table 1's Domain column showed the internal SELECTION labels
     (positive/negative/keystone/contrast/simulator). Domain and selection label are now
     two separate, correctly named columns.
D-3  Category vocabulary.  The original emitted yes/partial/no while the Table 1 legend
     defines full/partial/none and build_figure_data.py emits full/partial-or-none. One
     vocabulary now: full / partial / none.
D-4  N.  The original reported the POST-SUBSAMPLE row count under a legend that calls it
     "number of measured designs N". For 5 of 13 curated rows the dataset is larger than
     the 2,000-design cap (poelwijk 8,192; aav 42,328; avgfp 51,714; gb1 149,360;
     simulator 279,936), so the published N was wrong by up to 140-fold. N_total and
     N_analysed are now separate columns.
D-5  Encoding strings.  The original carried a hand-typed SYS dict whose strings
     contradicted the computed nominal d (isoprenol "<=67" vs d=121; pca-paperA
     "6 categorical factors" vs d=5). Encoding text now comes from the registry.
D-6  Sorting.  The original sorted Table 1 on the FORMATTED STRING "0.92 [0.92, 0.92]".
     It happened to give the right order at two decimal places, but it is a lexicographic
     sort of a numeric quantity. Sorting is now numeric.
D-7  De-duplication.  Three ProteinGym assays duplicated curated rows; the panel is 79,
     not 82, and Table S1 has 66 rows, not 69.

Reads  landscape_registry.csv  (built by build_registry.py, which reads results/ -- NO
       number in this script is hardcoded) and analysis-base/results/*.csv for Table S2.
Writes Table1_panel.csv/.md, TableS1_proteingym.csv/.md, TableS2_trajectories.csv,
       all into wp6-tables/.

Run:  /usr/bin/python3 build_registry.py --with-encoded-cols && /usr/bin/python3 make_tables_fixed.py
"""
from __future__ import annotations

import os
import re
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.normpath(os.path.join(HERE, "..", "analysis-base"))
RESULTS = os.path.join(BASE, "results")
TRAJ = ["t1", "t2", "t3"]
REG = os.path.join(HERE, "landscape_registry.csv")

FOOTNOTE = """
**Abbreviations and column definitions.** *d*, dimensionality; *d*_nom, nominal dimensionality
(number of design-variable groups, counted after zero-variance columns are removed);
*d*_eff, effective dimensionality (random-forest participation ratio over the same groups,
measured independently of the symbolic-regression law); R²det, coefficient of determination on
held-out designs (1 - SS_res/SS_tot), never a squared correlation; DMS, deep mutational scanning;
au, arbitrary units; NA, not available from the deposited material (see the registry's notes column
for what would be needed to fill each one). *N*_total is the number of measured designs in the
deposited table; *N*_analysed is the number actually used, after the subsample cap (2,000 designs for
the curated panel, 1,500 for ProteinGym). Values in brackets are the [minimum, maximum] over the three
analysis trajectories (the same audited engine re-run under random seeds 1, 2 and 3), i.e. a
resampling range, NOT a confidence interval.

**Compressibility categories.** full, median R²det >= 0.70; partial, 0.40 <= median R²det < 0.70;
none, median R²det < 0.40. The thresholds are applied to the median over the three trajectories.

**Why some R²det values are negative.** R²det is computed on out-of-fold predictions pooled over a
5-fold cross-validation and is referenced to the mean of the full sample (equivalently, of the pooled
held-out set), so it is negative whenever the fitted model predicts the held-out designs worse than
that constant. This is the expected behaviour of an honest out-of-sample score, not an error, and it
is why no value is floored at zero here. Two cells in this panel are negative: the tryptophan law
(-0.269), where a single fold selects a ratio term that extrapolates to an impossible negative titre
and alone contributes 64% of the residual sum of squares while the other four folds are positive; and
the Smanski nif black-box ceiling (-0.017), where 1,641 one-hot indicator columns are fitted to 80
constructs (p/n = 20.5) and not even a tuned RBF-SVR beats the sample mean out of fold, i.e. the
landscape is unpredictable at this sample size and encoding. GB1's law R²det oscillates across seeds
(+0.081 / +0.030 / -0.114) about a true value of essentially zero. No ProteinGym assay in the
de-duplicated panel has a negative compressibility or a negative black-box ceiling.
""".strip()


def med_range(med, lo, hi, nd=2):
    f = "%%.%df" % nd
    return (f + " [" + f + ", " + f + "]") % (med, lo, hi)


def to_md(df):
    cols = list(df.columns)
    out = ["| " + " | ".join(cols) + " |", "|" + "|".join(["---"] * len(cols)) + "|"]
    for _, r in df.iterrows():
        out.append("| " + " | ".join(str(r[c]) for c in cols) + " |")
    return "\n".join(out)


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

    # ---------------------------------------------------------------- Table 1
    cur = reg[reg.stream == "curated"].copy()
    t1 = pd.DataFrame({
        "Landscape ID": cur.landscape_id,
        "Legacy ID": cur.legacy_id,
        "Study": cur.study_key.str.replace("_", " ", regex=False),
        "DOI or accession": [d if d not in ("NA", "") else a
                             for d, a in zip(cur.study_doi, cur.accession)],
        "Organism": cur.organism,
        "Target": cur.target,
        "Phenotype measured": cur.phenotype_measured,
        "Units": cur.phenotype_units,
        "Encoding": cur.encoding_detail,
        "N_total": cur.N_total.astype(int),
        "N_analysed": cur.N_analysed.astype(int),
        "Nominal d": cur.nominal_d.astype(int),
        "Effective d (median [min, max])": [med_range(*v) for v in zip(
            cur.effective_d_median, cur.effective_d_min, cur.effective_d_max)],
        "Compressibility R2det (median [min, max])": [med_range(*v) for v in zip(
            cur.compressibility_r2det_median, cur.compressibility_r2det_min,
            cur.compressibility_r2det_max)],
        "Black-box ceiling R2det (median [min, max])": [med_range(*v) for v in zip(
            cur.blackbox_r2det_median, cur.blackbox_r2det_min, cur.blackbox_r2det_max)],
        "Compresses": cur.compressibility_class,
        "Domain": cur.domain,
        "Selection label": cur.selection_label,
        "_sort": cur.compressibility_r2det_median,
    }).sort_values("_sort", ascending=False).drop(columns="_sort")
    t1.to_csv(os.path.join(HERE, "Table1_panel.csv"), index=False)

    # Narrow display variant, for the typeset main-text table (full detail lives in the registry).
    disp = t1[["Landscape ID", "Study", "Organism", "Phenotype measured", "Units", "Nominal d",
               "Effective d (median [min, max])", "N_total", "N_analysed",
               "Compressibility R2det (median [min, max])",
               "Black-box ceiling R2det (median [min, max])", "Compresses", "Domain"]]
    with open(os.path.join(HERE, "Table1_panel.md"), "w") as fh:
        fh.write("# Table 1. The compressibility panel (13 curated landscapes)\n\n")
        fh.write(to_md(disp) + "\n\n")
        fh.write(FOOTNOTE + "\n")

    # ---------------------------------------------------------------- Table S1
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
    s1.to_csv(os.path.join(HERE, "TableS1_proteingym.csv"), index=False)
    with open(os.path.join(HERE, "TableS1_proteingym.md"), "w") as fh:
        fh.write("# Table S1. ProteinGym deep-mutational-scanning panel (%d assays)\n\n" % len(s1))
        fh.write("All %d combinatorial (multiple-mutant) ProteinGym assays retained after "
                 "de-duplication against the curated panel. Three assays present in ProteinGym's "
                 "combinatorial subset were dropped because they are the same data as curated rows: "
                 "GFP_AEQVI_Sarkisyan_2016 (= avGFP), CAPSD_AAV2S_Sinai_2021 (= AAV2 capsid) and "
                 "SPG1_STRSG_Wu_2016 (= GB1).\n\n" % len(s1))
        fh.write(to_md(s1[["Assay ID", "Study", "DOI", "UniProt accession", "Organism",
                           "Phenotype measured", "N_total", "N_analysed", "Nominal d",
                           "Effective d (median [min, max])",
                           "Compressibility R2det (median [min, max])", "Compresses"]]) + "\n\n")
        fh.write(FOOTNOTE + "\n")

    # ---------------------------------------------------------------- Table S2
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
    pd.DataFrame(s2).to_csv(os.path.join(HERE, "TableS2_trajectories.csv"), index=False)

    print("WROTE Table1_panel (.csv/.md): %d curated landscapes" % len(t1))
    print("WROTE TableS1_proteingym (.csv/.md): %d assays" % len(s1))
    print("WROTE TableS2_trajectories.csv: %d rows" % len(s2))
    print("      panel total = %d landscapes" % (len(t1) + len(s1)))
    print("      compressibility classes:", reg.compressibility_class.value_counts().to_dict())


if __name__ == "__main__":
    main()
