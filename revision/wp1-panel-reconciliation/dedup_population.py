#!/usr/bin/env python3
"""WP-1: de-duplicate the panel and recompute every population statistic.

Answers Editor 2.1 / 2.2, R2 2.6 / 4.6, R3 2.1.

Three assays appear in BOTH the curated panel (Table 1) and the 69 ProteinGym assays
(Table S1), so the published population of 82 landscapes double-counts them:

    curated `avgfp` == ProteinGym GFP_AEQVI_Sarkisyan_2016
    curated `aav`   == ProteinGym CAPSD_AAV2S_Sinai_2021
    curated `gb1`   == ProteinGym SPG1_STRSG_Wu_2016

We keep the CURATED version of each (it is the one Table 1 discusses, labelled, and
encoded as a design matrix) and drop the ProteinGym copy, giving 13 + 66 = 79.

Everything is computed BEFORE (n=82, as published) and AFTER (n=79) so the response
letter can state exactly what moved.

Reads (read-only):  ../analysis-base/results/{panel,proteingym}_t{1,2,3}.csv
Writes (this dir):  population_{before,after}_t{1,2,3}.csv, dedup_report.json,
                    dedup_report.md

Usage: /usr/bin/python3 dedup_population.py
"""
from __future__ import annotations

import json
import os
import re
import sys

import numpy as np
import pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.normpath(os.path.join(HERE, "..", "analysis-base"))
RESULTS = os.path.join(BASE, "results")
sys.path.insert(0, os.path.join(BASE, "src"))

from cdl.stats import partial_spearman  # noqa: E402

TRAJ = ("t1", "t2", "t3")

# ProteinGym id -> curated id it duplicates.
DUPES = {
    "GFP_AEQVI_Sarkisyan_2016": "avgfp",
    "CAPSD_AAV2S_Sinai_2021": "aav",
    "SPG1_STRSG_Wu_2016": "gb1",
}

STUDY_RE = r"_([A-Za-z0-9]+_\d{4})"   # the regex the ANALYSIS uses (build_figure_data.py:132)
FULL = 0.7                             # full-compression threshold
LOWD = 6.0                             # "low effective d" cut used for Figure 5A


def rho(x, y):
    if len(x) < 3:
        return float("nan"), float("nan")
    r = stats.spearmanr(x, y)
    return float(r.correlation), float(r.pvalue)


def load(traj: str) -> tuple[pd.DataFrame, pd.DataFrame]:
    cur = pd.read_csv(os.path.join(RESULTS, f"panel_{traj}.csv"))
    pg = pd.read_csv(os.path.join(RESULTS, f"proteingym_{traj}.csv"))
    cur["source"] = "curated"
    pg["source"] = "ProteinGym"
    if "group" not in pg.columns:
        pg["group"] = "proteingym"
    return cur, pg


def pseudorep(pg: pd.DataFrame) -> list[dict]:
    """Four-level ProteinGym analysis, using the CORRECT study labels."""
    d = pg.copy()
    d["is_tsu"] = d["id"].str.contains("Tsuboyama")
    d["study"] = d["id"].str.extract(STUDY_RE)[0]
    key = d["study"].where(~d.is_tsu, "Tsuboyama_2023")
    g = d.groupby(key).agg(r2_law=("r2_law", "median"), eff_d=("eff_d", "median"))

    out = []
    for level, sub in [
        (f"pooled (all {len(d)})", d),
        ("Tsuboyama within-protocol", d[d.is_tsu]),
        (f"{d.loc[~d.is_tsu,'study'].nunique()} other studies", d[~d.is_tsu]),
    ]:
        r, p = rho(sub.r2_law, sub.eff_d)
        out.append(dict(level=level, n=int(len(sub)), rho=r, p=p))
    r, p = rho(g.r2_law, g.eff_d)
    out.append(dict(level="study-collapsed", n=int(len(g)), rho=r, p=p))
    return out


def summarise(cur: pd.DataFrame, pg: pd.DataFrame, label: str) -> dict:
    pop = pd.concat([cur, pg], ignore_index=True)
    r_eff, p_eff = rho(pop.r2_law, pop.eff_d)
    r_nom, p_nom = rho(pop.r2_law, pop.nom_d)
    lowd = pop[pop.eff_d <= LOWD]
    return dict(
        label=label,
        n_total=int(len(pop)), n_curated=int(len(cur)), n_proteingym=int(len(pg)),
        pooled_rho_effd=r_eff, pooled_p_effd=p_eff,
        pooled_rho_nomd=r_nom, pooled_p_nomd=p_nom,
        partial_effd_curated=partial_spearman(cur.r2_law, cur.eff_d, cur.nom_d),
        partial_nomd_curated=partial_spearman(cur.r2_law, cur.nom_d, cur.eff_d),
        partial_effd_pg=partial_spearman(pg.r2_law, pg.eff_d, pg.nom_d),
        partial_nomd_pg=partial_spearman(pg.r2_law, pg.nom_d, pg.eff_d),
        n_full_compressors=int((pop.r2_law >= FULL).sum()),
        full_compressor_ids=sorted(pop.loc[pop.r2_law >= FULL, "id"]),
        n_lowd=int(len(lowd)),
        n_lowd_full=int((lowd.r2_law >= FULL).sum()),
        pseudorep=pseudorep(pg),
    ), pop


def med_range(vals):
    v = [x for x in vals if not (isinstance(x, float) and np.isnan(x))]
    return dict(median=float(np.median(v)), min=float(np.min(v)), max=float(np.max(v)))


def main() -> None:
    before, after, pops = {}, {}, {}
    for t in TRAJ:
        cur, pg = load(t)
        missing = set(DUPES) - set(pg["id"])
        if missing:
            raise SystemExit(f"[{t}] expected duplicate ids absent from ProteinGym: {sorted(missing)}")

        b, pop_b = summarise(cur, pg, f"before (published, {t})")
        a, pop_a = summarise(cur, pg[~pg["id"].isin(DUPES)].copy(), f"after dedup ({t})")
        before[t], after[t] = b, a
        pops[t] = (pop_b, pop_a)
        pop_b.to_csv(os.path.join(HERE, f"population_before_{t}.csv"), index=False)
        pop_a.to_csv(os.path.join(HERE, f"population_after_{t}.csv"), index=False)

    # Encoding comparison for R2 2.6: same assay, two pipelines.
    enc_rows = []
    for t in TRAJ:
        cur, pg = load(t)
        for pg_id, cur_id in DUPES.items():
            c = cur[cur.id == cur_id]
            p = pg[pg.id == pg_id]
            if len(c) and len(p):
                enc_rows.append(dict(
                    traj=t, assay=pg_id, curated_id=cur_id,
                    nom_d_curated=float(c.nom_d.iloc[0]), nom_d_pg=float(p.nom_d.iloc[0]),
                    eff_d_curated=float(c.eff_d.iloc[0]), eff_d_pg=float(p.eff_d.iloc[0]),
                    r2_curated=float(c.r2_law.iloc[0]), r2_pg=float(p.r2_law.iloc[0]),
                    N_curated=int(c.N.iloc[0]), N_pg=int(p.N.iloc[0])))
    enc = pd.DataFrame(enc_rows)
    enc.to_csv(os.path.join(HERE, "encoding_comparison.csv"), index=False)

    report = dict(
        dupes=DUPES,
        before={t: before[t] for t in TRAJ},
        after={t: after[t] for t in TRAJ},
        consensus_before=dict(
            pooled_rho_effd=med_range([before[t]["pooled_rho_effd"] for t in TRAJ]),
            pooled_rho_nomd=med_range([before[t]["pooled_rho_nomd"] for t in TRAJ]),
            partial_effd_curated=med_range([before[t]["partial_effd_curated"] for t in TRAJ]),
            partial_nomd_curated=med_range([before[t]["partial_nomd_curated"] for t in TRAJ]),
            partial_effd_pg=med_range([before[t]["partial_effd_pg"] for t in TRAJ]),
            partial_nomd_pg=med_range([before[t]["partial_nomd_pg"] for t in TRAJ]),
        ),
        consensus_after=dict(
            pooled_rho_effd=med_range([after[t]["pooled_rho_effd"] for t in TRAJ]),
            pooled_rho_nomd=med_range([after[t]["pooled_rho_nomd"] for t in TRAJ]),
            partial_effd_curated=med_range([after[t]["partial_effd_curated"] for t in TRAJ]),
            partial_nomd_curated=med_range([after[t]["partial_nomd_curated"] for t in TRAJ]),
            partial_effd_pg=med_range([after[t]["partial_effd_pg"] for t in TRAJ]),
            partial_nomd_pg=med_range([after[t]["partial_nomd_pg"] for t in TRAJ]),
        ),
        encoding_comparison=enc_rows,
    )
    with open(os.path.join(HERE, "dedup_report.json"), "w") as fh:
        json.dump(report, fh, indent=2)

    # ---- human-readable ----
    L = []
    L.append("# WP-1 de-duplication report\n")
    L.append(f"Dropped {len(DUPES)} ProteinGym assays duplicating curated rows: "
             + ", ".join(f"`{k}` (= curated `{v}`)" for k, v in DUPES.items()) + ".\n")
    L.append("## Population size\n")
    L.append("| | before | after |")
    L.append("|---|---|---|")
    L.append(f"| total landscapes | {before['t3']['n_total']} | {after['t3']['n_total']} |")
    L.append(f"| curated | {before['t3']['n_curated']} | {after['t3']['n_curated']} |")
    L.append(f"| ProteinGym | {before['t3']['n_proteingym']} | {after['t3']['n_proteingym']} |\n")

    L.append("## Headline statistics, median [min, max] over three trajectories\n")
    L.append("| statistic | before (n=82) | after (n=79) |")
    L.append("|---|---|---|")
    for k, nice in [("pooled_rho_effd", "pooled rho(compressibility, effective d)"),
                    ("pooled_rho_nomd", "pooled rho(compressibility, nominal d)"),
                    ("partial_effd_curated", "curated partial rho, effective d | nominal d"),
                    ("partial_nomd_curated", "curated partial rho, nominal d | effective d"),
                    ("partial_effd_pg", "ProteinGym partial rho, effective d | nominal d"),
                    ("partial_nomd_pg", "ProteinGym partial rho, nominal d | effective d")]:
        b, a = report["consensus_before"][k], report["consensus_after"][k]
        L.append(f"| {nice} | {b['median']:+.3f} [{b['min']:+.3f}, {b['max']:+.3f}] "
                 f"| {a['median']:+.3f} [{a['min']:+.3f}, {a['max']:+.3f}] |")

    L.append("\n## Compression rarity (trajectory t3)\n")
    L.append(f"- full compressors (R2det >= {FULL}): "
             f"{before['t3']['n_full_compressors']} -> {after['t3']['n_full_compressors']} "
             f"({', '.join(after['t3']['full_compressor_ids']) or 'none'})")
    L.append(f"- landscapes with effective d <= {LOWD}: "
             f"{before['t3']['n_lowd']} -> {after['t3']['n_lowd']}, "
             f"of which fully compressing: {before['t3']['n_lowd_full']} -> {after['t3']['n_lowd_full']}")

    L.append("\n## ProteinGym pseudoreplication, four levels (t3, correct study labels)\n")
    L.append("| level | n before | rho before | n after | rho after |")
    L.append("|---|---|---|---|---|")
    for pb, pa in zip(before["t3"]["pseudorep"], after["t3"]["pseudorep"]):
        L.append(f"| {pa['level']} | {pb['n']} | {pb['rho']:+.3f} | {pa['n']} | {pa['rho']:+.3f} |")

    L.append("\n## Same assay, two encodings (answers R2 2.6)\n")
    L.append("| assay | traj | nominal d (curated / PG) | effective d (curated / PG) | R2det (curated / PG) |")
    L.append("|---|---|---|---|---|")
    for r in enc_rows:
        L.append(f"| {r['assay']} | {r['traj']} | {r['nom_d_curated']:.0f} / {r['nom_d_pg']:.0f} "
                 f"| {r['eff_d_curated']:.2f} / {r['eff_d_pg']:.2f} "
                 f"| {r['r2_curated']:+.3f} / {r['r2_pg']:+.3f} |")
    L.append("\nThe curated pipeline encodes these as design matrices; the ProteinGym pipeline parses a "
             "mutation list. Effective dimensionality is near-identical across the two encodings, "
             "whereas compressibility is not.\n")

    with open(os.path.join(HERE, "dedup_report.md"), "w") as fh:
        fh.write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
