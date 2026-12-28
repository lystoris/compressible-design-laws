#!/usr/bin/env python3
"""Which copy of a duplicated landscape should be dropped?

WP-1 removed the three ProteinGym assays that duplicate curated rows, keeping
the curated copies. That is a choice, and a referee can fairly ask what the
other choice would have given: keep the ProteinGym copies and drop the curated
ones (13 -> 10 curated). If the conclusions depend on which copy is kept, the
de-duplication is doing argumentative work it should not be doing.

Pure post-processing on the existing per-landscape CSVs. Cheap.
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

HERE = Path(__file__).resolve().parent

PAIRS = {                      # ProteinGym assay id -> curated id
    "GFP_AEQVI_Sarkisyan_2016": "avgfp",
    "CAPSD_AAV2S_Sinai_2021": "aav",
    "SPG1_STRSG_Wu_2016": "gb1",
}


def partial_spearman(a, b, c):
    """Partial rank correlation of a,b given c.

    Byte-for-byte the definition the published pipeline uses
    (`src/cdl/stats.py::partial_spearman`): rank all three, residualise the
    first two on the third by OLS, then take the PEARSON correlation of the
    residuals. Re-ranking the residuals instead (an easy slip) shifts the
    curated estimate by ~0.02, so the definition has to match exactly for
    these numbers to be comparable with the manuscript's.
    """
    from scipy.stats import rankdata
    ra, rb, rc = [rankdata(v) for v in (a, b, c)]
    Z = np.column_stack([np.ones_like(rc), rc])
    res = lambda u: u - Z @ np.linalg.lstsq(Z, u, rcond=None)[0]  # noqa: E731
    return float(np.corrcoef(res(ra), res(rb))[0, 1])


rows = []
for traj in ("t1", "t2", "t3"):
    before = pd.read_csv(HERE / f"population_before_{traj}.csv")

    variants = {
        "keep curated (adopted)": before[~before["id"].isin(PAIRS)],
        "keep ProteinGym": before[~before["id"].isin(PAIRS.values())],
        "no de-duplication": before,
    }
    for name, df in variants.items():
        df = df.dropna(subset=["eff_d", "r2_law", "nom_d"])
        pg = df[df["source"] == "ProteinGym"]
        cur = df[df["source"] == "curated"]
        rows.append({
            "traj": traj,
            "variant": name,
            "n_total": len(df),
            "n_curated": len(cur),
            "n_pg": len(pg),
            "pooled_rho_effd": float(spearmanr(df["eff_d"], df["r2_law"]).statistic),
            "pooled_rho_nomd": float(spearmanr(df["nom_d"], df["r2_law"]).statistic),
            "pg_partial_effd": partial_spearman(pg["r2_law"], pg["eff_d"], pg["nom_d"]),
            "pg_partial_nomd": partial_spearman(pg["r2_law"], pg["nom_d"], pg["eff_d"]),
            "cur_partial_effd": partial_spearman(cur["r2_law"], cur["eff_d"], cur["nom_d"]),
            "cur_partial_nomd": partial_spearman(cur["r2_law"], cur["nom_d"], cur["eff_d"]),
        })

out = pd.DataFrame(rows)
out.to_csv(HERE / "dedup_direction.csv", index=False)

lines = [
    "# WP-1: does it matter which copy of a duplicated landscape we drop?",
    "",
    "Three landscapes appear in both panels. We kept the curated copy and dropped the "
    "ProteinGym assay. The alternative is to keep the ProteinGym copy and drop the "
    "curated row (13 -> 10 curated). If the headline numbers depend on that choice, "
    "the de-duplication would be doing argumentative work it should not do.",
    "",
    "## Pooled (descriptive) Spearman rho, compressibility vs dimensionality",
    "",
    "| variant | n | rho(effective d) | rho(nominal d) |",
    "|---|---|---|---|",
]
for name in ("no de-duplication", "keep curated (adopted)", "keep ProteinGym"):
    s = out[out["variant"] == name]
    lines.append(
        f"| {name} | {int(s['n_total'].median())} | "
        f"{s['pooled_rho_effd'].median():+.3f} "
        f"[{s['pooled_rho_effd'].min():+.3f}, {s['pooled_rho_effd'].max():+.3f}] | "
        f"{s['pooled_rho_nomd'].median():+.3f} "
        f"[{s['pooled_rho_nomd'].min():+.3f}, {s['pooled_rho_nomd'].max():+.3f}] |"
    )

lines += [
    "",
    "## Confound-controlled partial correlations",
    "",
    "| variant | panel | n | partial rho(eff d \\| nom d) | partial rho(nom d \\| eff d) |",
    "|---|---|---|---|---|",
]
for name in ("no de-duplication", "keep curated (adopted)", "keep ProteinGym"):
    s = out[out["variant"] == name]
    for panel, ncol, ecol, ncol2 in (
        ("curated", "n_curated", "cur_partial_effd", "cur_partial_nomd"),
        ("ProteinGym", "n_pg", "pg_partial_effd", "pg_partial_nomd"),
    ):
        lines.append(
            f"| {name} | {panel} | {int(s[ncol].median())} | "
            f"{s[ecol].median():+.3f} [{s[ecol].min():+.3f}, {s[ecol].max():+.3f}] | "
            f"{s[ncol2].median():+.3f} [{s[ncol2].min():+.3f}, {s[ncol2].max():+.3f}] |"
        )
lines.append("")
lines.append("Median [min, max] over the three random-seed trajectories.")

(HERE / "dedup_direction.md").write_text("\n".join(lines))
(HERE / "dedup_direction.json").write_text(out.to_json(orient="records", indent=2))
print("\n".join(lines))
