#!/usr/bin/env python3
"""Study-level bootstrap CIs for the pseudoreplication-corrected correlations.

Answers R2 comment 5.2 ("report cluster-robust or study-level bootstrap
confidence intervals") and, more urgently, tests whether the study-collapsed
rho is a stable estimand at all: WP-1 de-duplication moved it from -0.438
(n=16 study groups) to -0.764 (n=13), a swing large enough that it may be
reporting small-n fragility rather than the effect of de-duplication.

Resampling unit = study group, not assay, so the interval respects the
clustering the pseudoreplication analysis identified.

Vectorised: ranks are recomputed per replicate (resampling with replacement
creates ties, which change ranks), but for all replicates at once via
rankdata(axis=1), then Pearson row-wise. Seconds, not minutes.
"""
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata, spearmanr

HERE = Path(__file__).resolve().parent
STUDY_RE = r"_([A-Za-z0-9]+_\d{4})"   # the regex the ANALYSIS uses
N_BOOT = 10000
SEED = 20261217


def study_label(assay_id: str) -> str:
    m = re.search(STUDY_RE, assay_id)
    return m.group(1) if m else assay_id


def collapse(df: pd.DataFrame) -> pd.DataFrame:
    """One row per study group: median over that study's assays."""
    return df.groupby("study")[["eff_d", "r2_law"]].median().reset_index()


def row_spearman(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Spearman rho for each row-pair of two (B, n) arrays."""
    ra = rankdata(a, axis=1)
    rb = rankdata(b, axis=1)
    ra = ra - ra.mean(axis=1, keepdims=True)
    rb = rb - rb.mean(axis=1, keepdims=True)
    num = (ra * rb).sum(axis=1)
    den = np.sqrt((ra ** 2).sum(axis=1) * (rb ** 2).sum(axis=1))
    with np.errstate(invalid="ignore", divide="ignore"):
        return num / den


def boot_rho(groups: pd.DataFrame, rng) -> np.ndarray:
    n = len(groups)
    eff = groups["eff_d"].to_numpy(float)
    law = groups["r2_law"].to_numpy(float)
    idx = rng.integers(0, n, size=(N_BOOT, n))
    r = row_spearman(eff[idx], law[idx])
    return r[np.isfinite(r)]


def jackknife(groups: pd.DataFrame):
    """Leave-one-study-out: is one group carrying the correlation?"""
    full = spearmanr(groups["eff_d"], groups["r2_law"]).statistic
    rows = []
    for i, lbl in enumerate(groups["study"]):
        sub = groups.drop(groups.index[i])
        r = spearmanr(sub["eff_d"], sub["r2_law"]).statistic
        rows.append({"dropped": str(lbl), "rho": float(r), "delta": float(r - full)})
    rows.sort(key=lambda d: abs(d["delta"]), reverse=True)
    return float(full), rows


rng = np.random.default_rng(SEED)
report = {}

lines = [
    "# WP-1 / R2-5.2: study-level bootstrap CIs for the study-collapsed correlation",
    "",
    "Resampling unit is the **study group**, not the assay, so the interval respects "
    "the clustering that the four-level pseudoreplication analysis identified. "
    f"{N_BOOT:,} replicates, seed {SEED}. Spearman rho between study-median effective "
    "dimensionality and study-median compressibility.",
    "",
]

for traj in ("t1", "t2", "t3"):
    blk = {}
    for tag in ("before", "after"):
        df = pd.read_csv(HERE / f"population_{tag}_{traj}.csv")
        pg = df[df["source"] == "ProteinGym"].copy()
        pg["study"] = pg["id"].map(study_label)
        groups = collapse(pg)

        boots = boot_rho(groups, rng)
        full, jack = jackknife(groups)
        lo, hi = np.percentile(boots, [2.5, 97.5])
        blk[tag] = {
            "n_groups": int(len(groups)),
            "n_assays": int(len(pg)),
            "rho": full,
            "ci95": [float(lo), float(hi)],
            "ci_width": float(hi - lo),
            "boot_n": int(boots.size),
            "frac_boots_weaker_than_-0.5": float((boots > -0.5).mean()),
            "frac_boots_positive": float((boots > 0).mean()),
            "jackknife_top3": jack[:3],
            "studies": list(map(str, groups["study"])),
        }
    report[traj] = blk

lines += [
    "## Study-collapsed rho, before vs after de-duplication",
    "",
    "| traj | | n groups | n assays | rho | 95% CI | CI width |",
    "|---|---|---|---|---|---|---|",
]
for traj in ("t1", "t2", "t3"):
    for tag in ("before", "after"):
        b = report[traj][tag]
        lines.append(
            f"| {traj} | {tag} dedup | {b['n_groups']} | {b['n_assays']} | "
            f"{b['rho']:+.3f} | [{b['ci95'][0]:+.3f}, {b['ci95'][1]:+.3f}] | "
            f"{b['ci_width']:.3f} |"
        )

lines += [
    "",
    "## How fragile is it?",
    "",
    "| traj | | P(rho weaker than -0.5) | P(rho >= 0) |",
    "|---|---|---|---|",
]
for traj in ("t1", "t2", "t3"):
    for tag in ("before", "after"):
        b = report[traj][tag]
        lines.append(
            f"| {traj} | {tag} dedup | {b['frac_boots_weaker_than_-0.5']:.3f} | "
            f"{b['frac_boots_positive']:.4f} |"
        )

lines += [
    "",
    "## Leave-one-study-out (after de-duplication)",
    "",
    "If a single study group carried the correlation, dropping it would move rho a lot. "
    "Three largest movers per trajectory:",
    "",
    "| traj | study dropped | rho without it | change |",
    "|---|---|---|---|",
]
for traj in ("t1", "t2", "t3"):
    for j in report[traj]["after"]["jackknife_top3"]:
        lines.append(
            f"| {traj} | {j['dropped']} | {j['rho']:+.3f} | {j['delta']:+.3f} |"
        )
lines.append("")

(HERE / "study_bootstrap.json").write_text(json.dumps(report, indent=2))
(HERE / "study_bootstrap.md").write_text("\n".join(lines))
print("\n".join(lines))
