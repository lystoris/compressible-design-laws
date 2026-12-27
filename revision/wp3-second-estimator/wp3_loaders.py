#!/usr/bin/env python3
"""Landscape loaders for WP-3, calling the authors' own code unmodified.

Curated panel  -> cdl.encoding.load(path, encoding, max_n, seed)
ProteinGym     -> scripts/run_proteingym.py::load_assay

Trajectory t3 settings, matched to the published run so that the alternative estimators
are computed on EXACTLY the same design subsample as the published eff_d column:
  seed        = 3            (run_panel/run_proteingym map t3 -> seed 3)
  max_n       = 2000 (panel) / 1500 (ProteinGym)
"""
from __future__ import annotations

import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.abspath(os.path.join(HERE, "..", "analysis-base"))
sys.path.insert(0, os.path.join(BASE, "src"))
sys.path.insert(0, os.path.join(BASE, "scripts"))

from cdl.encoding import load as _panel_load          # noqa: E402
from run_proteingym import load_assay as _pg_load      # noqa: E402

T3_SEED = 3
PANEL_MAX_N = 2000
PG_MAX_N = 1500
DATA_CLEAN = os.path.join(BASE, "data", "cleaned")
DATA_PG = os.path.join(BASE, "data", "proteingym")


def panel_encodings():
    import pandas as pd
    man = pd.read_csv(os.path.join(DATA_CLEAN, "manifest.csv"))
    return dict(zip(man.id, man.encoding))


_ENC = None


def load_landscape(did, source, seed=T3_SEED):
    """Returns (X, y, feat, groups, nom_d) or None."""
    global _ENC
    if source == "curated":
        if _ENC is None:
            _ENC = panel_encodings()
        return _panel_load(os.path.join(DATA_CLEAN, f"{did}.csv"), _ENC[did],
                           max_n=PANEL_MAX_N, seed=seed)
    return _pg_load(did, DATA_PG, PG_MAX_N, seed)
