#!/usr/bin/env python3
"""WP-6: write the provenance manifest linking every cleaned/regenerated table to its raw sources.

For each output in wp6-tables/ and each input it was built from, record: relative path,
SHA-256, byte size, row count (for CSVs), and the role the file plays. Paths are recorded
relative to the DD-revision round root so the manifest stays valid when the tree is moved.

Writes manifest.csv (one row per file) and manifest-edges.csv (one row per output->input edge).

Run: /usr/bin/python3 build_manifest.py
"""
from __future__ import annotations

import datetime
import hashlib
import os

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
NEWWORK = os.path.normpath(os.path.join(HERE, ".."))
ROUND = os.path.normpath(os.path.join(NEWWORK, ".."))
BASE = os.path.join(NEWWORK, "analysis-base")
PAPER = os.path.normpath(os.path.join(ROUND, "..", "..", "..", "paper"))

# output -> (role, [input paths])  All paths absolute here; recorded relative below.
OUTPUTS = {
    "landscape_registry.csv": ("machine-readable supplementary table: 79 landscapes x 52 fields", [
        os.path.join(BASE, "data", "cleaned", "manifest.csv"),
        os.path.join(BASE, "data", "proteingym", "proteingym_ref.csv"),
        os.path.join(HERE, "curated_metadata.csv"),
        os.path.join(HERE, "uniprot_resolved.json"),
        os.path.join(HERE, "doi_verification.csv"),
    ] + [os.path.join(BASE, "results", "panel_%s.csv" % t) for t in ("t1", "t2", "t3")]
      + [os.path.join(BASE, "results", "proteingym_%s.csv" % t) for t in ("t1", "t2", "t3")]),
    "Table1_panel.csv": ("Table 1, 13 curated landscapes", [os.path.join(HERE, "landscape_registry.csv")]),
    "Table1_panel.md": ("Table 1, typeset view + footnote", [os.path.join(HERE, "landscape_registry.csv")]),
    "TableS1_proteingym.csv": ("Table S1, 66 ProteinGym assays", [os.path.join(HERE, "landscape_registry.csv")]),
    "TableS1_proteingym.md": ("Table S1, typeset view + footnote", [os.path.join(HERE, "landscape_registry.csv")]),
    "TableS2_trajectories.csv": ("Table S2, per-trajectory robustness", [
        os.path.join(HERE, "landscape_registry.csv")]
        + [os.path.join(BASE, "results", "panel_%s.csv" % t) for t in ("t1", "t2", "t3")]),
    "doi_verification.csv": ("DOI resolution log (doi.org content negotiation)", [
        os.path.join(HERE, "curated_metadata.csv"),
        os.path.join(BASE, "data", "proteingym", "proteingym_ref.csv")]),
    "uniprot_resolved.json": ("UniProt accession cache (UniProt REST API)", [
        os.path.join(BASE, "data", "proteingym", "proteingym_ref.csv")]),
    "negative_r2_diagnostics.csv": ("per-fold evidence behind every negative R2det", [
        os.path.join(BASE, "data", "cleaned", "tryptophan.csv"),
        os.path.join(BASE, "data", "cleaned", "smanski-nif.csv"),
        os.path.join(BASE, "data", "cleaned", "gb1.csv"),
        os.path.join(BASE, "src", "cdl", "compressibility.py"),
        os.path.join(BASE, "src", "cdl", "blackbox.py"),
        os.path.join(BASE, "src", "cdl", "stats.py")]),
}

# Raw primary sources, recorded for traceability (READ-ONLY; never modified by WP-6).
RAW = {
    "beta-carotene": ["Tu 2026 Metab Eng - beta-carotene/beta-carotene.csv",
                      "Tu 2026 Metab Eng - beta-carotene/carotene_ml_framework.r"],
    "tryptophan": ["Zhang 2020 Nat Commu - tryptophan/tryptophan.csv"],
    "limonene": ["Radivojević 2020 Nat Commun - limonene/Limonene_data_for_ART.csv"],
    "isoprenol": ["Carruthers 2025 Nat Commun - isoprenol/Isoprenol_250317_All_Data.csv"],
    "jervis-RBS": ["Jervis 2019 ACS SynBio - RBS limonene/jervis_rbs_limonene.csv"],
    "vanlent-pCA": ["van Lent 2025 bioRxiv - pCA/vanlent_pcoumaric.csv"],
    "vanlent-simulator": ["van Lent 2023 ACS SynBio - simulator/simulator_combinatorial.csv"],
    "poelwijk": ["Poelwijk 2019 Nat Commun/41467_2019_12130_MOESM7_ESM.xlsx"],
    "gb1": ["Wu 2016 eLife - GB1/SPG1_STRSG_Wu_2016.csv"],
    "avgfp": ["Sarkisyan 2016 Nature - avGFP/GFP_AEQVI_Sarkisyan_2016.csv"],
    "aav": ["Bryant 2021 Nat Biotechnol - AAV/CAPSD_AAV2S_Sinai_2021.csv"],
    "smanski-nif": ["Smanski 2014 Nat Biotechnol /41587_2014_BFnbt3063_MOESM30_ESM.xlsx"],
    "pca-paperA": ["van der Hoek 2024 ACS SynBio - pCA/complete_dataset.csv"],
}


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def rows_in(path):
    if not path.lower().endswith(".csv"):
        return ""
    with open(path, "rb") as fh:
        return max(0, sum(1 for _ in fh) - 1)


def rel(path):
    try:
        return os.path.relpath(path, ROUND)
    except ValueError:
        return path


def describe(path, role, kind):
    if not os.path.exists(path):
        return dict(path=rel(path), kind=kind, role=role, exists=False,
                    sha256="FILE-NOT-PRESENT", bytes="", rows="")
    return dict(path=rel(path), kind=kind, role=role, exists=True,
                sha256=sha256(path), bytes=os.path.getsize(path), rows=rows_in(path))


def main():
    files, edges, seen = [], [], set()

    def add(path, role, kind):
        if path in seen:
            return
        seen.add(path)
        files.append(describe(path, role, kind))

    for out, (role, ins) in OUTPUTS.items():
        add(os.path.join(HERE, out), role, "output")
        for i in ins:
            add(i, "input to %s" % out, "input")
            edges.append(dict(output=out, input=rel(i),
                              input_sha256=describe(i, "", "")["sha256"]))

    # scripts
    for s in ("build_registry.py", "make_tables_fixed.py", "verify_dois.py", "fetch_uniprot.py",
              "explain_negative_r2.py", "build_manifest.py", "curated_metadata.csv",
              "data-dictionary.md", "wp6-findings.md", "consistency-audit.md",
              "make_tables_ORIGINAL.py", "negative_r2_diagnostics.log",
              "manifest-edges.csv", "landscape_registry.csv"):
        add(os.path.join(HERE, s), "WP-6 script or document", "wp6")

    # raw primary sources, read-only
    for lid, paths in RAW.items():
        for p in paths:
            add(os.path.join(PAPER, "datasets", p),
                "raw primary source for curated landscape %r (READ-ONLY)" % lid, "raw-source")

    # the original generator this one replaces
    add(os.path.join(BASE, "tables", "make_tables.py"),
        "ORIGINAL generator replaced by make_tables_fixed.py (READ-ONLY, unmodified)", "input")
    for f in ("Table1_panel.csv", "TableS1_proteingym.csv", "TableS2_trajectories.csv"):
        add(os.path.join(BASE, "tables", f),
            "SUBMITTED table superseded by the wp6-tables copy (READ-ONLY, unmodified)", "input")

    now = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    fdf = pd.DataFrame(files)
    fdf["manifest_written_utc"] = now
    fdf["paths_relative_to"] = rel(ROUND) or "."
    fdf.to_csv(os.path.join(HERE, "manifest.csv"), index=False)
    pd.DataFrame(edges).to_csv(os.path.join(HERE, "manifest-edges.csv"), index=False)
    missing = fdf[~fdf.exists]
    print("WROTE manifest.csv (%d files) and manifest-edges.csv (%d edges)"
          % (len(fdf), len(edges)))
    print("  paths are relative to:", os.path.abspath(ROUND))
    if len(missing):
        print("  NOT PRESENT (%d):" % len(missing))
        for p in missing.path:
            print("   ", p)


if __name__ == "__main__":
    main()
