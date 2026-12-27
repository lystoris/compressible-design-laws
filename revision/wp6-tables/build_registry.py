#!/usr/bin/env python3
"""WP-6: build the per-landscape metadata registry (the machine-readable supplementary table).

One row per landscape in the de-duplicated n=79 panel (13 curated + 66 ProteinGym).

Reads (never writes) :
  analysis-base/data/cleaned/manifest.csv            curated provenance as recorded by the authors
  analysis-base/data/cleaned/<id>.csv                curated design->phenotype tables
  analysis-base/data/proteingym/proteingym_ref.csv   ProteinGym reference metadata
  analysis-base/data/proteingym/DMS_ProteinGym_substitutions/<DMS_id>.csv
  analysis-base/results/panel_t{1,2,3}.csv           curated results, three trajectories
  analysis-base/results/proteingym_t{1,2,3}.csv      ProteinGym results, three trajectories
  wp6-tables/curated_metadata.csv                    WP-6 verified curated metadata overlay
  wp6-tables/uniprot_resolved.json                   WP-6 UniProt accession cache (see fetch_uniprot.py)
  wp6-tables/doi_verification.csv                    WP-6 DOI resolution log (see verify_dois.py)

Writes (only into wp6-tables/):
  landscape_registry.csv

NOTHING is hardcoded from the submitted tables: every numeric value is read from results/.

Run:  /usr/bin/python3 build_registry.py
      (from inside wp6-tables/; PYTHONPATH=../analysis-base/src needed only for --with-encoded-cols)
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import re
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.normpath(os.path.join(HERE, "..", "analysis-base"))
CLEANED = os.path.join(BASE, "data", "cleaned")
PGDIR = os.path.join(BASE, "data", "proteingym")
PGASSAY = os.path.join(PGDIR, "DMS_ProteinGym_substitutions")
RESULTS = os.path.join(BASE, "results")
TRAJ = ["t1", "t2", "t3"]

# WP-1: three ProteinGym assays duplicate curated rows, byte-for-byte in variant count.
DEDUP_DROP = {
    "GFP_AEQVI_Sarkisyan_2016": "avgfp",
    "CAPSD_AAV2S_Sinai_2021": "aav",
    "SPG1_STRSG_Wu_2016": "gb1",
}

# Compressibility classes, exactly as implemented in cdl/ + tables/make_tables.py.
FULL_T, PARTIAL_T = 0.7, 0.4

SUBSAMPLE_CAP = {"curated": 2000, "proteingym": 1500}   # run_panel.py --max-n / run_proteingym.py --max-n

# Corrections to the ProteinGym reference file, each verified against doi.org / the bioRxiv API.
# Keyed by DMS_id -> (corrected study DOI, published-version DOI, note). Nothing is guessed: the
# original recorded value is kept in study_doi_as_recorded.
PG_DOI_FIX = {
    "RASK_HUMAN_Weng_2022_binding-DARPin_K55": (
        "10.1101/2022.12.06.519122", "10.1038/s41586-023-06954-0",
        "ProteinGym records DOI 10.1101/2022.12.06.519127, which returns HTTP 404 at doi.org and "
        "'no posts found' from the bioRxiv API. The sibling assay RASK_HUMAN_Weng_2022_abundance "
        "carries 10.1101/2022.12.06.519122, which resolves to the identical title "
        "(Weng, Faure, Lehner 2022); corrected to that value."),
    "RASK_HUMAN_Weng_2022_abundance": (
        "10.1101/2022.12.06.519122", "10.1038/s41586-023-06954-0",
        "ProteinGym cites the preprint; the peer-reviewed version is Weng, Faure, Escobedo & Lehner, "
        "Nature (2024), DOI 10.1038/s41586-023-06954-0 (verified via Crossref)."),
}


def compress_class(r2):
    if not np.isfinite(r2):
        return "NA"
    if r2 >= FULL_T:
        return "full"
    if r2 >= PARTIAL_T:
        return "partial"
    return "none"


def med_min_max(vals):
    v = np.asarray(vals, float)
    return float(np.median(v)), float(v.min()), float(v.max())


def _rows_in(path):
    """Number of data rows in a CSV, without loading it."""
    if not os.path.exists(path):
        return None
    with open(path, "rb") as fh:
        return max(0, sum(1 for _ in fh) - 1)


def _encoded_cols(stream, legacy_id, enc, seed=3):
    """Number of encoded design columns (p) actually handed to the search. Needs cdl on PYTHONPATH."""
    from cdl.encoding import load, parse_aa
    if stream == "curated":
        X, y, feat, groups, nomd = load(os.path.join(CLEANED, legacy_id + ".csv"), enc,
                                        max_n=SUBSAMPLE_CAP["curated"], seed=seed)
        return int(X.shape[1])
    df = pd.read_csv(os.path.join(PGASSAY, legacy_id + ".csv"),
                     usecols=["mutant", "DMS_score"]).dropna(subset=["DMS_score"])
    if len(df) > SUBSAMPLE_CAP["proteingym"]:
        df = df.sample(SUBSAMPLE_CAP["proteingym"], random_state=seed)
    aas = df["mutant"].apply(parse_aa)
    pos = sorted({p for d in aas for p in d})
    n = 0
    for p in pos:
        letters = sorted({d.get(p, "_") for d in aas})
        if len(letters) >= 2:
            n += len(letters) - 1
    return int(n)


def phenotype_range(stream, legacy_id):
    if stream == "curated":
        p = os.path.join(CLEANED, legacy_id + ".csv")
        col = "phenotype"
    else:
        p = os.path.join(PGASSAY, legacy_id + ".csv")
        col = "DMS_score"
    if not os.path.exists(p):
        return None, None
    s = pd.read_csv(p, usecols=[col])[col].astype(float).dropna()
    return float(s.min()), float(s.max())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--with-encoded-cols", action="store_true",
                    help="also compute the encoded column count p per landscape (slower; needs cdl)")
    args = ap.parse_args()

    man = pd.read_csv(os.path.join(CLEANED, "manifest.csv")).set_index("id")
    # keep_default_na=False: "NA" in this overlay is a DELIBERATE 'not verifiable' marker, not a null.
    cur_meta = pd.read_csv(os.path.join(HERE, "curated_metadata.csv"),
                           keep_default_na=False).set_index("legacy_id")
    ref = pd.read_csv(os.path.join(PGDIR, "proteingym_ref.csv")).set_index("DMS_id")
    uni = json.load(open(os.path.join(HERE, "uniprot_resolved.json")))
    # entry-name -> record, plus a mnemonic alias map for stale ProteinGym mnemonics
    uni_by_name = dict(uni)
    # fetch_uniprot.py keys records by the CURRENT entry name and records the stale mnemonic it
    # was reached from, so build the alias map from the cache rather than hardcoding it.
    ALIAS = {v["stale_mnemonic"]: k for k, v in uni.items() if "stale_mnemonic" in v}

    dv = {}
    dvp = os.path.join(HERE, "doi_verification.csv")
    if os.path.exists(dvp):
        dv = pd.read_csv(dvp).set_index("doi").to_dict("index")

    cur = {t: pd.read_csv(os.path.join(RESULTS, "panel_%s.csv" % t)).set_index("id") for t in TRAJ}
    pgr = {t: pd.read_csv(os.path.join(RESULTS, "proteingym_%s.csv" % t)).set_index("id") for t in TRAJ}

    rows = []

    # ---------------- curated stream ----------------
    for lid in cur["t3"].index:
        if lid not in cur_meta.index:
            print("[warn] no WP-6 metadata overlay for curated id %r - skipping" % lid, file=sys.stderr)
            continue
        m = cur_meta.loc[lid]
        mm = man.loc[lid] if lid in man.index else None
        effd = med_min_max([cur[t].loc[lid, "eff_d"] for t in TRAJ])
        r2l = med_min_max([cur[t].loc[lid, "r2_law"] for t in TRAJ])
        r2b = med_min_max([cur[t].loc[lid, "r2_bb"] for t in TRAJ])
        n_an = int(cur["t3"].loc[lid, "N"])
        n_tot = _rows_in(os.path.join(CLEANED, lid + ".csv"))
        pmin, pmax = phenotype_range("curated", lid)
        nom_d = int(cur["t3"].loc[lid, "nom_d"])
        nom_rec = int(mm["nominal_d"]) if mm is not None and str(mm["nominal_d"]).isdigit() else "NA"
        doi = str(m["study_doi"])
        rows.append(dict(
            landscape_id=m["landscape_id"], legacy_id=lid, stream="curated",
            study_key=m["study_key"], study_first_author=m["study_first_author"],
            study_year=m["study_year"], study_key_note="NA",
            study_doi=doi, study_doi_as_recorded=doi,
            doi_status=dv.get(doi, {}).get("status", "not-checked" if doi != "nan" else "NA"),
            doi_resolved_citation=dv.get(doi, {}).get("resolved", "NA"),
            secondary_doi=m["secondary_doi"], secondary_doi_note=m["secondary_doi_note"],
            accession_type=m["accession_type"], accession=m["accession"],
            organism=m["organism"], organism_taxid=m["organism_taxid"], taxon_group=m["taxon_group"],
            target=m["target"], phenotype_measured=m["phenotype_measured"],
            phenotype_units=m["phenotype_units"], phenotype_scale=m["phenotype_scale"],
            phenotype_observed_min=pmin, phenotype_observed_max=pmax,
            assay=m["assay"], assay_method=m["assay_method"],
            N_total=n_tot, N_analysed=n_an, subsample_cap=SUBSAMPLE_CAP["curated"],
            encoding_layout=(mm["encoding"] if mm is not None else "NA"),
            encoding_detail=m["encoding_detail"],
            n_encoded_columns="", nominal_d=nom_d, nominal_d_recorded_in_manifest=nom_rec,
            effective_d_median=round(effd[0], 2), effective_d_min=round(effd[1], 2),
            effective_d_max=round(effd[2], 2),
            compressibility_r2det_median=round(r2l[0], 3), compressibility_r2det_min=round(r2l[1], 3),
            compressibility_r2det_max=round(r2l[2], 3),
            blackbox_r2det_median=round(r2b[0], 3), blackbox_r2det_min=round(r2b[1], 3),
            blackbox_r2det_max=round(r2b[2], 3),
            compressibility_class=compress_class(r2l[0]),
            domain=("simulator" if lid == "vanlent-simulator"
                    else "protein" if lid in {"poelwijk", "gb1", "avgfp", "aav"} else "metabolic"),
            selection_label=str(cur["t3"].loc[lid, "group"]),
            data_source_file=m["data_source_file"], data_source_url=m["data_source_url"],
            raw_source_provenance=m["raw_source_provenance"],
            status=(mm["status"] if mm is not None else "NA"),
            deduplicated_against=m["deduplicated_against"],
            notes=m["metadata_notes"]))

    # ---------------- ProteinGym stream ----------------
    for aid in pgr["t3"].index:
        if aid in DEDUP_DROP:
            continue
        r = ref.loc[aid]
        effd = med_min_max([pgr[t].loc[aid, "eff_d"] for t in TRAJ])
        r2l = med_min_max([pgr[t].loc[aid, "r2_law"] for t in TRAJ])
        r2b = med_min_max([pgr[t].loc[aid, "r2_bb"] for t in TRAJ])
        mnem = str(r["UniProt_ID"])
        u = uni_by_name.get(ALIAS.get(mnem, mnem), {})
        doi_recorded = str(r["jo"])
        fix = PG_DOI_FIX.get(aid)
        doi = fix[0] if fix else doi_recorded
        sec_doi = fix[1] if fix else "NA"
        sec_note = fix[2] if fix else (
            "ProteinGym mnemonic %s is stale; UniProt now uses %s (accession unchanged)"
            % (mnem, ALIAS[mnem]) if mnem in ALIAS else "NA")
        # study_key: the SAME Author_Year convention as the curated stream. It is taken from the
        # TRAILING Author_Year of the assay identifier -- the key the analysis itself groups on
        # (build_figure_data.py) and the one the Methods document -- NOT from i.split("_")[1],
        # which yields the organism code. The ProteinGym reference file's own first_author/year
        # are carried alongside, and any disagreement between the two is recorded explicitly.
        m_sk = re.search(r"_([A-Za-z0-9]+_\d{4})", aid)
        key_from_ref = "%s_%s" % (str(r["first_author"]).replace(" ", ""), int(r["year"]))
        study_key = m_sk.group(1) if m_sk else key_from_ref
        key_note = ("NA" if study_key.lower() == key_from_ref.lower() else
                    "ProteinGym's assay identifier encodes %s while its reference file records "
                    "first_author=%s, year=%d (the preprint vs published year). The identifier "
                    "form is used as the grouping key because the analysis and the Methods both "
                    "take study membership from the identifier; the bibliographic year is %d."
                    % (study_key, r["first_author"], int(r["year"]), int(r["year"])))
        pmin, pmax = phenotype_range("proteingym", aid)
        rows.append(dict(
            landscape_id=aid, legacy_id=aid, stream="proteingym",
            study_key=study_key, study_key_note=key_note,
            study_first_author=r["first_author"], study_year=int(r["year"]),
            study_doi=doi, study_doi_as_recorded=doi_recorded,
            doi_status=dv.get(doi, {}).get("status", "not-checked"),
            doi_resolved_citation=dv.get(doi, {}).get("resolved", "NA"),
            secondary_doi=sec_doi, secondary_doi_note=sec_note,
            accession_type="uniprot_accession", accession=u.get("accession", "NA"),
            organism=r["source_organism"], organism_taxid=u.get("taxon_id", "NA"),
            taxon_group=r["taxon"],
            target="%s (%s); region mutated %s of %d aa" % (r["molecule_name"], mnem,
                                                            r["region_mutated"], int(r["seq_len"])),
            phenotype_measured=r["raw_DMS_phenotype_name"],
            phenotype_units="dimensionless (DMS score, as deposited by ProteinGym)",
            phenotype_scale="continuous; directionality %s; ProteinGym DMS_score column"
                            % r["raw_DMS_directionality"],
            phenotype_observed_min=pmin, phenotype_observed_max=pmax,
            assay=r["selection_assay"], assay_method=r["selection_type"],
            N_total=_rows_in(os.path.join(PGASSAY, aid + ".csv")),
            N_analysed=int(pgr["t3"].loc[aid, "N"]), subsample_cap=SUBSAMPLE_CAP["proteingym"],
            encoding_layout="mutation_list",
            encoding_detail="per-position amino-acid one-hot, one group per mutated position, "
                            "one reference level dropped per position",
            n_encoded_columns="", nominal_d=int(pgr["t3"].loc[aid, "nom_d"]),
            nominal_d_recorded_in_manifest="NA",
            effective_d_median=round(effd[0], 2), effective_d_min=round(effd[1], 2),
            effective_d_max=round(effd[2], 2),
            compressibility_r2det_median=round(r2l[0], 3), compressibility_r2det_min=round(r2l[1], 3),
            compressibility_r2det_max=round(r2l[2], 3),
            blackbox_r2det_median=round(r2b[0], 3), blackbox_r2det_min=round(r2b[1], 3),
            blackbox_r2det_max=round(r2b[2], 3),
            compressibility_class=compress_class(r2l[0]),
            domain="protein", selection_label="protein-dms",
            data_source_file="proteingym/DMS_ProteinGym_substitutions/%s.csv" % aid,
            data_source_url="https://doi.org/10.5281/zenodo.15293562",
            raw_source_provenance="ProteinGym %s substitution benchmark, raw file %s"
                                  % (r["ProteinGym_version"], r["raw_DMS_filename"]),
            status="clean", deduplicated_against="NA",
            notes=r["title"]))

    df = pd.DataFrame(rows)

    if args.with_encoded_cols:
        df["n_encoded_columns"] = [
            _encoded_cols(s, l, e) for s, l, e in zip(df["stream"], df["legacy_id"], df["encoding_layout"])]

    # sanity: the participation ratio is bounded above by the number of groups
    bad = df[df.effective_d_max > df.nominal_d + 1e-9]
    assert bad.empty, "effective d exceeds nominal d for: %s" % list(bad.landscape_id)

    df = df.sort_values(["stream", "compressibility_r2det_median"], ascending=[True, False])
    out = os.path.join(HERE, "landscape_registry.csv")
    df.to_csv(out, index=False, quoting=csv.QUOTE_MINIMAL)
    print("WROTE %s : %d landscapes (%d curated + %d ProteinGym); %d dropped as duplicates"
          % (out, len(df), (df.stream == "curated").sum(), (df.stream == "proteingym").sum(),
             len(DEDUP_DROP)))
    print("  compressibility classes:", df.compressibility_class.value_counts().to_dict())
    print("  distinct study_key:", df.study_key.nunique(),
          "| non-Tsuboyama studies:", df.loc[df.study_key != "Tsuboyama_2023", "study_key"].nunique())
    print("  rows with study_doi == NA:",
          list(df.loc[df.study_doi.isin(["NA", "nan"]), "landscape_id"]))
    print("  rows with phenotype_units == NA:",
          list(df.loc[df.phenotype_units == "NA", "landscape_id"]))


if __name__ == "__main__":
    main()
