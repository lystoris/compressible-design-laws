#!/usr/bin/env python3
"""WP-6: resolve ProteinGym's UniProt mnemonics to stable primary accessions.

ProteinGym's reference file carries a `UniProt_ID` column holding UniProt *entry names*
(mnemonics such as GFP_AEQVI), which are not stable identifiers - UniProt renames them.
Accessions are stable, so the registry publishes the accession. This script queries the
UniProt REST API one mnemonic at a time (an exact `id:` lookup; a batched OR-query returns
fuzzy matches and must not be used) and falls back to an accession lookup when the mnemonic
is no longer current.

Nothing is invented: a mnemonic that resolves to nothing is reported, not replaced.

Writes uniprot_resolved.json  {entry_name: {accession, entry_name, protein_name, organism,
                                           taxon_id, length, resolved_via}}

Run: /usr/bin/python3 fetch_uniprot.py
"""
from __future__ import annotations

import json
import os
import sys
import time
import urllib.parse
import urllib.request

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.normpath(os.path.join(HERE, "..", "analysis-base"))
FIELDS = "accession,id,protein_name,organism_name,organism_id,length"
UA = {"User-Agent": "metadata-registry-script/1.0"}
DEDUP_DROP = {"GFP_AEQVI_Sarkisyan_2016", "CAPSD_AAV2S_Sinai_2021", "SPG1_STRSG_Wu_2016"}


def _get(query):
    url = ("https://rest.uniprot.org/uniprotkb/search?query=%s&fields=%s&format=json&size=10"
           % (urllib.parse.quote(query), FIELDS))
    with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=60) as r:
        return json.load(r).get("results", [])


def _record(res, via):
    pdsc = res.get("proteinDescription", {})
    name = pdsc.get("recommendedName", {}).get("fullName", {}).get("value")
    if name is None:
        sub = pdsc.get("submissionNames", [])
        name = sub[0]["fullName"]["value"] if sub else None
    return dict(accession=res["primaryAccession"], entry_name=res["uniProtkbId"],
                protein_name=name, organism=res.get("organism", {}).get("scientificName"),
                taxon_id=res.get("organism", {}).get("taxonId"),
                length=res.get("sequence", {}).get("length"), resolved_via=via)


def resolve(mnemonic):
    """Exact mnemonic lookup; if that fails, treat the mnemonic's prefix as an accession."""
    hits = _get("id:%s" % mnemonic)
    for h in hits:
        if h["uniProtkbId"].upper() == mnemonic.upper():
            return _record(h, "id:%s" % mnemonic)
    prefix = mnemonic.split("_")[0]
    if prefix and prefix[0].isalnum() and len(prefix) in (6, 10):
        hits = _get("accession:%s" % prefix)
        for h in hits:
            if h["primaryAccession"].upper() == prefix.upper():
                rec = _record(h, "accession:%s (mnemonic %s is stale)" % (prefix, mnemonic))
                rec["stale_mnemonic"] = mnemonic
                return rec
    return None


def main():
    ref = pd.read_csv(os.path.join(BASE, "data", "proteingym", "proteingym_ref.csv")).set_index("DMS_id")
    pg = pd.read_csv(os.path.join(BASE, "results", "proteingym_t3.csv"))
    ids = [i for i in pg.id if i not in DEDUP_DROP]
    mnemonics = sorted(set(ref.loc[ids, "UniProt_ID"]))

    out, failed = {}, []
    for m in mnemonics:
        rec = resolve(m)
        if rec is None:
            failed.append(m)
            print("  [FAIL] %s did not resolve" % m)
        else:
            out[rec["entry_name"]] = rec
            flag = "" if rec["entry_name"] == m else "  <- renamed from %s" % m
            print("  %-14s -> %-10s %s%s" % (m, rec["accession"], rec["organism"], flag))
        time.sleep(0.25)

    json.dump(out, open(os.path.join(HERE, "uniprot_resolved.json"), "w"), indent=1, sort_keys=True)
    print("\nresolved %d of %d mnemonics" % (len(out), len(mnemonics)))
    if failed:
        print("UNRESOLVED (recorded as NA in the registry, never guessed):", failed)
        sys.exit(0)


if __name__ == "__main__":
    main()
