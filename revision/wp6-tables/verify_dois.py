#!/usr/bin/env python3
"""WP-6: resolve every DOI in the registry's sources and record what came back.

Every DOI used anywhere in the panel is resolved through doi.org content negotiation
(Citation Style Language JSON) and the returned first author / year / journal / title is
written out verbatim so a human can check the match against the dataset it is attached to.
Nothing is inferred: a DOI that does not resolve is recorded as 'unresolved', never replaced.

Writes:  doi_verification.csv   columns: doi, status, resolved, first_author, year,
                                         container, title, checked_utc

Run:  /usr/bin/python3 verify_dois.py
"""
from __future__ import annotations

import datetime
import json
import os
import time
import urllib.error
import urllib.request

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.normpath(os.path.join(HERE, "..", "analysis-base"))

HEADERS = {"Accept": "application/vnd.citationstyles.csl+json",
           "User-Agent": "metadata-registry-script/1.0"}


def collect_dois():
    dois = set()
    cm = pd.read_csv(os.path.join(HERE, "curated_metadata.csv"))
    for col in ("study_doi", "secondary_doi"):
        dois |= {str(d).strip() for d in cm[col] if str(d).strip() not in ("NA", "nan", "")}
    ref = pd.read_csv(os.path.join(BASE, "data", "proteingym", "proteingym_ref.csv"))
    pg = pd.read_csv(os.path.join(BASE, "results", "proteingym_t3.csv"))
    drop = {"GFP_AEQVI_Sarkisyan_2016", "CAPSD_AAV2S_Sinai_2021", "SPG1_STRSG_Wu_2016"}
    sub = ref.set_index("DMS_id").loc[[i for i in pg.id if i not in drop]]
    dois |= {str(d).strip() for d in sub["jo"] if str(d).strip() not in ("NA", "nan", "")}
    # the two data-archive DOIs cited in the manuscript, plus ProteinGym itself
    dois |= {"10.5281/zenodo.21238983", "10.5281/zenodo.15293562",
             "10.1101/2023.12.07.570727"}
    # WP-6 corrections to the ProteinGym reference file (see PG_DOI_FIX in build_registry.py):
    # both the value ProteinGym records and the corrected value are checked, so the log shows why.
    dois |= {"10.1101/2022.12.06.519122", "10.1038/s41586-023-06954-0"}
    return sorted(dois)


def resolve(doi):
    req = urllib.request.Request("https://doi.org/" + doi, headers=HEADERS)
    try:
        with urllib.request.urlopen(req, timeout=45) as r:
            j = json.load(r)
    except urllib.error.HTTPError as e:
        return dict(status="unresolved-http-%d" % e.code)
    except Exception as e:                                     # noqa: BLE001
        return dict(status="unresolved-%s" % type(e).__name__)
    au = j.get("author") or [{}]
    fa = au[0].get("family") or au[0].get("literal") or "?"
    issued = j.get("issued", {}).get("date-parts", [["?"]])
    yr = issued[0][0] if issued and issued[0] else "?"
    ct = j.get("container-title")
    if isinstance(ct, list):
        ct = "; ".join(ct) if ct else ""
    title = j.get("title")
    if isinstance(title, list):
        title = "; ".join(title)
    title = " ".join(str(title).split())
    return dict(status="resolved", first_author=fa, year=yr, container=ct or "NA", title=title,
                resolved="%s (%s) %s - %s" % (fa, yr, ct or "NA", title),
                n_authors=len(j.get("author") or []))


def main():
    now = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    rows = []
    for d in collect_dois():
        r = resolve(d)
        r.update(doi=d, checked_utc=now)
        rows.append(r)
        print("%-34s %s | %s" % (d, r["status"], r.get("resolved", "")))
        time.sleep(0.3)
    cols = ["doi", "status", "resolved", "first_author", "year", "container", "title",
            "n_authors", "checked_utc"]
    df = pd.DataFrame(rows).reindex(columns=cols)
    df.to_csv(os.path.join(HERE, "doi_verification.csv"), index=False)
    print("\n%d DOIs checked, %d resolved, %d unresolved"
          % (len(df), (df.status == "resolved").sum(), (df.status != "resolved").sum()))
    bad = df[df.status != "resolved"]
    if len(bad):
        print("UNRESOLVED:", list(bad.doi))


if __name__ == "__main__":
    main()
