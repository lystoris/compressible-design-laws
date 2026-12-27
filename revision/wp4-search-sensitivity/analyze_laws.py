#!/usr/bin/env python3
"""WP-4 Task D analysis: score each recovered law against a concrete, computable
definition of "human-interpretable" (Referee 2 comment 6.3).

Proposed definition -- a recovered law is human-interpretable iff all five hold:
  C1 size       <= 5 additive terms
  C2 budget     <= 10 nodes on the published cost schedule
  C3 variables  <= 5 distinct design variables
  C4 operators  drawn from {+, x, /, ^2, 1/x} only
  C5 stability  the same law form is recovered from independent resamples

C1-C4 are what the published search enforces by construction, so they are
satisfied trivially and cannot discriminate.  C5 is the one that bites, and it
is the one the manuscript does not currently check.  Two versions are reported:
  C5a term-set stability    mean pairwise Jaccard of the selected term sets
  C5b template stability    the multiset of operator types is the same in
                            every fold (a law can keep its shape while swapping
                            which variables fill it)

Reads taskD_laws.json; writes taskD_interpretability.csv and prints the table.
Usage: /usr/bin/python3 analyze_laws.py
"""
from __future__ import annotations
import itertools
import json
import os
from collections import Counter

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))


def jac(a, b):
    a, b = set(a), set(b)
    return len(a & b) / len(a | b) if (a | b) else 1.0


def var_names(terms):
    """Underlying variables mentioned by a term name."""
    out = set()
    for t in terms:
        s = t.replace("1/", "").replace("^2", "")
        for part in s.replace("/", "*").split("*"):
            if part:
                out.add(part)
    return out


def main():
    laws = json.load(open(os.path.join(HERE, "taskD_laws.json")))
    rows = []
    for did, rec in laws.items():
        folds = rec["folds"]
        tsets = [f["terms"] for f in folds]
        vsets = [var_names(f["terms"]) for f in folds]
        tmpl = [tuple(sorted(Counter(f["kinds"]).items())) for f in folds]
        tj = [jac(a, b) for a, b in itertools.combinations(tsets, 2)]
        vj = [jac(a, b) for a, b in itertools.combinations(vsets, 2)]
        w = rec["whole"]
        kinds = sorted(set(w["kinds"]))
        rows.append(dict(
            id=did, eff_d=rec["eff_d"], r2_oof=round(rec["r2_oof"], 4),
            n_terms=len(w["terms"]), nodes=w["nodes"], n_vars=w["n_vars"],
            operator_types=",".join(kinds) if kinds else "(none)",
            operator_template="+".join("%s x%d" % (k, v)
                                       for k, v in sorted(Counter(w["kinds"]).items())),
            C1_le5_terms=len(w["terms"]) <= 5,
            C2_le10_nodes=w["nodes"] <= 10,
            C3_le5_vars=w["n_vars"] <= 5,
            C4_allowed_ops=set(w["kinds"]) <= {"linear", "product", "ratio",
                                               "square", "recip"},
            C5a_term_jaccard=round(float(np.mean(tj)), 3) if tj else 1.0,
            C5b_template_stable=len(set(tmpl)) == 1,
            n_distinct_fold_templates=len(set(tmpl)),
            var_jaccard=round(float(np.mean(vj)), 3) if vj else 1.0,
            law=w["law"]))
    d = pd.DataFrame(rows).sort_values("eff_d")
    d["C5a_pass"] = d.C5a_term_jaccard >= 0.5
    d["interpretable_strict"] = (d.C1_le5_terms & d.C2_le10_nodes & d.C3_le5_vars &
                                 d.C4_allowed_ops & d.C5a_pass)
    d["interpretable_template"] = (d.C1_le5_terms & d.C2_le10_nodes & d.C3_le5_vars &
                                   d.C4_allowed_ops & d.C5b_template_stable)
    d.to_csv(os.path.join(HERE, "taskD_interpretability.csv"), index=False)
    pd.set_option("display.width", 250)
    print(d[["id", "eff_d", "r2_oof", "n_terms", "nodes", "n_vars",
             "operator_template", "C5a_term_jaccard", "var_jaccard",
             "n_distinct_fold_templates", "C5b_template_stable",
             "interpretable_strict", "interpretable_template"]].to_string(index=False))
    print("\nC1-C4 (enforced by the search) pass: %d/%d"
          % (int((d.C1_le5_terms & d.C2_le10_nodes & d.C3_le5_vars &
                  d.C4_allowed_ops).sum()), len(d)))
    print("C5a term-set stability (mean Jaccard >= 0.5) pass: %d/%d"
          % (int(d.C5a_pass.sum()), len(d)))
    print("C5b operator-template stability pass: %d/%d"
          % (int(d.C5b_template_stable.sum()), len(d)))
    print("interpretable under the strict (term-set) definition: %d/%d"
          % (int(d.interpretable_strict.sum()), len(d)))
    print("interpretable under the template definition: %d/%d"
          % (int(d.interpretable_template.sum()), len(d)))


if __name__ == "__main__":
    main()
