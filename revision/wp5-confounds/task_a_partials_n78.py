"""Re-run the confound ladder on the FINAL audited panel (n = 78 / curated n = 12).

Why this exists: task_ab_partials.py ran the ladder on the de-duplicated but
pre-audit panel (n = 79, curated n = 13), i.e. with smanski-nif still in it.
The manuscript's headline point estimates are from the final panel with
smanski-nif removed (its slot-index encoding is defective; see wp1 findings),
so quoting a point estimate from one panel beside an interval from the other
would be wrong. This recomputes every interval and p-value on the panel the
paper actually reports, and writes both panels side by side so the effect of
the removal is on the record rather than hidden.

All machinery (partial_spearman_multi, bootstrap_ci, permutation_p, estimate)
is imported from task_ab_partials so the two runs are numerically comparable.
"""
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from task_ab_partials import (OUT, TRAJ, SEED, estimate, load_panel,  # noqa: E402
                              summarise)

DROP = "smanski-nif"

SPECS = [
    ("A0_raw_effd",            "r2_law", "eff_d", []),
    ("A0b_effd_given_nomd",    "r2_law", "eff_d", ["nom_d"]),
    ("A1_effd_given_N",        "r2_law", "eff_d", ["N"]),
    ("A2_effd_given_pencoded", "r2_law", "eff_d", ["p_encoded"]),
    ("A3_effd_given_r2bb",     "r2_law", "eff_d", ["r2_bb"]),
    ("A5_effd_given_all3",     "r2_law", "eff_d", ["N", "p_encoded", "r2_bb"]),
    ("A4_effd_given_all4",     "r2_law", "eff_d", ["N", "p_encoded", "r2_bb", "nom_d"]),
    ("A6_raw_nomd",            "r2_law", "nom_d", []),
    ("A7_nomd_given_effd",     "r2_law", "nom_d", ["eff_d"]),
]


def main():
    panels = load_panel()
    log = open(os.path.join(OUT, "task_a_n78.log"), "w")

    def say(s):
        print(s, flush=True)
        log.write(str(s) + "\n")
        log.flush()

    rows = []
    for t in TRAJ:
        full = panels[t]
        assert DROP in set(full.id), "%s not present in %s" % (DROP, t)
        d = full[full.id != DROP].reset_index(drop=True)
        assert len(d) == 78, len(d)
        say("[panel %s] n=%d after dropping %s (curated %d, ProteinGym %d)"
            % (t, len(d), DROP, (d.source == "curated").sum(),
               (d.source == "ProteinGym").sum()))

        for i, (lab, y, x, c) in enumerate(SPECS):
            r = estimate(d, lab, y, x, c, SEED + 1000 * i + TRAJ.index(t))
            r.update(traj=t, panel="pooled_n78")
            rows.append(r)
            say("[A %s %-24s pooled_n78 ] rho=%+.4f  95%%CI[%+.4f,%+.4f]  "
                "p_par=%.3e  p_perm=%.3e  n=%d k=%d"
                % (t, lab, r["rho"], r["ci_lo"], r["ci_hi"], r["p_parametric"],
                   r["p_permutation"], r["n"], r["k_controls"]))

        for src, sub in d.groupby("source"):
            sub = sub.reset_index(drop=True)
            for i, (lab, y, x, c) in enumerate(SPECS):
                if len(sub) - 2 - len(c) < 3:
                    continue
                r = estimate(sub, lab, y, x, c,
                             SEED + 7000 + 1000 * i + TRAJ.index(t),
                             n_boot=4000, n_perm=50_000)
                r.update(traj=t, panel=src)
                rows.append(r)
                say("[A %s %-24s %-10s ] rho=%+.4f  95%%CI[%+.4f,%+.4f]  "
                    "p_par=%.3e  p_perm=%.3e  n=%d k=%d"
                    % (t, lab, src, r["rho"], r["ci_lo"], r["ci_hi"],
                       r["p_parametric"], r["p_permutation"], r["n"],
                       r["k_controls"]))

    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(OUT, "taskA_partial_correlations_n78.csv"), index=False)

    # across-trajectory summary, in the paper's reporting convention:
    # median point estimate, trajectory range, widest interval, worst p.
    out = {}
    for (panel, lab), g in df.groupby(["panel", "label"]):
        out["%s|%s" % (panel, lab)] = dict(
            n=int(g.n.iloc[0]),
            rho_median=float(np.median(g.rho)),
            rho_min=float(g.rho.min()), rho_max=float(g.rho.max()),
            ci_lo_widest=float(g.ci_lo.min()), ci_hi_widest=float(g.ci_hi.max()),
            p_parametric_worst=float(g.p_parametric.max()),
            p_permutation_worst=float(g.p_permutation.max()),
        )
    json.dump(out, open(os.path.join(OUT, "taskA_summary_n78.json"), "w"), indent=2)

    say("")
    say("=" * 96)
    say("SUMMARY  (median rho, trajectory range, widest 95%% CI, worst p)")
    say("=" * 96)
    say("%-12s %-24s %4s %9s %-18s %-22s %11s"
        % ("panel", "spec", "n", "rho_med", "traj range", "widest 95% CI", "worst p"))
    for k, v in out.items():
        panel, lab = k.split("|")
        say("%-12s %-24s %4d %+9.3f  [%+.3f,%+.3f]   [%+.3f, %+.3f]   %11.2e"
            % (panel, lab, v["n"], v["rho_median"], v["rho_min"], v["rho_max"],
               v["ci_lo_widest"], v["ci_hi_widest"], v["p_parametric_worst"]))
    log.close()


if __name__ == "__main__":
    main()
