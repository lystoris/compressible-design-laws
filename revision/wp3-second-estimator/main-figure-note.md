# Note: what the new main-text figure should show

The authors have agreed to one new main figure covering **pilot validation (WP-2) +
estimator agreement (WP-3 Task A) + recovery (WP-3 Task D)**. This note says what each
panel should contain and which file supplies it. It is a specification, not a drawing.

Referee 2 asked for Figure S2 (recovery) to be *moved into the main text*. Recovery alone
is not the strongest use of a main-text panel: the three things a methods referee needs to
see together are (i) that the diagnostic works prospectively, (ii) that it does not depend
on the one estimator, and (iii) that it recovers a known answer, adversarial family
included. A four-panel figure does all three.

## Panel A — prospective validation (WP-2)
Pilot `d_eff` (x) against held-out compressibility (y), one point per landscape per pilot
size, with the rank correlation annotated per pilot size.
*Source:* `../wp2-pilot-validation/pilot_summary.csv`.
*Why main text:* this is the panel that answers Referee 1's "the relevant test would be to
estimate effective dimensionality from a small pilot subset"; it is the only panel that
shows the quantity being used as a *diagnostic* rather than as a retrospective descriptor.

## Panel B — estimator agreement, across landscapes
Scatter of `d_eff` from the published random-forest participation ratio (x, log scale)
against each alternative estimator (y, log scale): grouped permutation importance and
total-order Sobol on an independent surrogate. Identity line dashed. Annotate the
across-landscape Spearman ρ with its bootstrap CI for each pair.
*Source:* `per_landscape_estimators.csv`, `estimator_agreement.csv`.
*Must be visible in the panel:* the points lie **below** the identity line and the two
alternative estimators are on a **different absolute scale** from the RF one. The figure
should not hide this. Use log axes precisely so the rank agreement and the scale offset
are both legible; do not rescale the alternatives onto the RF scale.

## Panel C — does the central result depend on the estimator?
Forest plot (dot + 95 % bootstrap CI) of ρ(compressibility, d_eff) and of the partial
correlation given nominal d, one row per estimator × sub-panel (pooled / ProteinGym /
curated).
*Source:* `central_result_by_estimator.csv`.
*Why:* this is the panel that answers Referee 2's substantive worry directly — one glance
shows whether the published association is an artefact of impurity importance.

## Panel D — recovery against a known truth, adversarial family included
Estimated `d_eff` (y) against true `d_eff` (x), faceted by family
(additive / Michaelis–Menten / random GP / **adversarial random GP**), with one box per
true value and one colour per estimator; identity line dashed, nominal d as a dotted
ceiling.
*Source:* `recovery_raw.csv`, `recovery_summary.csv`.
*This replaces Figure S2* and extends it in the two ways Referee 2 asked for: the
adversarial GP family is shown, and all three estimators are shown rather than one.

## What should stay in the SI
* The failure-mode demonstrations (Task C) — six small panels, too detailed for the main
  text but they are the substance of the new SI methods section
  (`failure_modes_summary.csv`).
* The per-landscape bootstrap intervals (Task B) — a caterpillar plot of `d_eff` with
  95 % CI per landscape, ordered by `d_eff` (`bootstrap_ci_*.csv`); the main text needs
  only the summary sentence about typical relative CI width.
* The within-dataset rank-stability distribution
  (`estimator_agreement.json -> within_dataset_rank_stability`).

## One caption sentence the figure must carry
That `d_eff` is an *estimator-relative* quantity: the three estimators agree on the
**ordering** of landscapes but not on the **number**, so `d_eff` should be read as a
position on a compressibility-relevant axis, not as a count of important design variables.
