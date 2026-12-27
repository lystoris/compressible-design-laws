# Task B: symbolic regression vs simple interpretable baselines

Identical held-out splits (published KFold(5, shuffle, random_state=0)), identical top-40 prescreen, identical R2det on pooled out-of-fold predictions. n = 78 landscapes.

## Fit

| model | mean R2 | median R2 | R2>=0.7 | beats SR | mean delta vs SR | median delta vs SR | Wilcoxon p vs SR |
|---|---|---|---|---|---|---|---|
| sr_published | +0.326 | +0.328 | 1 | 0/78 | +0.000 | +0.000 | - |
| linear | +0.493 | +0.514 | 6 | 74/78 | +0.167 | +0.163 | 9.03e-12 |
| tree3 | +0.311 | +0.299 | 3 | 19/78 | -0.015 | -0.021 | 5.37e-06 |
| tree5 | +0.359 | +0.356 | 5 | 61/78 | +0.032 | +0.019 | 1.16e-05 |
| lasso_inter | -0.333 | +0.189 | 3 | 11/29 | -0.668 | -0.099 | 3.08e-02 |
| blackbox | +0.606 | +0.657 | 1 | 4/4 | +0.251 | +0.273 | - |

## Selection (does the model pick good designs?)

| model | median top-1 regret | better than SR | median top-100 overlap | better than SR |
|---|---|---|---|---|
| sr_published | 0.9054 | 0/78 | 16 | 0/78 |
| linear | 0.5840 | 45/78 | 42 | 66/78 |
| tree3 | 0.9900 | 24/78 | 11 | 25/78 |
| tree5 | 0.8334 | 31/78 | 15 | 35/78 |
| lasso_inter | 1.0145 | 7/29 | 39 | 19/29 |
| blackbox | 0.1789 | 1/4 | 38 | 0/4 |

## Is the effective-dimensionality gradient specific to symbolic regression?

| model | stream | n | rho(R2, eff d) | p | partial \| nom d | p |
|---|---|---|---|---|---|---|
| sr_published | pooled | 78 | -0.731 | 3.0e-14 | -0.764 | 6.7e-16 |
| sr_published | ProteinGym | 66 | -0.854 | 8.5e-20 | -0.867 | 1.1e-20 |
| sr_published | curated | 12 | -0.441 | 1.5e-01 | -0.670 | 2.4e-02 |
| linear | pooled | 78 | -0.504 | 2.6e-06 | -0.495 | 4.8e-06 |
| linear | ProteinGym | 66 | -0.645 | 5.0e-09 | -0.622 | 3.2e-08 |
| linear | curated | 12 | -0.294 | 3.5e-01 | -0.459 | 1.6e-01 |
| tree3 | pooled | 78 | -0.831 | 4.5e-21 | -0.853 | 7.0e-23 |
| tree3 | ProteinGym | 66 | -0.898 | 1.8e-24 | -0.918 | 5.2e-27 |
| tree3 | curated | 12 | -0.650 | 2.2e-02 | -0.652 | 3.0e-02 |
| tree5 | pooled | 78 | -0.772 | 1.3e-16 | -0.792 | 1.0e-17 |
| tree5 | ProteinGym | 66 | -0.858 | 3.2e-20 | -0.871 | 3.9e-21 |
| tree5 | curated | 12 | -0.524 | 8.0e-02 | -0.446 | 1.7e-01 |
| lasso_inter | pooled | 29 | -0.744 | 3.8e-06 | -0.602 | 7.1e-04 |
| lasso_inter | ProteinGym | 17 | -0.525 | 3.1e-02 | -0.503 | 4.7e-02 |
| lasso_inter | curated | 12 | -0.643 | 2.4e-02 | -0.586 | 5.8e-02 |
| blackbox | pooled | 4 | -0.800 | 2.0e-01 | -0.816 | 3.9e-01 |
| blackbox | curated | 4 | -0.800 | 2.0e-01 | -0.816 | 3.9e-01 |
