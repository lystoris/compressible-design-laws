# Table 1. The compressibility panel (13 curated landscapes)

| Landscape ID | Study | Organism | Phenotype measured | Units | Nominal d | Effective d (median [min, max]) | N_total | N_analysed | Compressibility R2det (median [min, max]) | Black-box ceiling R2det (median [min, max]) | Compresses | Domain |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| BCAR_YARLI_Tu_2026 | Tu 2026 | Yarrowia lipolytica | beta-carotene titre | mg/L | 3 | 1.26 [1.25, 1.26] | 32 | 32 | 0.92 [0.92, 0.92] | 0.97 [0.97, 0.97] | full | metabolic |
| FLUX_INSIL_vanLent_2023 | vanLent 2023 | in silico (no organism) | steady-state product flux | arbitrary flux units | 7 | 2.86 [2.85, 2.88] | 279936 | 2000 | 0.67 [0.63, 0.69] | 0.89 [0.87, 0.90] | partial | simulator |
| LIMO_ECOLI_Jervis_2019 | Jervis 2019 | Escherichia coli | limonene (deposited column name: titre) | NA | 14 | 3.38 [3.22, 3.52] | 60 | 60 | 0.54 [0.54, 0.54] | 0.58 [0.58, 0.58] | partial | metabolic |
| PCA_YEAST_vanLent_2025 | vanLent 2025 | Saccharomyces cerevisiae | p-coumaric acid (deposited column name: titre) | NA | 19 | 5.74 [5.71, 5.79] | 403 | 403 | 0.49 [0.49, 0.49] | 0.51 [0.51, 0.51] | partial | metabolic |
| ISOP_PSEPU_Carruthers_2025 | Carruthers 2025 | Pseudomonas putida | isoprenol titre | mg/L | 121 | 12.10 [12.10, 12.29] | 401 | 401 | 0.43 [0.43, 0.43] | 0.45 [0.45, 0.45] | partial | metabolic |
| LIMO_ECOLI_Radivojevic_2020 | Radivojevic 2020 | Escherichia coli | limonene titre (source measurement type '4-isopropenyl-1-methyl-cyclohexene') | mg/L | 9 | 5.80 [5.55, 6.17] | 30 | 30 | 0.39 [0.39, 0.39] | 0.62 [0.62, 0.62] | none | metabolic |
| PCA_YEAST_MorenoPaz_2024 | MorenoPaz 2024 | Saccharomyces cerevisiae | p-coumaric acid (deposited column 'pCA'; the source also carries pCA_norm / pCA_uniform / pCA_normal variants that were NOT used) | arbitrary units (au) | 5 | 2.08 [2.07, 2.10] | 91 | 91 | 0.38 [0.38, 0.38] | 0.69 [0.69, 0.69] | none | metabolic |
| RFP_ENTQU_Poelwijk_2019 | Poelwijk 2019 | Entacmaea quadricolor | combined fluorescence brightness | arbitrary fluorescence units | 13 | 3.27 [3.05, 4.02] | 8192 | 2000 | 0.32 [0.24, 0.43] | 0.94 [0.93, 0.94] | none | protein |
| CAPSD_AAV2S_Bryant_2021 | Bryant 2021 | Adeno-associated virus 2 (isolate Srivastava/1982) | packaging viability / viral selection score (ProteinGym raw phenotype 'viral_selection') | dimensionless (log enrichment) | 28 | 22.98 [22.91, 23.61] | 42328 | 2000 | 0.22 [0.21, 0.24] | 0.56 [0.53, 0.56] | none | protein |
| GFP_AEQVI_Sarkisyan_2016 | Sarkisyan 2016 | Aequorea victoria | median fluorescence brightness per amino-acid sequence (ProteinGym raw phenotype 'mean_medianBrightness_per_aaseq') | log arbitrary fluorescence units (as deposited) | 233 | 84.13 [80.81, 93.18] | 51714 | 2000 | 0.09 [0.07, 0.10] | 0.32 [0.23, 0.40] | none | protein |
| NIF_ECOLI_Smanski_2014 | Smanski 2014 | Escherichia coli carrying a refactored Klebsiella oxytoca nif cluster | nitrogenase activity (source column 'Nitrogenase Activity (counts)') | counts | 115 | 49.13 [48.68, 52.31] | 80 | 80 | 0.04 [0.04, 0.04] | -0.02 [-0.02, -0.02] | none | metabolic |
| SPG1_STRSG_Wu_2016 | Wu 2016 | Streptococcus sp. group G | DMS fitness (IgG-binding enrichment; ProteinGym raw phenotype 'Fitness') | dimensionless (enrichment-based fitness) | 4 | 3.92 [3.89, 3.93] | 149360 | 2000 | 0.03 [-0.11, 0.08] | 0.19 [0.13, 0.21] | none | protein |
| TRP_YEAST_Zhang_2020 | Zhang 2020 | Saccharomyces cerevisiae | GFP-reporter production rate (deposited column name: GFP_rate) | NA | 5 | 3.38 [3.37, 3.39] | 307 | 307 | -0.27 [-0.27, -0.27] | 0.13 [0.13, 0.13] | none | metabolic |

**Abbreviations and column definitions.** *d*, dimensionality; *d*_nom, nominal dimensionality
(number of design-variable groups, counted after zero-variance columns are removed);
*d*_eff, effective dimensionality (random-forest participation ratio over the same groups,
measured independently of the symbolic-regression law); R²det, coefficient of determination on
held-out designs (1 - SS_res/SS_tot), never a squared correlation; DMS, deep mutational scanning;
au, arbitrary units; NA, not available from the deposited material (see the registry's notes column
for what would be needed to fill each one). *N*_total is the number of measured designs in the
deposited table; *N*_analysed is the number actually used, after the subsample cap (2,000 designs for
the curated panel, 1,500 for ProteinGym). Values in brackets are the [minimum, maximum] over the three
analysis trajectories (the same audited engine re-run under random seeds 1, 2 and 3), i.e. a
resampling range, NOT a confidence interval.

**Compressibility categories.** full, median R²det >= 0.70; partial, 0.40 <= median R²det < 0.70;
none, median R²det < 0.40. The thresholds are applied to the median over the three trajectories.

**Why some R²det values are negative.** R²det is computed on out-of-fold predictions pooled over a
5-fold cross-validation and is referenced to the mean of the full sample (equivalently, of the pooled
held-out set), so it is negative whenever the fitted model predicts the held-out designs worse than
that constant. This is the expected behaviour of an honest out-of-sample score, not an error, and it
is why no value is floored at zero here. Two cells in this panel are negative: the tryptophan law
(-0.269), where a single fold selects a ratio term that extrapolates to an impossible negative titre
and alone contributes 64% of the residual sum of squares while the other four folds are positive; and
the Smanski nif black-box ceiling (-0.017), where 1,641 one-hot indicator columns are fitted to 80
constructs (p/n = 20.5) and not even a tuned RBF-SVR beats the sample mean out of fold, i.e. the
landscape is unpredictable at this sample size and encoding. GB1's law R²det oscillates across seeds
(+0.081 / +0.030 / -0.114) about a true value of essentially zero. No ProteinGym assay in the
de-duplicated panel has a negative compressibility or a negative black-box ceiling.
