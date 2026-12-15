# latentvar: Stan option and JAGS–Stan validation (2026-12-15)

## What changed in the package

- `latentvar(data.name, source = "JAGS", ...)`. `source = "STAN"` (any case) fits the same model in Stan through brms; `"JAGS"` is the default and runs your original code unchanged. Anything in `...` goes to `brms::brm` (Stan only).
- The JAGS branch was checked against the old function: with the same seed, `results`, `betas`, `alldraws` and `convergence` are `identical()` on a Model 1 dataset (with missing values) and a Model 2 dataset.
- The Stan run returns the same list (`results`, `betas`, `beta.plot`, `convergence`, `alldraws`, `model.selection`) plus `fit` (the brms fit). Same chains (2), iterations (4000), burn-in (2000) and thinning (2), so `alldraws` has the same 2000 draw columns and `propreg()` works unchanged.
- `man/latentvar.Rd` documents the new arguments; `validation/` is in `.Rbuildignore`. `latent.mod1`, `latent.mod2`, `linreg`, `propreg`, `relplot` are untouched. Nothing committed to git.

## How the model is written for brms

Long data (one row per respondent × item, missing answers dropped, as JAGS effectively does), non-linear formula `y ~ lambda * eta`, `lambda ~ 0 + item`, `eta ~ 0 + (1 | obs)`, `sigma ~ 0 + item`:

| JAGS | brms/Stan |
|---|---|
| `latent[i] ~ dnorm(0,1)` | respondent random intercept, sd fixed at 1 (`constant(1)`) |
| `b[k] ~ dnorm(0,.1)` (precision .1) | `normal(0, 3.162)`; Model 1 adds `lb = 0` (= `T(0,)`); Model 2 fixes the first item's loading with `constant(1)` |
| `tau[k] ~ dgamma(1,.1)` on the precision | a custom prior on sigma equal to gamma(1, .1) on 1/sigma², including the change-of-variables term |
| Model 1 vs 2 chosen by any negative correlation | same rule, same code |

## Validation design

50 fake datasets (`validation_datasets.csv`): one factor with equal strong/moderate, varied, weak or no loadings; reverse-coded items (every third item, or the first item); a nearly-unrelated first item; one near-perfect item; two factors correlated 0.7, 0.3 and 0; five-point, yes/no, skewed and 0–100 items; 10–30% missing; n from 40 to 2,000 and 3 to 15 items. 23 datasets triggered Model 2.

Each dataset was run five times: two default JAGS runs (A, B), two default Stan runs (A, B), and a long JAGS reference (4 chains × 40,000 kept iterations, 8,000 draws). Every run is compared to the reference. The two default JAGS runs show how far apart the same software lands by chance; Stan "returns the same results" if it is no further from the reference than that.

## Results

**The reference itself did not converge on 2 datasets (30 and 31, max Rhat 4.3 and 13).** Both have Model 2 with a first item almost unrelated to the factor (loading 0.05). Fixing that item's loading at 1 leaves a multimodal posterior; default JAGS and Stan disagree with the reference and with each other. That is a property of Model 2, not of JAGS or Stan. They are left out of the summary below.

On the other 48 datasets (medians across datasets, with maxima):

| Distance from the long reference | JAGS A | JAGS B | Stan A | Stan B |
|---|---|---|---|---|
| Largest loading gap, in posterior SDs | 0.056 (max 0.15) | 0.070 (0.33) | 0.059 (0.56) | 0.057 (0.21) |
| Mean absolute gap in latent medians | 0.0113 (0.036) | 0.0123 (0.101) | 0.0125 (0.077) | 0.0126 (0.043) |
| Correlation of latent medians | 0.9998 (min 0.9985) | 0.9998 (0.9882) | 0.9998 (0.9961) | 0.9998 (0.9979) |
| Ratio of latent SEs | 1.000 | 0.999 | 1.000 | 1.000 |
| Runs with max Rhat > 1.1 | 6 | 3 | 0 | 0 |

- The same model (1 or 2) was chosen in every run on all 50 datasets.
- Pre-set rule (an assumption, chosen before looking): Stan agrees if its loading gap is within 0.1 SD of the worse JAGS run, its latent gap is within 1.25 × the worse JAGS run + 0.01, and its SE ratio is within 0.9–1.1. Stan A passes 46 of 48 (fails 16, 50); Stan B passes 46 of 48 (fails 40, 42).
- Median smallest effective sample size: JAGS A 170, Stan A 956. Stan mixes better on the same number of draws.
- Correlation of the latent estimate with the true simulated factor: median 0.816 for every run type.

**Is the slightly larger latent gap in default Stan runs (0.0125 vs 0.0113) a real difference?** No. On four datasets (3, 12, 22, 38) a long Stan run (4 chains × 10,000) is as close to the reference as a second long JAGS run: mean latent gap 0.0063 vs 0.0063, 0.0070 vs 0.0071, 0.0105 vs 0.0100, 0.0078 vs 0.0073; average signed gap at most 0.001; latent SD ratio 0.998–1.000; loading gaps under 0.05 SD. The default-run gap is Monte Carlo noise.

**Divergent transitions.** Stan reported some on datasets 1, 16, 25, 40, 50 (default `adapt_delta` 0.8), mostly the smallest samples (n = 40–80) or three-item scales. Rerunning the four rule failures plus datasets 1 and 32 with `control = list(adapt_delta = 0.99)` gave zero divergences in all 12 runs, and all 12 pass the rule. Dataset 16 stays the hardest for both samplers: a three-item scale with a loading near zero, where Stan's Rhat is still 1.11–1.15 at 0.99 and JAGS's own default runs had Rhat 2.5 and a loading gap of 0.33 SD.

## Bottom line

On every dataset where the right answer is knowable, Stan and JAGS give the same loadings, latent scores and uncertainty, up to the run-to-run noise you get from JAGS alone. Stan converges more reliably. Where they disagree, both disagree with the reference too (Model 2 with a weak first item; three-item scales with a near-zero loading).

## Addendum (same day): the `anchor` option

`latentvar(..., anchor = "first")` is the default and gives exactly the old output: `identical()` to the original function with the same seed on three datasets (Model 1, Model 2, and Model 1 with missing data). `anchor = "strongest"` or `anchor = "item name"` only changes the mixed-sign case. It uses Model 3: every loading free, latent ~ N(0, 1), and each draw flipped (all loadings and latent values × −1) when the anchor's loading is negative. Mathematically that is the model with the anchor's loading truncated at 0. I first coded the truncation directly (`T(0,)` on the anchor), but JAGS chains then got stuck with every loading near 0 (Rhat 6–15 on datasets 22 and 30), because a chain that starts with the factor pointing the wrong way cannot cross zero. Flipping avoids that. "strongest" = largest absolute loading on the first principal component of the pairwise correlations. Loadings come back in the original item order.

**Validation.** `validate_latentvar_anchor.R` reruns the design on the 23 datasets with a negative correlation, with `anchor = "strongest"` in all four default runs and a long Model 3 JAGS reference (4 × 40,000, flipped the same way). Results are in `anchor_validation_results_by_dataset.csv`.

- The reference converged on 22 of 23. The exception is dataset 37, two uncorrelated factors (max Rhat 8.65): the "strongest" item could belong to either factor, so the posterior has two real modes.
- Stan A and Stan B both pass the agreement rule on 22 of 22. Medians across datasets: loading gap 0.059 / 0.065 SDs (Stan A / B) vs 0.064 / 0.065 (JAGS A / B); latent gap 0.0139 vs 0.0140 / 0.0133; latent correlation 0.9998 throughout.
- Runs with max Rhat > 1.1: JAGS A 3, JAGS B 4, Stan A 0, Stan B 1.
- Stan divergences appear only on the weak- and no-structure datasets (17, 19, 20, 21; up to 295 on dataset 19, n = 100, four weak items). With free loadings near zero the posterior has a funnel shape that Model 2's fixed loading avoided. There is barely a latent variable to find in these data anyway (correlation with the truth under 0.35 for every model).

**Model 2 vs Model 3: recovering the true factor** (JAGS A, correlation with the simulated factor):

- Median 0.778 (Model 2) vs 0.821 (Model 3); Model 3 is better on 17 of 23.
- The weak-first-item datasets: 0.047 → 0.827 (dataset 30) and 0.033 → 0.879 (dataset 31).
- Dataset 42 (yes/no items, reverse-coded): 0.614 → 0.751.
- Model 3 is worse by more than 0.01 on three datasets, all with no clear single factor: weak loadings (19: 0.174 → 0.062; 17: 0.093 → 0.033) and two uncorrelated factors (37: 0.851 → 0.816).
