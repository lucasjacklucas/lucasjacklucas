# Cover note: latentvar Stan option (2026-12-15)

**What I did.** Installed JAGS (and rebuilt rjags against it), added `source = "JAGS"/"STAN"` to `latentvar` in `R/functions.R`, updated `man/latentvar.Rd`, and validated Stan against JAGS on 50 fake datasets, each with two default JAGS runs, two default Stan runs and a long JAGS reference. Report: `validation/2026-12-15_latentvar-stan-validation.md`.

**Decisions and why.**
- JAGS branch left as your code, word for word; the shared tail (plot, results, draws) was moved below both branches. Verified `identical()` to the old function with the same seed.
- Stan settings copy JAGS (2 chains, 4000 iterations, 2000 burn-in, thin 2) so `alldraws` has the same shape and `propreg()` keeps working. Stan would be fine with fewer iterations.
- The gamma(1, .1) precision prior is coded exactly as a prior on sigma, rather than swapping in a brms default, so the two models are the same model.
- `adapt_delta` left at the brms default (0.8); `...` lets you raise it. With n under about 80 or three items, Stan reports a few divergences; 0.99 removed them all in testing.
- Added a `fit` element (brms object) to the Stan output only, for diagnostics. JAGS output unchanged.
- Validation files kept in `validation/` (excluded from builds). Nothing committed or pushed; package not installed into your R library.

**Least confident about.** Whether 0.8 or 0.99 should be the Stan default. Also: Model 2 fixes the first item's loading at 1, and when that item is weakly related to the factor (datasets 30–31) neither JAGS nor Stan converges, even with long runs. That is how the model was designed, and I didn't change it (idea logged).

**Spot-checks.**
1. `latentvar(d)` vs `latentvar(d, source = "STAN")` on any dataset you know: compare `$betas` side by side and `cor(a$results$latent, b$results$latent)` (0.9997 on the package test).
2. `validation/validation_results_by_dataset.csv`: dataset 22 (reverse-coded items, Model 2): loading gap 0.036/0.052 (JAGS) vs 0.057/0.069 (Stan) SDs.
3. `validation/long_run_check.csv`: the long Stan and the second long JAGS run land equally close to the reference on all four datasets.

**Addendum (anchor option).** Added `anchor = "first"` (default, unchanged output), `"strongest"`, or an item name, which uses Model 3 (free loadings, draws flipped so the anchor is positive). Decision: flipping instead of `T(0,)`, because the truncated version trapped JAGS chains at zero loadings. Least confident: Stan divergences on weak-structure data under Model 3 (the latent variable is barely there in those data). Spot-check: `latentvar(d, anchor = "strongest")` on dataset 31 (`make.data` in `validate_latentvar.R`). Correlation with the true factor should be about 0.88, against 0.03 under the default.
