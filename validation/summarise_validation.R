res <- NULL; spec <- NULL
for (f in list.files("results", full.names=TRUE)) { x <- readRDS(f); res <- rbind(res, x$res); spec <- rbind(spec, x$spec) }
w <- reshape(res[, c("dataset","run","beta_max_z","beta_width_ratio","latent_cor","latent_mean_absdiff","latent_se_ratio","max_rhat","min_neff","stan_divergent")], idvar="dataset", timevar="run", direction="wide")
w <- merge(spec[,c("dataset","n","K","loadings","format","missing")], w)
m <- unique(res[,c("dataset","model_ref","model_stan","model_jags","ref_max_rhat","ref_min_neff","seconds")]); m <- m[!duplicated(m$dataset),]
w <- merge(w, m)
saveRDS(w, "wide.rds")
print(w[, c("dataset","n","K","loadings","format","model_ref","model_stan","ref_max_rhat","ref_min_neff",
  "beta_max_z.jagsA","beta_max_z.jagsB","beta_max_z.stanA","beta_max_z.stanB",
  "latent_mean_absdiff.jagsA","latent_mean_absdiff.jagsB","latent_mean_absdiff.stanA","latent_mean_absdiff.stanB",
  "latent_se_ratio.jagsA","latent_se_ratio.stanA","max_rhat.jagsA","max_rhat.stanA","stan_divergent.stanA","stan_divergent.stanB","seconds")], digits=2, row.names=FALSE)
w <- readRDS("wide.rds")
conv <- w[w$ref_max_rhat < 1.1, ]
cat("datasets:", nrow(w), " reference converged:", nrow(conv), " not converged:", paste(w$dataset[w$ref_max_rhat >= 1.1], collapse=","), "\n")
cat("model choice same in all runs:", all(w$model_ref == w$model_stan & w$model_ref == w$model_jags), " model2 count:", sum(w$model_ref==2), "\n")
for (v in c("beta_max_z","latent_mean_absdiff","latent_cor","latent_se_ratio","beta_width_ratio")) {
  cat(sprintf("%-22s", v))
  for (r in c("jagsA","jagsB","stanA","stanB")) { x <- conv[[paste0(v,".",r)]]; cat(sprintf("  %s med %.4f max %.4f min %.4f", r, median(x), max(x), min(x))) }
  cat("\n")
}
# pre-set agreement rule
jz <- pmax(conv$beta_max_z.jagsA, conv$beta_max_z.jagsB); jl <- pmax(conv$latent_mean_absdiff.jagsA, conv$latent_mean_absdiff.jagsB)
for (r in c("stanA","stanB")) {
  ok <- conv[[paste0("beta_max_z.",r)]] <= jz + 0.1 & conv[[paste0("latent_mean_absdiff.",r)]] <= 1.25*jl + 0.01 & abs(conv[[paste0("latent_se_ratio.",r)]] - 1) <= 0.1
  cat(r, "passes rule:", sum(ok), "of", nrow(conv), " fails:", paste(conv$dataset[!ok], collapse=","), "\n")
}
# Stan vs JAGS head to head: share of datasets where stanA closer to reference than jagsA
cat("stanA closer than jagsA (beta z):", sum(conv$beta_max_z.stanA < conv$beta_max_z.jagsA), "of", nrow(conv), "\n")
cat("stanA closer than jagsA (latent):", sum(conv$latent_mean_absdiff.stanA < conv$latent_mean_absdiff.jagsA), "of", nrow(conv), "\n")
cat("min latent_cor stanA:", min(conv$latent_cor.stanA), " jagsA:", min(conv$latent_cor.jagsA), "\n")
cat("median min_neff jagsA", median(conv$min_neff.jagsA), " stanA", median(conv$min_neff.stanA), "\n")
cat("max_rhat>1.1: jagsA", sum(conv$max_rhat.jagsA>1.1), " jagsB", sum(conv$max_rhat.jagsB>1.1), " stanA", sum(conv$max_rhat.stanA>1.1), " stanB", sum(conv$max_rhat.stanB>1.1), "\n")
cat("datasets with any Stan divergence:", paste(w$dataset[w$stan_divergent.stanA>0 | w$stan_divergent.stanB>0], collapse=","), "\n")
cat("median seconds per dataset", median(w$seconds), "\n")
# cor with truth
x <- NULL; for (f in list.files("results", full.names=TRUE)) { r <- readRDS(f)$res; x <- rbind(x, r[,c("dataset","run","cor_with_truth")]) }
x <- x[x$dataset %in% conv$dataset,]
print(tapply(x$cor_with_truth, x$run, median))
write.csv(w, "validation_results_by_dataset.csv", row.names = FALSE)
