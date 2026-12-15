res <- NULL; spec <- NULL
for (f in list.files("results_anchor", full.names=TRUE)) { x <- readRDS(f); res <- rbind(res, x$res); spec <- rbind(spec, x$spec) }
w <- reshape(res[, c("dataset","run","beta_max_z","latent_mean_absdiff","latent_cor","latent_se_ratio","max_rhat","min_neff","cor_with_truth","stan_divergent")], idvar="dataset", timevar="run", direction="wide")
m <- res[!duplicated(res$dataset), c("dataset","ref_max_rhat","ref_min_neff")]
w <- merge(merge(spec[,c("dataset","n","K","loadings","format")], w), m)
# Model 2 (anchor = "first") results from the first validation, same datasets
old <- readRDS("wide.rds")
t2 <- NULL; for (f in list.files("results", full.names=TRUE)) { r <- readRDS(f)$res; t2 <- rbind(t2, r[r$run=="jagsA", c("dataset","cor_with_truth")]) }
names(t2)[2] <- "truth_model2_jagsA"
w <- merge(w, t2)
options(width=250)
print(w[, c("dataset","n","K","loadings","ref_max_rhat","ref_min_neff","beta_max_z.jagsA","beta_max_z.jagsB","beta_max_z.stanA","beta_max_z.stanB","latent_mean_absdiff.jagsA","latent_mean_absdiff.jagsB","latent_mean_absdiff.stanA","latent_mean_absdiff.stanB","latent_se_ratio.stanA","max_rhat.jagsA","max_rhat.stanA","stan_divergent.stanA","stan_divergent.stanB","truth_model2_jagsA","cor_with_truth.jagsA","cor_with_truth.stanA")], digits=3, row.names=FALSE)
conv <- w[w$ref_max_rhat < 1.1,]
cat("\ndatasets:", nrow(w), " ref converged:", nrow(conv), "\n")
jz <- pmax(conv$beta_max_z.jagsA, conv$beta_max_z.jagsB); jl <- pmax(conv$latent_mean_absdiff.jagsA, conv$latent_mean_absdiff.jagsB)
for (r in c("stanA","stanB")) { ok <- conv[[paste0("beta_max_z.",r)]] <= jz+0.1 & conv[[paste0("latent_mean_absdiff.",r)]] <= 1.25*jl+0.01 & abs(conv[[paste0("latent_se_ratio.",r)]]-1) <= 0.1; cat(r, "passes", sum(ok), "of", nrow(conv), "fails:", paste(conv$dataset[!ok], collapse=","), "\n") }
for (v in c("beta_max_z","latent_mean_absdiff","latent_cor","latent_se_ratio")) { cat(sprintf("%-20s", v)); for (r in c("jagsA","jagsB","stanA","stanB")) { x <- conv[[paste0(v,".",r)]]; cat(sprintf(" %s med %.4f max %.4f", r, median(x), max(x))) }; cat("\n") }
cat("max_rhat>1.1: jagsA", sum(w$max_rhat.jagsA>1.1), "jagsB", sum(w$max_rhat.jagsB>1.1), "stanA", sum(w$max_rhat.stanA>1.1), "stanB", sum(w$max_rhat.stanB>1.1), "\n")
cat("median cor with truth: Model2 (jagsA)", median(w$truth_model2_jagsA), " Model3 jagsA", median(w$cor_with_truth.jagsA), " stanA", median(w$cor_with_truth.stanA), "\n")
cat("Model3 better than Model2 on truth:", sum(w$cor_with_truth.jagsA > w$truth_model2_jagsA), "of", nrow(w), "; diff range", range(w$cor_with_truth.jagsA - w$truth_model2_jagsA), "\n")
write.csv(w, "anchor_validation_results_by_dataset.csv", row.names=FALSE)
