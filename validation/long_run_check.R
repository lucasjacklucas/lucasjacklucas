suppressMessages({library(tidyverse); library(R2jags); library(brms)})
source("../R/functions.R")
src <- readLines("validate_latentvar.R")
a <- grep("^make.data <- function", src); b <- grep("^# 4. run", src) - 2
eval(parse(text = src[a:b]))
specs <- read.csv("validation_datasets.csv")
out <- NULL
for (ds in c(3, 22, 38, 12)) {
  s <- specs[specs$dataset == ds, ]
  fake <- make.data(s)
  sink("/dev/null")
  set.seed(s$data_seed + 1); ref1 <- reference.run(fake$data)
  set.seed(s$data_seed + 99); ref2 <- reference.run(fake$data)
  sink()
  set.seed(s$data_seed + 4)
  st <- suppressMessages(suppressWarnings(latentvar(fake$data, source = "STAN", refresh = 0)))
  stl <- suppressMessages(suppressWarnings(update(st$fit, chains = 4, cores = 4, iter = 12000, warmup = 2000, thin = 5, refresh = 0, seed = s$data_seed)))
  dr <- as_draws_matrix(stl)
  n <- length(ref1$lat.med); K <- length(ref1$b.med)
  lat <- apply(dr[, paste0("r_obs__eta[", 1:n, ",Intercept]")], 2, median)
  lsd <- apply(dr[, paste0("r_obs__eta[", 1:n, ",Intercept]")], 2, sd)
  bb <- apply(dr[, paste0("b_lambda_itemi", sprintf("%03d", 1:K))], 2, median)
  free <- ref1$b.sd > 0
  out <- rbind(out, data.frame(dataset = ds,
    latent_absdiff_ref2_vs_ref1 = mean(abs(ref2$lat.med - ref1$lat.med)),
    latent_absdiff_stanlong_vs_ref1 = mean(abs(lat - ref1$lat.med)),
    latent_signed_stanlong_minus_ref1 = mean(lat - ref1$lat.med),
    latent_sd_ratio_stanlong = mean(lsd) / mean(ref1$lat.sd),
    beta_maxz_ref2 = max(abs(ref2$b.med - ref1$b.med)[free] / ref1$b.sd[free]),
    beta_maxz_stanlong = max(abs(bb - ref1$b.med)[free] / ref1$b.sd[free]),
    stanlong_min_ess = min(posterior::summarise_draws(posterior::subset_draws(posterior::as_draws_array(stl), variable = c(paste0("r_obs__eta[", 1:n, ",Intercept]"))), "ess_bulk")$ess_bulk)))
  saveRDS(out, "long.rds")
}
options(width = 200); print(out, digits = 3, row.names = FALSE)
