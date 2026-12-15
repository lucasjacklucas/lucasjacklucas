# Validation of latentvar(source = "STAN") against latentvar(source = "JAGS")
#
# For each fake dataset this script runs:
#   jagsA, jagsB : latentvar(source = "JAGS") twice with different seeds (the default settings)
#   stanA, stanB : latentvar(source = "STAN") twice with different seeds (the default settings)
#   ref          : the same JAGS model run much longer (4 chains, 40,000 kept iterations each, thinned to 8,000 draws)
# and compares every run against the long reference run. Two default JAGS runs tell us how far apart
# two runs of the SAME software are by chance; Stan "returns the same results" if it is no further
# from the reference than JAGS is.
#
# anchor = "strongest" version: only datasets with a negative correlation (Model 2/3).
# usage: Rscript validate_latentvar_anchor.R <functions.R> <validation_datasets.csv> <output folder> <worker number> <number of workers>

args <- commandArgs(trailingOnly = TRUE)
functions.file <- args[1]
specs.file <- args[2]
out.folder <- args[3]
worker <- as.numeric(args[4])
n.workers <- as.numeric(args[5])

suppressMessages({
  library(tidyverse)
  library(R2jags)
  library(brms)
})
source(functions.file)
dir.create(out.folder, showWarnings = FALSE, recursive = TRUE)

# ---------------------------------------------------------------------------
# 1. the fake datasets
# ---------------------------------------------------------------------------

specs <- read.csv(specs.file, stringsAsFactors = FALSE)

make.data <- function(s){
  set.seed(s$data_seed)
  n <- s$n
  K <- s$K
  z1 <- rnorm(n)
  z2 <- s$factor_cor * z1 + sqrt(1 - s$factor_cor^2) * rnorm(n)

  # loadings
  if (s$loadings == "equal_strong") lo <- rep(0.8, K)
  if (s$loadings == "equal_moderate") lo <- rep(0.5, K)
  if (s$loadings == "weak") lo <- rep(0.15, K)
  if (s$loadings == "varied") lo <- seq(0.9, 0.2, length.out = K)
  if (s$loadings == "none") lo <- rep(0, K)
  if (s$loadings == "mixed_sign") lo <- seq(0.9, 0.3, length.out = K) * rep(c(1, 1, -1), length.out = K)
  if (s$loadings == "first_negative") lo <- seq(0.9, 0.3, length.out = K) * c(-1, rep(c(1, -1), length.out = K - 1))
  if (s$loadings == "weak_first_item") lo <- c(0.05, seq(0.9, 0.4, length.out = K - 1) * rep(c(1, -1), length.out = K - 1))
  if (s$loadings == "one_dominant") lo <- c(3, rep(0.5, K - 1))

  # which factor each item loads on (two-factor structures put the second half on factor 2)
  y <- matrix(NA, n, K)
  for (k in 1:K) {
    if (s$structure == "two_factor" & k > K / 2) {
      y[, k] <- lo[k] * z2 + rnorm(n)
    } else {
      y[, k] <- lo[k] * z1 + rnorm(n)
    }
  }

  # response format
  if (s$format == "likert5") {
    for (k in 1:K) {
      y[, k] <- as.numeric(cut(y[, k], breaks = c(-Inf, -1.2, -0.4, 0.4, 1.2, Inf)))
    }
  }
  if (s$format == "binary") {
    for (k in 1:K) {
      y[, k] <- as.numeric(y[, k] > 0.3)
    }
  }
  if (s$format == "skewed") {
    for (k in 1:K) {
      y[, k] <- exp(y[, k] / 1.5)
    }
  }
  if (s$format == "integer100") {
    for (k in 1:K) {
      y[, k] <- round(pnorm(y[, k] / 1.5) * 100)
    }
  }

  # missing answers (completely at random)
  if (s$missing > 0) {
    for (k in 1:K) {
      y[runif(n) < s$missing, k] <- NA
    }
  }

  d <- data.frame(id = paste0("r", 1:n))
  for (k in 1:K) {
    d[[paste0("item", k)]] <- y[, k]
  }
  list(data = d, truth = z1)
}

# ---------------------------------------------------------------------------
# 2. the long JAGS reference run: same data set-up and same model as latentvar(source = "JAGS")
# ---------------------------------------------------------------------------

reference.run <- function(data){
  cols <- ncol(data)
  data$test <- apply(data[,2:cols],MARGIN=1,function(x) sum(is.na(x)))
  data <- data %>% filter(test!=cols-1) %>% dplyr::select(-test)
  items <- data %>% dplyr::select(-1)
  pc1 <- eigen(cor(items, use = "pair"))$vectors[, 1]
  anchor.item <- which.max(abs(pc1))
  item.order <- c(anchor.item, setdiff(1:ncol(items), anchor.item))
  items <- items[, item.order]
  matrix <- items %>%
    mutate(across(everything(),function(x)c(scale(x)))) %>%
    as.matrix()
  list.data <- list(y = matrix, nrow = nrow(matrix), K = ncol(matrix))
  K <- ncol(matrix)
  mod3 <- function(){
    for (i in 1:nrow){
      latent[i] ~ dnorm(0,1)
      for(k in 1:K){
        y[i,k] ~ dnorm(mu[i,k], tau[k])
        mu[i,k] <- b[k]*latent[i]
      }
    }
    for(i in 1:K){
      b[i] ~ dnorm(0,.1)
      tau[i]~dgamma(1, .1)
    }
  }
  fit <- jags(data = list.data, inits = NULL, c("latent", "b"), model.file = mod3,
              n.chains = 4, n.iter = 42000, n.burnin = 2000, n.thin = 20)
  bn <- paste0("b[", 1:K, "]"); ln <- paste0("latent[", 1:nrow(matrix), "]")
  sims <- fit$BUGSoutput$sims.array[, , c(bn, ln)]
  pooled <- NULL; chains <- list()
  for (ch in 1:dim(sims)[2]) {
    sims[, ch, ] <- sims[, ch, ] * sign(sims[, ch, "b[1]"])
    pooled <- rbind(pooled, sims[, ch, ])
    chains[[ch]] <- coda::mcmc(sims[, ch, ])
  }
  rh <- coda::gelman.diag(coda::mcmc.list(chains), autoburnin = FALSE, multivariate = FALSE)$psrf[, 1]
  ne <- coda::effectiveSize(coda::mcmc.list(chains))
  b <- pooled[, bn][, order(item.order)]          # back to the original item order
  lat <- pooled[, ln]
  list(model = 3,
       b.med = apply(b, 2, median), b.sd = apply(b, 2, sd),
       b.lwr = apply(b, 2, quantile, probs = 0.025), b.upr = apply(b, 2, quantile, probs = 0.975),
       lat.med = apply(lat, 2, median), lat.sd = apply(lat, 2, sd),
       lat.lwr = apply(lat, 2, quantile, probs = 0.025), lat.upr = apply(lat, 2, quantile, probs = 0.975),
       max.rhat = max(rh), min.neff = min(ne))
}

# ---------------------------------------------------------------------------
# 3. compare one latentvar run with the reference
# ---------------------------------------------------------------------------

compare <- function(run, ref, truth){
  free <- ref$b.sd > 0                     # b[1] is fixed at 1 in model 2
  b.z <- abs(run$betas$med[free] - ref$b.med[free]) / ref$b.sd[free]
  b.width <- (run$betas$upr[free] - run$betas$lwr[free]) / (ref$b.upr[free] - ref$b.lwr[free])
  lat.diff <- run$results$latent - ref$lat.med
  lat.cover <- mean(ref$lat.med >= run$results$latent_lwr & ref$lat.med <= run$results$latent_upr)
  data.frame(beta_max_z = max(b.z),
             beta_mean_z = mean(b.z),
             beta_width_ratio = mean(b.width),
             latent_cor = cor(run$results$latent, ref$lat.med),
             latent_mean_absdiff = mean(abs(lat.diff)),
             latent_max_absdiff = max(abs(lat.diff)),
             latent_mean_z = mean(abs(lat.diff) / ref$lat.sd),
             latent_se_ratio = mean(run$results$latent_se) / mean(ref$lat.sd),
             latent_ref_in_interval = lat.cover,
             cor_with_truth = abs(cor(run$results$latent, truth)),
             max_rhat = max(run$convergence$Rhat, na.rm = TRUE),
             min_neff = min(run$convergence$n.eff[run$convergence$row != "deviance"], na.rm = TRUE))
}

# ---------------------------------------------------------------------------
# 4. run (each worker takes every n.workers-th dataset; one file per dataset, so a crash loses one)
# ---------------------------------------------------------------------------

for (i in 1:nrow(specs)) {
  if ((i - 1) %% n.workers != (worker - 1)) next
  s <- specs[i, ]
  check <- make.data(s)$data[, -1]
  if (length(table(sign(cor(check, use = "pair")) > 0)) == 1) next    # all positive: anchor not used
  out.file <- file.path(out.folder, paste0("result_", sprintf("%03d", s$dataset), ".rds"))
  if (file.exists(out.file)) next

  fake <- make.data(s)
  d <- fake$data
  t0 <- Sys.time()

  sink("/dev/null")
  set.seed(s$data_seed + 1)
  ref <- reference.run(d)
  set.seed(s$data_seed + 2)
  jagsA <- latentvar(d, source = "JAGS", anchor = "strongest")
  set.seed(s$data_seed + 3)
  jagsB <- latentvar(d, source = "JAGS", anchor = "strongest")
  sink()
  set.seed(s$data_seed + 4)
  stanA <- suppressMessages(suppressWarnings(latentvar(d, source = "STAN", anchor = "strongest", refresh = 0)))
  set.seed(s$data_seed + 5)
  stanB <- suppressMessages(suppressWarnings(latentvar(d, source = "STAN", anchor = "strongest", refresh = 0)))

  res <- NULL
  runs <- list(jagsA = jagsA, jagsB = jagsB, stanA = stanA, stanB = stanB)
  for (r in names(runs)) {
    tmp <- compare(runs[[r]], ref, fake$truth)
    tmp$run <- r
    res <- rbind(res, tmp)
  }
  res$dataset <- s$dataset
  res$model_ref <- ref$model
  res$model_stan <- 3
  res$model_jags <- 3
  res$ref_max_rhat <- ref$max.rhat
  res$ref_min_neff <- ref$min.neff
  res$stan_divergent <- c(NA, NA, rstan::get_num_divergent(stanA$fit$fit), rstan::get_num_divergent(stanB$fit$fit))
  res$stan_low_bfmi <- c(NA, NA, length(rstan::get_low_bfmi_chains(stanA$fit$fit)), length(rstan::get_low_bfmi_chains(stanB$fit$fit)))
  res$seconds <- as.numeric(Sys.time() - t0, units = "secs")

  # loadings side by side, for the report
  betas <- data.frame(dataset = s$dataset, item = jagsA$betas$var,
                      ref_med = ref$b.med, ref_lwr = ref$b.lwr, ref_upr = ref$b.upr,
                      jagsA_med = jagsA$betas$med, jagsA_lwr = jagsA$betas$lwr, jagsA_upr = jagsA$betas$upr,
                      stanA_med = stanA$betas$med, stanA_lwr = stanA$betas$lwr, stanA_upr = stanA$betas$upr)

  saveRDS(list(spec = s, res = res, betas = betas,
               latent = data.frame(ref = ref$lat.med, jagsA = jagsA$results$latent, jagsB = jagsB$results$latent,
                                   stanA = stanA$results$latent, stanB = stanB$results$latent)),
          out.file)
  cat(format(Sys.time()), "dataset", s$dataset, "done in", round(res$seconds[1]), "secs\n")
}
