suppressMessages({library(tidyverse); library(R2jags); library(brms)})
source("../R/functions.R")
src <- readLines("validate_latentvar.R")
a <- grep("^make.data <- function", src); b <- grep("^# 4. run", src) - 2
eval(parse(text = src[a:b]))
specs <- read.csv("validation_datasets.csv")
out <- NULL
for (ds in c(1, 16, 32, 40, 42, 50)) {
  s <- specs[specs$dataset == ds, ]
  fake <- make.data(s)
  sink("/dev/null"); set.seed(s$data_seed + 1); ref <- reference.run(fake$data); sink()
  for (k in 1:2) {
    set.seed(s$data_seed + 3 + k)
    st <- suppressMessages(suppressWarnings(latentvar(fake$data, source = "STAN", refresh = 0, control = list(adapt_delta = 0.99))))
    tmp <- compare(st, ref, fake$truth)
    tmp$dataset <- ds; tmp$run <- paste0("stan", c("A","B")[k], "_ad99"); tmp$divergent <- rstan::get_num_divergent(st$fit$fit)
    out <- rbind(out, tmp)
  }
}
saveRDS(out, "sens.rds")
print(out[, c("dataset","run","beta_max_z","latent_mean_absdiff","latent_se_ratio","max_rhat","min_neff","divergent")], digits = 3, row.names = FALSE)
