latentvar <- function(data.name, source = "JAGS", anchor = "first", ...){
  # source = "JAGS" fits the model in JAGS (R2jags), as before.
  # source = "STAN" fits the same model in Stan via brms. Anything in ... is passed to brms
  # (for example control = list(adapt_delta = 0.95)).
  # anchor only matters when some correlations are negative:
  #   "first" (default) = Model 2 as before: the first item's loading is fixed at 1.
  #   "strongest" or an item name = Model 3: that item's loading is only constrained to be
  #   positive, so the latent variable runs in the same direction as that item. "strongest" is
  #   the item with the largest loading on the first principal component. Model 3 is fitted with
  #   all loadings free and each draw is then flipped (all loadings and latent values times -1)
  #   if the anchor's loading is negative. That gives exactly the draws of the model with the
  #   anchor's loading truncated at 0, without chains getting stuck at a loading of 0.
  source <- toupper(source)
  if (!(source %in% c("JAGS", "STAN"))) {
    stop('source must be "JAGS" or "STAN"')
  }

  # load packages
  if (source == "JAGS") {
    library(R2jags)
  }
  if (source == "STAN") {
    library(brms)
  }
  library(tidyverse)
  data <- data.name
  # correlation test function
  ctest.function <- function(x){
    test <- length(table(sign(cor(x, use="pair"))>0))>1
    if (test==TRUE) {
      print("Some negative correlations among items. Using Model 2.")
    } else {
      print("All correlations positive. Using Model 1")
    }}

  # remove if all missing
  cols <- ncol(data)
  data$test <- apply(data[,2:cols],MARGIN=1,function(x) sum(is.na(x)))
  data <- data %>% filter(test!=cols-1) %>% dplyr::select(-test)
  items <- data %>% dplyr::select(-1)

  # anchor item (Model 3): move it to the first column; loadings are put back in order at the end
  orig.names <- colnames(items)
  if (anchor != "first" & anchor != "strongest" & !(anchor %in% orig.names)) {
    stop('anchor must be "first", "strongest", or the name of one item')
  }
  use.mod3 <- length(table(sign(cor(items, use="pair"))>0))>1 & anchor != "first"
  if (use.mod3 == TRUE) {
    if (anchor == "strongest") {
      pc1 <- eigen(cor(items, use = "pair"))$vectors[, 1]
      anchor.item <- which.max(abs(pc1))
    } else {
      anchor.item <- which(orig.names == anchor)
    }
    item.order <- c(anchor.item, setdiff(1:ncol(items), anchor.item))
    items <- items[, item.order]
  }

  # set up data for latent model
  matrix <- items %>%
    mutate(across(everything(),function(x)c(scale(x)))) %>%
    as.matrix()
  list.data <- list(
    y = matrix,
    nrow = nrow(matrix),
    K = ncol(matrix)
  )
  K <- ncol(matrix)
  ctest.function(items)
  if (use.mod3 == TRUE) {
    print(paste0("Anchor: ", colnames(items)[1], " (loading constrained to be positive). Using Model 3 instead of Model 2."))
  }

  #model1
  mod1 <- function(){
    for (i in 1:nrow){
      latent[i] ~ dnorm(0,1)
      for(k in 1:K){
        y[i,k] ~ dnorm(mu[i,k], tau[k])
        mu[i,k] <- b[k]*latent[i]
      }
    }
    for(i in 1:K){
      b[i] ~ dnorm(0,.1);T(0, )
      tau[i]~dgamma(1, .1)
    }
  }

  #model2
  mod2 <- function(){
    for (i in 1:nrow){
      latent[i] ~ dnorm(0,1)
      for(k in 1:K){
        y[i,k] ~ dnorm(mu[i,k], tau[k])
        mu[i,k] <- b[k]*latent[i]
      }
    }
    b[1] <- 1
    tau[1] ~ dgamma(1,.1)
    for(i in 2:K){
      b[i] ~ dnorm(0,.1)
      tau[i]~dgamma(1, .1)
    }
  }
  #model3 (all loadings free; the draws are flipped afterwards so the anchor's loading, b[1], is positive)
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
  model.choice <- ifelse(length(table(sign(cor(items, use="pair"))>0))>1,mod2,mod1)
  use.mod2 <- length(table(sign(cor(items, use="pair"))>0))>1
  if (use.mod3 == TRUE) {
    model.choice <- mod3
  }
  varnames <- colnames(items)

  if (source == "JAGS") {
    #run jags
    latent.params <- c("latent", "b")
    fit.latent <- jags(data=list.data, inits=NULL, latent.params, model.file=model.choice, n.chains=2, n.iter=4000, n.burnin=2000)
    x <- print(fit.latent)
    x.out<-data.frame(x$summary)

    # betas
    x.out$row <- rownames(x.out)
    betas <- x.out %>% filter(grepl('b', row)) %>%
      rename(lwr = 3, med = 5, upr = 7) %>%
      mutate(var = varnames) %>%
      dplyr::select(var, lwr, med, upr)

    # convergence
    convergence <- x.out %>% dplyr::select(row, Rhat, n.eff)

    # latent values
    beginning <- K+2
    end <- nrow(x.out)
    latent <- x.out[beginning:end,]
    latent.med <- latent$X50.
    latent.se <- latent$sd
    latent.lwr <- latent$X2.5.
    latent.upr <- latent$X97.5.

    # all draws
    draws <- data.frame(t(fit.latent[["BUGSoutput"]][["sims.list"]][["latent"]]))

    # Model 3: flip each draw so the anchor's loading is positive, then summarise the flipped draws
    if (use.mod3 == TRUE) {
      bn <- paste0("b[", 1:K, "]")
      ln <- paste0("latent[", 1:nrow(matrix), "]")
      sims <- fit.latent$BUGSoutput$sims.array[, , c(bn, ln)]
      pooled <- NULL
      chains <- list()
      for (ch in 1:dim(sims)[2]) {
        flip <- sign(sims[, ch, "b[1]"])
        sims[, ch, ] <- sims[, ch, ] * flip
        pooled <- rbind(pooled, sims[, ch, ])
        chains[[ch]] <- coda::mcmc(sims[, ch, ])
      }
      chains <- coda::mcmc.list(chains)
      betas <- data.frame(var = varnames,
                          lwr = apply(pooled[, bn], 2, quantile, probs = 0.025),
                          med = apply(pooled[, bn], 2, quantile, probs = 0.5),
                          upr = apply(pooled[, bn], 2, quantile, probs = 0.975))
      rownames(betas) <- bn
      convergence <- data.frame(row = c(bn, ln),
                                Rhat = coda::gelman.diag(chains, autoburnin = FALSE, multivariate = FALSE)$psrf[, 1],
                                n.eff = coda::effectiveSize(chains))
      rownames(convergence) <- convergence$row
      latent.med <- apply(pooled[, ln], 2, quantile, probs = 0.5)
      latent.se <- apply(pooled[, ln], 2, sd)
      latent.lwr <- apply(pooled[, ln], 2, quantile, probs = 0.025)
      latent.upr <- apply(pooled[, ln], 2, quantile, probs = 0.975)
      draws <- data.frame(t(pooled[, ln]))
      rownames(draws) <- NULL
    }
  }

  if (source == "STAN") {
    # the same two models, written for brms. the data go in long format: one row per
    # respondent and item, with missing answers dropped (JAGS skips them in the same way).
    #   latent[i] ~ normal(0, 1)        a random intercept for each respondent, sd fixed at 1
    #   y[i,k] ~ normal(b[k] * latent[i], sigma[k])
    #   b[k] ~ normal(0, sqrt(10))      JAGS dnorm(0, .1) is precision .1; truncated at 0 in model 1;
    #                                   b[1] fixed at 1 in model 2; all free in model 3 (then flipped)
    #   tau[k] = 1/sigma[k]^2 ~ gamma(1, .1), the JAGS prior, written as a density on sigma
    nrow <- nrow(matrix)
    long <- NULL
    for (k in 1:K) {
      tmp <- data.frame(obs = 1:nrow, item = sprintf("i%03d", k), y = matrix[, k])
      long <- rbind(long, tmp)
    }
    long <- long %>% filter(!is.na(y))
    long$obs <- factor(long$obs, levels = 1:nrow)
    long$item <- factor(long$item, levels = sprintf("i%03d", 1:K))

    # prior on sigma that matches gamma(1, .1) on the precision (with the change-of-variables term)
    precgamma <- stanvar(scode = "
  real precgamma_lpdf(vector sigma, real shape, real rate) {
    return gamma_lpdf(pow(sigma, -2) | shape, rate) + num_elements(sigma) * log(2) - 3 * sum(log(sigma));
  }
  real precgamma_lpdf(real sigma, real shape, real rate) {
    return gamma_lpdf(pow(sigma, -2) | shape, rate) + log(2) - 3 * log(sigma);
  }
  real precgamma_lccdf(real sigma, real shape, real rate) {
    return 0;
  }", block = "functions")

    stan.formula <- bf(y ~ lambda * eta, lambda ~ 0 + item, eta ~ 0 + (1 | obs), sigma ~ 0 + item, nl = TRUE)
    if (use.mod2 == FALSE) {
      stan.priors <- c(prior(normal(0, 3.16227766), nlpar = "lambda", lb = 0),
                       prior(constant(1), class = "sd", nlpar = "eta"),
                       prior(precgamma(1, 0.1), dpar = "sigma", lb = 0))
    } else {
      stan.priors <- c(prior(normal(0, 3.16227766), nlpar = "lambda"),
                       prior(constant(1), nlpar = "lambda", coef = "itemi001"),
                       prior(constant(1), class = "sd", nlpar = "eta"),
                       prior(precgamma(1, 0.1), dpar = "sigma", lb = 0))
    }
    if (use.mod3 == TRUE) {
      # model 3: all loadings free; draws are flipped below so the anchor's loading is positive
      stan.priors <- c(prior(normal(0, 3.16227766), nlpar = "lambda"),
                       prior(constant(1), class = "sd", nlpar = "eta"),
                       prior(precgamma(1, 0.1), dpar = "sigma", lb = 0))
    }

    # same chains, iterations, burn-in and thinning as the JAGS run (2000 saved draws)
    fit.latent <- brm(stan.formula, data = long, family = brmsfamily("gaussian", link_sigma = "identity"),
                      prior = stan.priors, stanvars = precgamma,
                      chains = 2, cores = 2, iter = 4000, warmup = 2000, thin = 2,
                      seed = sample.int(.Machine$integer.max, 1), ...)

    # pull the draws for the loadings and the latent values
    bnames <- paste0("b_lambda_item", sprintf("i%03d", 1:K))
    lnames <- paste0("r_obs__eta[", 1:nrow, ",Intercept]")
    arr <- unclass(as_draws_array(fit.latent, variable = c(bnames, lnames)))
    if (use.mod3 == TRUE) {
      # Model 3: flip each draw so the anchor's loading is positive
      for (ch in 1:dim(arr)[2]) {
        flip <- sign(arr[, ch, bnames[1]])
        arr[, ch, ] <- arr[, ch, ] * flip
      }
    }
    arr <- posterior::as_draws_array(arr)
    all.draws <- as_draws_matrix(arr)
    b.draws <- all.draws[, bnames]
    latent.draws <- all.draws[, lnames]

    # betas
    betas <- data.frame(var = varnames,
                        lwr = apply(b.draws, 2, quantile, probs = 0.025),
                        med = apply(b.draws, 2, quantile, probs = 0.5),
                        upr = apply(b.draws, 2, quantile, probs = 0.975))
    rownames(betas) <- paste0("b[", 1:K, "]")

    # convergence (n.eff is the bulk effective sample size)
    conv <- posterior::summarise_draws(arr, "rhat", "ess_bulk")
    conv <- conv[match(c(bnames, lnames), conv$variable), ]
    convergence <- data.frame(row = c(paste0("b[", 1:K, "]"), paste0("latent[", 1:nrow, "]")),
                              Rhat = conv$rhat, n.eff = conv$ess_bulk)
    rownames(convergence) <- convergence$row

    # latent values
    latent.med <- apply(latent.draws, 2, quantile, probs = 0.5)
    latent.se <- apply(latent.draws, 2, sd)
    latent.lwr <- apply(latent.draws, 2, quantile, probs = 0.025)
    latent.upr <- apply(latent.draws, 2, quantile, probs = 0.975)

    # all draws
    draws <- data.frame(t(unclass(latent.draws)))
    rownames(draws) <- NULL
  }

  # Model 3: put the loadings back in the original item order
  if (use.mod3 == TRUE) {
    betas <- betas[match(orig.names, betas$var), ]
    rownames(betas) <- paste0("b[", 1:K, "]")
    brows <- which(grepl("^b\\[", convergence$row))
    convergence[brows, ] <- convergence[brows[order(item.order)], ]
    convergence$row[brows] <- paste0("b[", 1:K, "]")
    rownames(convergence) <- convergence$row
  }

  beta.plot <- ggplot(betas, aes(x=reorder(var, med), y=med, ymin=lwr, ymax=upr)) +
    geom_pointrange() + coord_flip() + ylab("Discrimination Parameter") + xlab("")

  # extract latent values
  data$latent <- unname(latent.med)
  data$latent_se <- unname(latent.se)
  data$latent_lwr <- unname(latent.lwr)
  data$latent_upr <- unname(latent.upr)
  data <- data %>% dplyr::select(1, contains("latent"))

  # extract all draws
  item_id <- data[,1]
  alldraws <- cbind(item_id,draws)

  # create results object
  out <- list(results = data,
              betas = betas,
              beta.plot = beta.plot,
              convergence = convergence,
              alldraws = alldraws,
              model.selection = model.choice)
  if (source == "STAN") {
    out$fit <- fit.latent
  }
  out
}

latent.mod1 <- function(data.name){
  # load packages
  library(R2jags)
  library(tidyverse)
  data <- data.name
  # remove if all missing
  cols <- ncol(data)
  data$test <- apply(data[,2:cols],MARGIN=1,function(x) sum(is.na(x)))
  data <- data %>% filter(test!=cols-1) %>% dplyr::select(-test)
  items <- data %>% dplyr::select(-1)

  # set up data for latent model
  matrix <- items %>%
    mutate(across(everything(),function(x)c(scale(x)))) %>%
    as.matrix()
  list.data <- list(
    y = matrix,
    nrow = nrow(matrix),
    K = ncol(matrix)
  )
  K <- ncol(matrix)

  #model1
  mod1 <- function(){
    for (i in 1:nrow){
      latent[i] ~ dnorm(0,1)
      for(k in 1:K){
        y[i,k] ~ dnorm(mu[i,k], tau[k])
        mu[i,k] <- b[k]*latent[i]
      }
    }
    for(i in 1:K){
      b[i] ~ dnorm(0,.1);T(0, )
      tau[i]~dgamma(1, .1)
    }
  }

  #run jags
  latent.params <- c("latent", "b")
  fit.latent <- jags(data=list.data, inits=NULL, latent.params, model.file=mod1, n.chains=2, n.iter=4000, n.burnin=2000)
  x <- print(fit.latent)
  x.out<-data.frame(x$summary)

  # betas
  x.out$row <- rownames(x.out)
  varnames <- colnames(items)
  betas <- x.out %>% filter(grepl('b', row)) %>%
    rename(lwr = 3, med = 5, upr = 7) %>%
    mutate(var = varnames) %>%
    dplyr::select(var, lwr, med, upr)
  beta.plot <- ggplot(betas, aes(x=reorder(var, med), y=med, ymin=lwr, ymax=upr)) +
    geom_pointrange() + coord_flip() + ylab("Discrimination Parameter") + xlab("")

  # convergence
  convergence <- x.out %>% dplyr::select(row, Rhat, n.eff)

  # extract latent values
  beginning <- K+2
  end <- nrow(x.out)
  latent <- x.out[beginning:end,]
  data$latent <- latent$X50.
  data$latent_se <- latent$sd
  data$latent_lwr <- latent$X2.5.
  data$latent_upr <- latent$X97.5.
  data <- data %>% dplyr::select(1, contains("latent"))

  # extract all draws
  draws <- data.frame(t(fit.latent[["BUGSoutput"]][["sims.list"]][["latent"]]))
  item_id <- data[,1]
  alldraws <- cbind(item_id,draws)

  # create results object
  list(results = data,
       betas = betas,
       beta.plot = beta.plot,
       convergence = convergence,
       alldraws = alldraws)
}

latent.mod2 <- function(data.name){
  # load packages
  library(R2jags)
  library(tidyverse)
  data <- data.name

  # remove if all missing
  cols <- ncol(data)
  data$test <- apply(data[,2:cols],MARGIN=1,function(x) sum(is.na(x)))
  data <- data %>% filter(test!=cols-1) %>% dplyr::select(-test)
  items <- data %>% dplyr::select(-1)

  # set up data for latent model
  matrix <- items %>%
    mutate(across(everything(),function(x)c(scale(x)))) %>%
    as.matrix()
  list.data <- list(
    y = matrix,
    nrow = nrow(matrix),
    K = ncol(matrix)
  )
  K <- ncol(matrix)

  #model2
  mod2 <- function(){
    for (i in 1:nrow){
      latent[i] ~ dnorm(0,1)
      for(k in 1:K){
        y[i,k] ~ dnorm(mu[i,k], tau[k])
        mu[i,k] <- b[k]*latent[i]
      }
    }
    b[1] <- 1
    tau[1] ~ dgamma(1,.1)
    for(i in 2:K){
      b[i] ~ dnorm(0,.1)
      tau[i]~dgamma(1, .1)
    }
  }
  model.choice <- ifelse(length(table(sign(cor(items, use="pair"))>0))>1,mod2,mod1)

  #run jags
  latent.params <- c("latent", "b")
  fit.latent <- jags(data=list.data, inits=NULL, latent.params, model.file=mod2, n.chains=2, n.iter=4000, n.burnin=2000)
  x <- print(fit.latent)
  x.out<-data.frame(x$summary)

  # betas
  x.out$row <- rownames(x.out)
  varnames <- colnames(items)
  betas <- x.out %>% filter(grepl('b', row)) %>%
    rename(lwr = 3, med = 5, upr = 7) %>%
    mutate(var = varnames) %>%
    dplyr::select(var, lwr, med, upr)
  beta.plot <- ggplot(betas, aes(x=reorder(var, med), y=med, ymin=lwr, ymax=upr)) +
    geom_pointrange() + coord_flip() + ylab("Discrimination Parameter") + xlab("")

  # convergence
  convergence <- x.out %>% dplyr::select(row, Rhat, n.eff)

  # extract latent values
  beginning <- K+2
  end <- nrow(x.out)
  latent <- x.out[beginning:end,]
  data$latent <- latent$X50.
  data$latent_se <- latent$sd
  data$latent_lwr <- latent$X2.5.
  data$latent_upr <- latent$X97.5.
  data <- data %>% dplyr::select(1, contains("latent"))

  # extract all draws
  draws <- data.frame(t(fit.latent[["BUGSoutput"]][["sims.list"]][["latent"]]))
  item_id <- data[,1]
  alldraws <- cbind(item_id,draws)

  # create results object
  list(results = data,
       betas = betas,
       beta.plot = beta.plot,
       convergence = convergence,
       alldraws = alldraws)
}

linreg <- function(regdat){
  library(broom)
  library(tidyverse)
  library(stargazer)
  regdat <- regdat
  my_formula <- function(colPosition, trainSet){
    dep_part<- paste(colnames(trainSet)[colPosition],"~",sep=" ")
    ind_part<- paste(colnames(trainSet)[-colPosition],collapse=" + ")
    dt_formula<- as.formula(paste(dep_part,ind_part,sep=" "))
    return(dt_formula)
  }
  model.info <- my_formula( 1, regdat)
  mod <- lm(model.info, data=regdat)
  tidymod <- tidy(mod, conf.int=T) %>% mutate(sig = ifelse(p.value<0.05,1,0)) %>%
    filter(term!="(Intercept)")
  dvname <- colnames(regdat[1])
  modplot <- ggplot(tidymod, aes(x=reorder(term,estimate),y=estimate,ymin=conf.low, ymax=conf.high)) +
    geom_hline(yintercept=0, linetype="dotted") +
    xlab("") + ylab("") +
    geom_pointrange() + coord_flip() +
    theme_minimal() + theme(panel.border = element_rect(fill=NA, linewidth=0.5),
                            legend.position = "none") +
    ggtitle(paste("DV =", dvname, sep=""))
  print(summary(regdat))
  print(model.info)
  stargazer(mod, type="text")
  plot(modplot)
  list(model = mod, tidymodel = tidymod, modelplot = modplot)
}

propreg <- function(bf.obj, model.dat, id_var,iterations){
  library(fastDummies)
  library(MASS)
  library(progress)
  my_formula <- function(colPosition, trainSet){
    dep_part<- paste(colnames(trainSet)[colPosition],"~",sep=" ")
    ind_part<- paste(colnames(trainSet)[-colPosition],collapse=" + ")
    dt_formula<- as.formula(paste(dep_part,ind_part,sep=" "))
    return(dt_formula)
  }
  draws <- bf.obj$alldraws
  cols <- sample(2:ncol(draws),size=iterations,replace=F)
  drawres <- NULL
  pb <- progress_bar$new(total = iterations)
  for(i in 1:iterations){
    pb$tick()
    tmp <- draws %>% dplyr::select(1, latent = cols[i])
    tmp <- left_join(tmp, model.dat, by=id_var) %>%
      dplyr::select(all_of(colnames(model.dat)),latent) %>%
      dplyr::select(-all_of(id_var)) %>% na.omit()
    tmp <- fastDummies::dummy_cols(tmp,remove_first_dummy = T, remove_selected_columns = T)
    modelform <- my_formula(1,tmp)
    mod <- lm(modelform, data=tmp)
    drawres <- rbind(drawres, MASS::mvrnorm(n=1,mu=coef(mod),Sigma=vcov(mod)))
  }
  qtiles <- function(x){quantile(x, probs=c(0.025,0.5,0.975))}
  drawres <- t(apply(drawres,MARGIN=2,qtiles))
  data.frame(var = rownames(drawres), lwr = drawres[,1], med = drawres[,2], upr = drawres[,3])
}

relplot <- function(x,y,data,facet){
  if(missing(facet)){
  tmp <- data %>%
    dplyr::select(x = all_of(x),
                  y = all_of(y))
  ggplot(tmp, aes(x=x, y=y)) +
    geom_point(shape=1) + geom_smooth() +
    theme_minimal() + theme(panel.border = element_rect(fill=NA, linewidth = 0.5)) +
    xlab(x) + ylab(y)
  } else {
    tmp <- data %>%
      dplyr::select(x = all_of(x),
                    y = all_of(y),
                    groupvar = all_of(facet))
    ggplot(tmp, aes(x=x, y=y)) +
      geom_point(shape=1) + geom_smooth() +
      theme_minimal() + theme(panel.border = element_rect(fill=NA, linewidth = 0.5)) +
      xlab(x) + ylab(y) + facet_wrap(~groupvar) +
      ggtitle(paste("Facet Var=",paste(facet),sep=""))
  }
}

