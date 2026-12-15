\name{latentvar}
\alias{latentvar}
%- Also NEED an '\alias' for EACH other topic documented here.
\title{Bayesian factor analysis for latent variable
}
\description{
%%  ~~ A concise (1-5 lines) description of what the function does. ~~
}
\usage{
latentvar(data.name, source = "JAGS", anchor = "first", ...)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{data.name}{
Data frame. The first column is an identifier; all other columns are indicators of the latent variable.
}
  \item{source}{
\code{"JAGS"} (the default) fits the model in JAGS through R2jags. \code{"STAN"} fits the same model in Stan through brms. Both use 2 chains, 4000 iterations, 2000 burn-in and thinning of 2 (2000 saved draws), the same priors and the same choice between Model 1 and Model 2.
}
  \item{anchor}{
Only matters when some item correlations are negative. \code{"first"} (the default) uses Model 2 as before: the first item's loading is fixed at 1. \code{"strongest"}, or the name of an item, uses Model 3: that item's loading is only constrained to be positive, so the latent variable runs in the same direction as that item, and its scale comes from the latent variable's standard normal prior (as in Model 1). \code{"strongest"} picks the item with the largest loading on the first principal component of the item correlations. Model 3 is fitted with all loadings free and each draw is then flipped if the anchor's loading is negative, which gives exactly the draws of the model with that loading truncated at 0. Loadings are reported in the original item order.
}
  \item{...}{
Only used when \code{source = "STAN"}: passed to \code{brms::brm}, for example \code{control = list(adapt_delta = 0.99)} if Stan reports divergent transitions (this happens with very small samples).
}
}
\details{
This function estimates a latent variable using a set of indicator variables. Note that the first column in the input data frame should be an identifier code (such as a respondent ID), and all other columns should be indicator variables for the latent measure.

Items are standardized. If all item correlations are positive, Model 1 is used (loadings constrained to be positive). If any correlation is negative, Model 2 is used (the first item's loading is fixed at 1 and the others are free), so put an item that is clearly related to the latent variable first, or use \code{anchor = "strongest"}. With Model 2, the latent estimates lean towards the first item; if that item is only weakly related to the others, Model 2 fails to recover the latent variable.

The Stan version writes the same model in brms as a non-linear model on long data: the latent value is a respondent random intercept with standard deviation fixed at 1, the loadings have normal(0, sqrt(10)) priors (JAGS dnorm(0, .1)), and the residual standard deviations get the prior implied by gamma(1, .1) on the JAGS precision.
}
\value{
\item{results }{Data frame containing latent estimate for each observation, including latent estimate as well as lower and upper credible intervals.}
\item{betas }{Discrimination parameters for each item.}
\item{beta.plot }{Simple plot of discrimination parameters.}
\item{alldraws }{Complete posterior draws for each observation/respondent.}
\item{convergence }{Convergence information for model (Rhat and effective sample size; for Stan, n.eff is the bulk effective sample size).}
\item{model.selection }{The JAGS model used (Model 1, 2 or 3); the Stan fit uses the same model.}
\item{fit }{Only when \code{source = "STAN"}: the brms fit, for further checks (e.g. \code{rstan::get_num_divergent(out$fit$fit)}).}
}
\references{
%% ~put references to the literature/web site here ~
}
\author{
%%  ~~who you are~~
}
\note{
%%  ~~further notes~~
}

%% ~Make other sections like Warning with \section{Warning }{....} ~

\seealso{
%% ~~objects to See Also as \code{\link{help}}, ~~~
}

