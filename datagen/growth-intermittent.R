#------------------------------------------------------------------------------#
# DATA GENERATION: GROWTH DATA WITH INTERMITTENT MISSINGNESS ----
#
# Enders, Keller, and Laurenceau. Missing not at random models for multilevel
# analyses of longitudinal and intensive longitudinal data.
# Online materials: https://blimp-stats.github.io/mnar-mlm/
#
# This script generates data/growth-intermittent.csv. Running it with the
# settings below reproduces that file exactly (see the README for software versions).
#
# FOCAL MODEL
# Linear growth model for N = 500 persons and TIME = 0, 1, 2, 3, 4. The complete
# data are the same as in growth-dropout.R. Only the missingness differs.
#
#   Y_ti    = alpha_i + beta_i(TIME_ti) + e_ti         e_ti ~ N(0, 0.701)
#   alpha_i = 6.4165 + zeta_alpha_i
#   beta_i  = -0.6695 - 0.7656(GROUP_i) + zeta_beta_i
#
#   (zeta_alpha_i, zeta_beta_i) ~ MVN(0, Tau), Tau = [0.3005 0.0750
#                                                     0.0750 0.1217]
#   GROUP_i ~ Bernoulli(.60)
#
# The group effect on the intercept is 0 in the population. The analysis
# models still estimate it.
#
# MISSINGNESS MODEL
# Probit model for an intermittent missingness indicator M. Any occasion can
# be missing, including baseline.
#
#   M*_ti = lambda_t + l1(GROUP_i) + l2(zeta_alpha_i) + l3(zeta_beta_i)
#           + l4(Ydet_ti) + l5(Ydet_t-1,i) + u_i + z_ti
#
#   u_i ~ N(0, 0.538)     z_ti ~ N(0, 1)
#   M_ti = 1 when M*_ti > 0
#
#   Ydet_ti = Y_ti - (alpha_i + beta_i(TIME_ti)) is the detrended outcome, the
#   score's departure from the person's own trajectory, and Ydet_t-1,i is its
#   lag. At TIME = 0 there is no previous score, so the detrended lag is 0, a
#   score on the person's own trajectory. The current score is missing whenever
#   M_ti = 1, so l4 is the MNAR effect of the unseen score. The random effects
#   enter as residuals (zeta), which are uncorrelated with GROUP. u_i is a
#   person-level random intercept (overall missingness propensity). Given the
#   complete data and u_i, the occasions are drawn separately.
#
# HOW THE MISSINGNESS COEFFICIENTS ARE CHOSEN
# The script does not set l1 to l5 directly. Let W = 1 / (1 - R2_within) and
# B = ICC * W / (1 - ICC). The person-level predictors jointly contribute a
# variance of R2_between * B to M*, and u_i contributes the rest of B. The
# occasion-level predictors jointly contribute R2_within * W, and z contributes
# the rest of W (a variance of 1). The ICC of M* is therefore .35, and each set
# of predictors explains half of its level's variance (pooled over occasions).
# The individual r2 settings are relative weights within each set. A
# predictor's own share differs from its setting when the predictors are
# correlated. The script then solves for each occasion intercept lambda_t so
# the expected missingness rate at TIME = t matches its target. A single sample
# of 500 persons does not hit the targets exactly.
#
# OUTPUT COLUMNS
#   l2id   person identifier
#   time   occasion (0 to 4)
#   y      outcome (NA when missing)
#   group  binary group indicator
#
# REQUIRES: the mvtnorm package
#------------------------------------------------------------------------------#

#------------------------------------------------------------------------------#
# LOAD PACKAGES ----
#------------------------------------------------------------------------------#

library(mvtnorm)

#------------------------------------------------------------------------------#
# SETTINGS ----
#------------------------------------------------------------------------------#

seed     <- 12345
N        <- 500             # persons
N_prelim <- 100000          # persons in the preliminary sample (Step 2)
times    <- 0:4             # occasions
outfile  <- 'growth-intermittent.csv'

# focal model parameters
p_group <- 0.60             # P(GROUP = 1)
g0a     <- 6.4165           # intercept mean
g0b     <- -0.6695          # slope mean for GROUP = 0
g1b     <- -0.7656          # group difference in slopes
tau     <- matrix(c(0.3005, 0.075, 0.075, 0.1217), nrow = 2)  # random effect covariance matrix
resvar  <- 0.701            # within-person residual variance

# scaling inputs for the missingness model (see the header)
ICC        <- 0.35
R2_between <- 0.50
R2_within  <- 0.50

# relative weights for the person-level predictors (sum to R2_between)
r2_group   <- 0.05          # GROUP
r2_zalpha  <- 0.25          # intercept residual
r2_zbeta   <- 0.20          # slope residual

# relative weights for the occasion-level predictors (sum to R2_within)
r2_y       <- 0.40          # detrended current outcome
r2_ylag    <- 0.10          # detrended lagged outcome

# target missingness rates for TIME = 0 to 4
miss_target <- c(`0` = 0.10, `1` = 0.0556, `2` = 0.1854, `3` = 0.1854, `4` = 0.1854)

#------------------------------------------------------------------------------#
# FUNCTIONS ----
#------------------------------------------------------------------------------#

# simulate the complete data for n persons
make_data <- function(n) {
  dat <- data.frame(l2id = 1:n, group = rbinom(n, 1, p_group))
  u <- rmvnorm(n, c(0, 0), tau)
  dat$alpha <- g0a + u[, 1]
  dat$beta  <- g0b + g1b * dat$group + u[, 2]
  long <- dat[rep(seq_len(n), each = length(times)), ]
  long$time <- rep(times, times = n)
  long$y <- long$alpha + long$beta * long$time + rnorm(nrow(long), 0, sqrt(resvar))
  # detrended outcome and its lag (the detrended lag is 0 at baseline)
  long$ydet <- long$y - (long$alpha + long$beta * long$time)
  long$ydetlag <- ave(long$ydet, long$l2id, FUN = function(v) c(0, v[-length(v)]))
  # random effect residuals (uncorrelated with GROUP)
  long$zalpha <- long$alpha - g0a
  long$zbeta  <- long$beta - (g0b + g1b * long$group)
  long
}

# Each coefficient starts at sqrt(weight / predictor variance). The set is then
# rescaled so the predictors jointly contribute the target variance, allowing
# for their covariances.
solve_coefs <- function(target, Sigma) {
  b <- sqrt(target / diag(Sigma))
  b * sqrt(sum(target) / as.numeric(t(b) %*% Sigma %*% b))
}

#------------------------------------------------------------------------------#
# STEP 1: VARIANCE TARGETS ----
#------------------------------------------------------------------------------#

W <- 1 / (1 - R2_within)
B <- ICC * W / (1 - ICC)
var_u <- (1 - R2_between) * B   # variance of the person-level random intercept u_i

#------------------------------------------------------------------------------#
# STEP 2: PREDICTOR COVARIANCE MATRICES FROM A PRELIMINARY SAMPLE ----
#------------------------------------------------------------------------------#

# The covariance matrices of the predictors are computed from a large
# preliminary sample with the same design. (Here they also have simple closed
# forms. Using a preliminary sample keeps the method the same in all four
# scripts.) The preliminary sample uses its own seed so it does not share
# random numbers with the data in Step 4.
set.seed(seed + 1)
pre <- make_data(N_prelim)
Sigma_L2 <- cov(cbind(pre$group, pre$zalpha, pre$zbeta))
Sigma_L1 <- cov(cbind(pre$ydet, pre$ydetlag))

#------------------------------------------------------------------------------#
# STEP 3: SOLVE FOR THE MISSINGNESS COEFFICIENTS ----
#------------------------------------------------------------------------------#

coef_L2 <- solve_coefs(c(r2_group, r2_zalpha, r2_zbeta) * B, Sigma_L2)  # l1, l2, l3
coef_L1 <- solve_coefs(c(r2_y, r2_ylag) * W, Sigma_L1)                   # l4, l5

#------------------------------------------------------------------------------#
# STEP 4: GENERATE THE COMPLETE DATA ----
#------------------------------------------------------------------------------#

set.seed(seed)
long <- make_data(N)

#------------------------------------------------------------------------------#
# STEP 5: GENERATE MISSINGNESS ----
#------------------------------------------------------------------------------#

# person-level random intercept, then the part of M* other than lambda_t and z
u_i <- rnorm(N, 0, sqrt(var_u))
eta <- as.vector(
  cbind(long$group, long$zalpha, long$zbeta) %*% coef_L2 +
  cbind(long$ydet, long$ydetlag) %*% coef_L1) +
  rep(u_i, each = length(times))

# solve for each occasion intercept that gives the target missingness rate
lambda <- sapply(names(miss_target), function(t) {
  idx <- which(long$time == as.integer(t))
  f <- function(a) mean(pnorm(a + eta[idx])) - miss_target[t]
  uniroot(f, interval = c(-10, 10), extendInt = 'yes')$root
})

# draw M* = lambda_t + eta + z, and Y is missing when M* > 0
long$m <- as.integer(lambda[as.character(long$time)] + eta + rnorm(nrow(long)) > 0)
long$y[long$m == 1] <- NA

#------------------------------------------------------------------------------#
# STEP 6: CHECK AND SAVE ----
#------------------------------------------------------------------------------#

# missingness coefficients and achieved rates versus targets
print(round(c(l1 = coef_L2[1], l2 = coef_L2[2], l3 = coef_L2[3], l4 = coef_L1[1], l5 = coef_L1[2]), 3))
achieved <- tapply(long$m, long$time, mean)
print(round(rbind(target = miss_target, achieved = achieved), 3))

# writes the file to the working directory (an existing file is overwritten)
out <- long[, c('l2id', 'time', 'y', 'group')]
out$y <- round(out$y, 9)
write.csv(out, outfile, row.names = FALSE, quote = FALSE)

# confirm the match when the repository's copy is in ../data
ref <- file.path('..', 'data', outfile)
if (file.exists(ref)) cat('Identical to', ref, ':', identical(readLines(ref), readLines(outfile)), '\n')
