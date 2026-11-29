#------------------------------------------------------------------------------#
# DATA GENERATION: GROWTH DATA WITH INTERMITTENT MISSINGNESS ----
#
# Enders, Keller, and Laurenceau. Missing not at random models for multilevel
# analyses of longitudinal and intensive longitudinal data.
# Online materials: https://blimp-stats.github.io/mnar-mlm/
#
# This script generates data/growth-intermittent.csv. Running it with the
# settings below reproduces that file exactly. Changing any setting, the seed,
# or the order of the steps produces a different data set.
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
# be missing, including baseline, and each occasion is drawn independently.
#
#   M*_ti = lambda_t + l1(GROUP_i) + l2(zeta_alpha_i) + l3(zeta_beta_i)
#           + l4(Y_ti - Yhat_ti) + l5(Y_t-1,i - Yhat_t-1,i) + u_i + z_ti
#
#   Yhat_ti = alpha_i + beta_i(TIME_ti) is the person's own trajectory, so the
#   last two predictors are detrended outcomes. The current score Y_ti is
#   missing whenever M_ti = 1, so l4 is the MNAR effect of the unseen score.
#   The random effects enter as residuals (zeta), which are uncorrelated with
#   GROUP. u_i is a person-level random intercept (overall missingness
#   propensity), and z_ti ~ N(0, 1).
#
#   At TIME = 0 there is no previous score, so the detrended lag is set to 0,
#   a score on the person's own trajectory.
#
# HOW THE MISSINGNESS COEFFICIENTS ARE CHOSEN
# The script does not set l1 to l5 directly. It solves for the values that
# give each predictor a target share of the variance of M* (the R2 targets
# below). It then solves for each occasion intercept lambda_t so the expected
# missingness rate at TIME = t matches its target. A single sample of 500
# persons does not hit the targets exactly.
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

# variance targets for the missingness model's latent response M*
ICC_target <- 0.35          # share of predictor-plus-error variance that is between persons
R2_between <- 0.50          # share of between-person variance explained by the person-level predictors
R2_within  <- 0.50          # share of within-person variance explained by the occasion-level predictors

r2_group   <- 0.05          # GROUP (as a share of the between-person variance)
r2_zalpha  <- 0.25          # intercept residual
r2_zbeta   <- 0.20          # slope residual
r2_y       <- 0.40          # detrended current outcome (as a share of the within-person variance)
r2_ylag    <- 0.10          # detrended lagged outcome

# target missingness rates for TIME = 0 to 4
miss_target <- c(`0` = 0.10, `1` = 0.0555555555555556, `2` = 0.1854, `3` = 0.1854, `4` = 0.1854)

#------------------------------------------------------------------------------#
# STEP 1: TARGET VARIANCES AND PERSON-LEVEL PREDICTOR COVARIANCES ----
#------------------------------------------------------------------------------#

# The within-person residual of M* has variance 1. W is the total within-person
# variance implied by R2_within, and B is the between-person variance implied
# by the ICC. The person-level random intercept u_i carries the between-person
# variance that the predictors do not explain.
W <- 1 / (1 - R2_within)
B <- ICC_target * W / (1 - ICC_target)
var_u <- (1 - R2_between) * B

# covariance matrix of the person-level predictors GROUP, zeta_alpha, and zeta_beta
Sigma_L2 <- matrix(c(
  p_group * (1 - p_group), 0,          0,
  0,                       tau[1, 1],  tau[1, 2],
  0,                       tau[1, 2],  tau[2, 2]
), nrow = 3, byrow = TRUE)

#------------------------------------------------------------------------------#
# STEP 2: PRELIMINARY SAMPLE FOR THE OCCASION-LEVEL PREDICTOR COVARIANCES ----
#------------------------------------------------------------------------------#

# The covariance matrix of the two detrended outcomes has no simple closed
# form, so it is computed from a large preliminary sample.
set.seed(seed)
pre <- data.frame(group = rbinom(N_prelim, 1, p_group))
u <- rmvnorm(N_prelim, c(0, 0), tau)
pre$alpha <- g0a + u[, 1]
pre$beta  <- g0b + g1b * pre$group + u[, 2]
pre$l2id  <- 1:N_prelim

pre_long <- pre[rep(seq_len(nrow(pre)), each = length(times)), ]
pre_long$time <- rep(times, times = nrow(pre))
pre_long <- pre_long[order(pre_long$l2id, pre_long$time), ]
pre_long$y <- pre_long$alpha + pre_long$beta * pre_long$time +
  rnorm(nrow(pre_long), 0, sqrt(resvar))

# detrended current and lagged outcomes (the detrended lag is 0 at baseline)
pre_long$ydet <- pre_long$y - (pre_long$alpha + pre_long$beta * pre_long$time)
pre_long$ylagdet <- ave(pre_long$ydet, pre_long$l2id, FUN = function(v) c(0, v[-length(v)]))

Sigma_L1 <- cov(cbind(pre_long$ydet, pre_long$ylagdet))

#------------------------------------------------------------------------------#
# STEP 3: SOLVE FOR THE MISSINGNESS COEFFICIENTS ----
#------------------------------------------------------------------------------#

# Each coefficient starts at sqrt(target variance / predictor variance). The
# set is then rescaled so the predictors jointly explain the target variance,
# allowing for their covariances.
solve_coefs <- function(target, Sigma) {
  b <- sqrt(target / diag(Sigma))
  b * sqrt(sum(target) / as.numeric(t(b) %*% Sigma %*% b))
}
coef_L2 <- solve_coefs(c(r2_group, r2_zalpha, r2_zbeta) * B, Sigma_L2)  # l1, l2, l3
coef_L1 <- solve_coefs(c(r2_y, r2_ylag) * W, Sigma_L1)                   # l4, l5

#------------------------------------------------------------------------------#
# STEP 4: GENERATE THE COMPLETE DATA ----
#------------------------------------------------------------------------------#

set.seed(seed)
dat <- data.frame(group = rbinom(N, 1, p_group))
u <- rmvnorm(N, c(0, 0), tau)
dat$alpha <- g0a + u[, 1]
dat$beta  <- g0b + g1b * dat$group + u[, 2]
dat$l2id  <- 1:N

long <- dat[rep(seq_len(nrow(dat)), each = length(times)), ]
long$time <- rep(times, times = nrow(dat))
long <- long[order(long$l2id, long$time), ]
long$y <- long$alpha + long$beta * long$time + rnorm(nrow(long), 0, sqrt(resvar))

long$ydet <- long$y - (long$alpha + long$beta * long$time)
long$ylagdet <- ave(long$ydet, long$l2id, FUN = function(v) c(0, v[-length(v)]))

# random effect residuals (uncorrelated with GROUP)
long$zalpha <- long$alpha - g0a
long$zbeta  <- long$beta - (g0b + g1b * long$group)

#------------------------------------------------------------------------------#
# STEP 5: GENERATE MISSINGNESS ----
#------------------------------------------------------------------------------#

# M* without the occasion intercepts
u_i <- rnorm(N, 0, sqrt(var_u))
eta <- cbind(long$group, long$zalpha, long$zbeta) %*% coef_L2 +
  rep(u_i, each = length(times)) +
  cbind(long$ydet, long$ylagdet) %*% coef_L1 +
  rnorm(nrow(long), 0, 1)

# solve for each occasion intercept that gives the target missingness rate
lambda <- sapply(names(miss_target), function(t) {
  idx <- which(long$time == as.integer(t))
  f <- function(a) mean(pnorm(a + eta[idx])) - miss_target[t]
  uniroot(f, interval = c(-50, 50), extendInt = 'yes')$root
})

# draw the missing values, one independent draw per occasion
set.seed(seed)
long$m <- as.integer(runif(nrow(long)) < pnorm(lambda[as.character(long$time)] + eta))
long$y[long$m == 1] <- NA

#------------------------------------------------------------------------------#
# STEP 6: CHECK AND SAVE ----
#------------------------------------------------------------------------------#

# achieved missingness rates versus targets
achieved <- tapply(long$m, long$time, mean)
print(round(rbind(target = miss_target, achieved = achieved), 3))

out <- long[, c('l2id', 'time', 'y', 'group')]
out$y <- round(out$y, 9)
write.csv(out, outfile, row.names = FALSE, quote = FALSE)

# confirm the match when the repository's copy is in ../data
ref <- file.path('..', 'data', outfile)
if (file.exists(ref)) cat('Identical to', ref, ':', identical(readLines(ref), readLines(outfile)), '\n')
