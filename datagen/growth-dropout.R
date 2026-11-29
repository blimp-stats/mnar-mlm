#------------------------------------------------------------------------------#
# DATA GENERATION: GROWTH DATA WITH DROPOUT ----
#
# Enders, Keller, and Laurenceau. Missing not at random models for multilevel
# analyses of longitudinal and intensive longitudinal data.
# Online materials: https://blimp-stats.github.io/mnar-mlm/
#
# This script generates data/growth-dropout.csv. Running it with the settings
# below reproduces that file exactly. Changing any setting, the seed, or the
# order of the steps produces a different data set.
#
# FOCAL MODEL
# Linear growth model for N = 500 persons and TIME = 0, 1, 2, 3, 4.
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
# Probit model for a monotone dropout indicator M. D_ti is a switch that equals
# 0 at baseline and 1 afterward, so nobody drops out at TIME = 0.
#
#   M*_ti = lambda_t + D_ti[l1(GROUP_i) + l2(zeta_alpha_i) + l3(zeta_beta_i)
#                           + l4(Y_ti - Yhat_ti) + l5(Y_t-1,i - Yhat_t-1,i)] + z_ti
#
#   Yhat_ti = alpha_i + beta_i(TIME_ti) is the person's own trajectory, so the
#   last two terms are detrended outcomes. The current score Y_ti is missing
#   whenever M_ti = 1, so l4 is the MNAR effect of the unseen score.
#   The random effects enter as residuals (zeta), which are uncorrelated with
#   GROUP. z_ti ~ N(0, 1).
#
# HOW THE MISSINGNESS COEFFICIENTS ARE CHOSEN
# The script does not set l1 to l5 directly. It solves for the values that
# give each predictor a target share of the variance of M* (the R2 targets
# below). It then solves for each occasion intercept lambda_t so the dropout
# hazard (the probability of dropping out at TIME = t among persons still in
# the study) matches its target. A single sample of 500 persons does not hit
# the targets exactly.
#
# OUTPUT COLUMNS
#   l2id   person identifier
#   time   occasion (0 to 4)
#   y      outcome (NA at the dropout occasion and afterward)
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
outfile  <- 'growth-dropout.csv'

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

# target dropout hazards for TIME = 1 to 4
hazard_target <- c(`1` = 0.15, `2` = 0.1854, `3` = 0.1854, `4` = 0.1854)

#------------------------------------------------------------------------------#
# STEP 1: TARGET VARIANCES AND PERSON-LEVEL PREDICTOR COVARIANCES ----
#------------------------------------------------------------------------------#

# The within-person residual of M* has variance 1. W is the total within-person
# variance implied by R2_within, and B is the between-person variance implied
# by the ICC. With dropout there is no person-level random intercept in M*,
# because each person has at most one M = 1.
W <- 1 / (1 - R2_within)
B <- ICC_target * W / (1 - ICC_target)

# Covariance matrix of the switched person-level predictors D*GROUP, D*zeta_alpha,
# and D*zeta_beta, where D = 1 on 4 of the 5 occasions.
p_d1  <- 4/5
var_g <- p_group * (1 - p_group)
Sigma_L2 <- matrix(c(
  p_d1 * var_g + p_d1 * (1 - p_d1) * p_group^2, 0,                 0,
  0,                                            p_d1 * tau[1, 1],  p_d1 * tau[1, 2],
  0,                                            p_d1 * tau[1, 2],  p_d1 * tau[2, 2]
), nrow = 3, byrow = TRUE)

#------------------------------------------------------------------------------#
# STEP 2: PRELIMINARY SAMPLE FOR THE OCCASION-LEVEL PREDICTOR COVARIANCES ----
#------------------------------------------------------------------------------#

# The covariance matrix of the two switched detrended outcomes has no simple
# closed form, so it is computed from a large preliminary sample.
set.seed(seed)
pre <- data.frame(l2id = 1:N_prelim, group = rbinom(N_prelim, 1, p_group))
u <- rmvnorm(N_prelim, c(0, 0), tau)
pre$alpha <- g0a + u[, 1]
pre$beta  <- g0b + g1b * pre$group + u[, 2]

pre_long <- pre[rep(seq_len(nrow(pre)), each = length(times)), ]
pre_long$time <- rep(times, times = nrow(pre))
pre_long <- pre_long[order(pre_long$l2id, pre_long$time), ]
pre_long$y <- pre_long$alpha + pre_long$beta * pre_long$time +
  rnorm(nrow(pre_long), 0, sqrt(resvar))

# detrended current and lagged outcomes (the lag is 0 at baseline, where D = 0)
pre_long$ydet <- pre_long$y - (pre_long$alpha + pre_long$beta * pre_long$time)
pre_long$ylag <- ave(pre_long$y, pre_long$l2id, FUN = function(v) c(0, v[-length(v)]))
pre_long$ylagdet <- pre_long$ylag - (pre_long$alpha + pre_long$beta * (pre_long$time - 1))
pre_long$d <- ifelse(pre_long$time == 0, 0, 1)

Sigma_L1 <- cov(cbind(pre_long$d * pre_long$ydet, pre_long$d * pre_long$ylagdet))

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
dat <- data.frame(l2id = 1:N, group = rbinom(N, 1, p_group))
u <- rmvnorm(N, c(0, 0), tau)
dat$alpha <- g0a + u[, 1]
dat$beta  <- g0b + g1b * dat$group + u[, 2]

long <- dat[rep(seq_len(nrow(dat)), each = length(times)), ]
long$time <- rep(times, times = nrow(dat))
long <- long[order(long$l2id, long$time), ]
long$y <- long$alpha + long$beta * long$time + rnorm(nrow(long), 0, sqrt(resvar))

long$ydet <- long$y - (long$alpha + long$beta * long$time)
long$ylag <- ave(long$y, long$l2id, FUN = function(v) c(0, v[-length(v)]))
long$ylagdet <- long$ylag - (long$alpha + long$beta * (long$time - 1))

# random effect residuals (uncorrelated with GROUP)
long$zalpha <- long$alpha - g0a
long$zbeta  <- long$beta - (g0b + g1b * long$group)
long$d <- ifelse(long$time == 0, 0, 1)

#------------------------------------------------------------------------------#
# STEP 5: GENERATE DROPOUT ----
#------------------------------------------------------------------------------#

# M* without the occasion intercepts
eta <- cbind(long$d * long$group, long$d * long$zalpha, long$d * long$zbeta) %*% coef_L2 +
  cbind(long$d * long$ydet, long$d * long$ylagdet) %*% coef_L1 +
  rnorm(nrow(long), 0, 1)

# At each occasion, solve for the intercept that gives the target hazard among
# persons still in the study, then draw who drops out.
long$dropped <- FALSE
lambda <- c(`0` = -Inf)
set.seed(seed)
for (t in names(hazard_target)) {
  idx <- which(!long$dropped & long$time == as.integer(t))
  f <- function(a) mean(pnorm(a + eta[idx])) - hazard_target[t]
  lambda[t] <- uniroot(f, interval = c(-10, 10), extendInt = 'yes')$root
  drops <- runif(length(idx)) < pnorm(lambda[t] + eta[idx])
  ids <- unique(long$l2id[idx[drops]])
  long$dropped[long$l2id %in% ids & long$time >= as.integer(t)] <- TRUE
}

# M = 1 at the first missing occasion and NA afterward (rows kept, Y set to NA)
long$m <- 0
for (i in unique(long$l2id[long$dropped])) {
  rows <- which(long$l2id == i)
  first <- min(long$time[rows][long$dropped[rows]])
  long$m[rows[long$time[rows] == first]] <- 1
  long$m[rows[long$time[rows] > first]] <- NA
}
long$y[is.na(long$m) | long$m == 1] <- NA

#------------------------------------------------------------------------------#
# STEP 6: CHECK AND SAVE ----
#------------------------------------------------------------------------------#

# achieved hazards versus targets
achieved <- sapply(names(hazard_target), function(t) mean(long$m[long$time == as.integer(t)], na.rm = TRUE))
print(round(rbind(target = hazard_target, achieved = achieved), 3))
cat('Cumulative dropout by TIME = 4:', round(mean(is.na(long$y[long$time == 4])), 3), '\n')

out <- long[, c('l2id', 'time', 'y', 'group')]
out$y <- round(out$y, 9)
write.csv(out, outfile, row.names = FALSE, quote = FALSE)

# confirm the match when the repository's copy is in ../data
ref <- file.path('..', 'data', outfile)
if (file.exists(ref)) cat('Identical to', ref, ':', identical(readLines(ref), readLines(outfile)), '\n')
