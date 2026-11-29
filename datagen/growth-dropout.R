#------------------------------------------------------------------------------#
# DATA GENERATION: GROWTH DATA WITH DROPOUT ----
#
# Enders, Keller, and Laurenceau. Missing not at random models for multilevel
# analyses of longitudinal and intensive longitudinal data.
# Online materials: https://blimp-stats.github.io/mnar-mlm/
#
# This script generates data/growth-dropout.csv. Running it with the settings
# below reproduces that file exactly (see the README for software versions).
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
#                           + l4(Ydet_ti) + l5(Ydet_t-1,i)] + z_ti    z_ti ~ N(0, 1)
#
#   M_ti = 1 when M*_ti > 0, so P(M_ti = 1) = Phi(lambda_t + predictors).
#
#   Ydet_ti = Y_ti - (alpha_i + beta_i(TIME_ti)) is the detrended outcome, the
#   score's departure from the person's own trajectory, and Ydet_t-1,i is its
#   lag. The current score is missing whenever M_ti = 1, so l4 is the MNAR
#   effect of the unseen score. The random effects enter as residuals (zeta),
#   which are uncorrelated with GROUP. The model has no person-level random
#   intercept. With at most one M = 1 per person, an analysis model could not
#   estimate one.
#
# HOW THE MISSINGNESS COEFFICIENTS ARE CHOSEN
# The script does not set l1 to l5 directly. It scales them so the switched
# person-level predictors jointly contribute a variance of R2_between * B to
# M*, and the switched occasion-level predictors jointly contribute
# R2_within * W, where W = 1 / (1 - R2_within) and B = ICC * W / (1 - ICC).
# The residual z contributes 1. The individual r2 settings are relative
# weights within each set. A predictor's own share differs from its setting
# when the predictors are correlated. The script then solves for each occasion
# intercept lambda_t so the dropout hazard (the probability of dropping out at
# TIME = t among persons still in the study) matches its target. A single
# sample of 500 persons does not hit the targets exactly.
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

# target dropout hazards for TIME = 1 to 4
hazard_target <- c(`1` = 0.15, `2` = 0.1854, `3` = 0.1854, `4` = 0.1854)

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
  # detrended outcome and its lag (the lag is 0 at baseline, where D = 0)
  long$ydet <- long$y - (long$alpha + long$beta * long$time)
  long$ydetlag <- ave(long$ydet, long$l2id, FUN = function(v) c(0, v[-length(v)]))
  # random effect residuals (uncorrelated with GROUP) and the dropout switch
  long$zalpha <- long$alpha - g0a
  long$zbeta  <- long$beta - (g0b + g1b * long$group)
  long$d <- ifelse(long$time == 0, 0, 1)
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

#------------------------------------------------------------------------------#
# STEP 2: PREDICTOR COVARIANCE MATRICES FROM A PRELIMINARY SAMPLE ----
#------------------------------------------------------------------------------#

# The covariance matrices of the switched predictors are computed from a large
# preliminary sample with the same design. (Here they also have simple closed
# forms. Using a preliminary sample keeps the method the same in all four
# scripts.) The preliminary sample uses its own seed so it does not share
# random numbers with the data in Step 4.
set.seed(seed + 1)
pre <- make_data(N_prelim)
Sigma_L2 <- cov(cbind(pre$d * pre$group, pre$d * pre$zalpha, pre$d * pre$zbeta))
Sigma_L1 <- cov(cbind(pre$d * pre$ydet, pre$d * pre$ydetlag))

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
# STEP 5: GENERATE DROPOUT ----
#------------------------------------------------------------------------------#

# predictor part of M* (everything except lambda_t and z)
eta <- as.vector(
  cbind(long$d * long$group, long$d * long$zalpha, long$d * long$zbeta) %*% coef_L2 +
  cbind(long$d * long$ydet, long$d * long$ydetlag) %*% coef_L1)

# At each occasion, solve for the intercept that gives the target hazard among
# persons still in the study. Then draw M* = lambda_t + eta + z, and persons
# with M* > 0 drop out.
long$dropped <- FALSE
lambda <- c(`0` = -Inf)
for (t in names(hazard_target)) {
  idx <- which(!long$dropped & long$time == as.integer(t))
  f <- function(a) mean(pnorm(a + eta[idx])) - hazard_target[t]
  lambda[t] <- uniroot(f, interval = c(-10, 10), extendInt = 'yes')$root
  drops <- lambda[t] + eta[idx] + rnorm(length(idx)) > 0
  ids <- long$l2id[idx[drops]]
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

# missingness coefficients and achieved hazards versus targets
print(round(c(l1 = coef_L2[1], l2 = coef_L2[2], l3 = coef_L2[3], l4 = coef_L1[1], l5 = coef_L1[2]), 3))
achieved <- sapply(names(hazard_target), function(t) mean(long$m[long$time == as.integer(t)], na.rm = TRUE))
print(round(rbind(target = hazard_target, achieved = achieved), 3))
cat('Cumulative dropout by TIME = 4:', round(mean(is.na(long$y[long$time == 4])), 3), '\n')

# writes the file to the working directory (an existing file is overwritten)
out <- long[, c('l2id', 'time', 'y', 'group')]
out$y <- round(out$y, 9)
write.csv(out, outfile, row.names = FALSE, quote = FALSE)

# confirm the match when the repository's copy is in ../data
ref <- file.path('..', 'data', outfile)
if (file.exists(ref)) cat('Identical to', ref, ':', identical(readLines(ref), readLines(outfile)), '\n')
