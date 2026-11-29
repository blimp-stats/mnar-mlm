#------------------------------------------------------------------------------#
# DATA GENERATION: INTENSIVE DATA WITH DROPOUT ----
#
# Enders, Keller, and Laurenceau. Missing not at random models for multilevel
# analyses of longitudinal and intensive longitudinal data.
# Online materials: https://blimp-stats.github.io/mnar-mlm/
#
# This script generates data/intensive-dropout.csv. Running it with the
# settings below reproduces that file exactly (see the README for software
# versions).
#
# FOCAL MODEL
# Location-scale model for N = 125 persons and TIME = 0, 1, ..., 19. Each person
# has a random intercept, a random slope for a time-varying covariate X, and a
# random log residual variance (omega).
#
#   Y_ti    = alpha_i + beta_i(X_ti - Xbar_i) + e_ti     e_ti ~ N(0, exp(omega_i))
#   alpha_i = 4.308 - 0.381(GROUP_i) + zeta_alpha_i
#   beta_i  = -0.082 - 0.150(GROUP_i) + zeta_beta_i
#   omega_i = -1.150 + zeta_omega_i
#
#   (zeta_alpha_i, zeta_beta_i, zeta_omega_i) ~ MVN(0, Tau)
#   Tau = [ 0.676   0.0228  -0.217
#           0.0228  0.030   -0.0288
#          -0.217  -0.0288   0.457 ]
#   GROUP_i ~ Bernoulli(.36)
#
#   X_ti = mu_Xi + w_ti, where mu_Xi ~ N(4.048, 0.582) and w_ti ~ N(0, 1.080)
#   (ICC of X = .35). Xbar_i is the person's mean of X over all 20 complete
#   occasions. The released X has missing values, so centering it gives a
#   slightly different covariate.
#
# The population values were adapted from a location-scale model fitted to the
# diary data in Applied Data Modeling in Blimp (Enders & Keller).
#
# MISSINGNESS MODEL
# Probit model for a monotone dropout indicator M. D_ti is a switch that equals
# 0 for TIME = 0 to 6 and 1 afterward, so the first seven occasions are complete.
#
#   M*_ti = lambda_t + D_ti[l1(GROUP_i) + l2(zeta_alpha_i) + l3(zeta_omega_i)
#                           + l4(Yc_ti) + l5(Yc_t-1,i)] + z_ti    z_ti ~ N(0, 1)
#
#   M_ti = 1 when M*_ti > 0, so P(M_ti = 1) = Phi(lambda_t + predictors).
#
#   Yc_ti = Y_ti - alpha_i is the outcome centered at the person's latent mean,
#   and Yc_t-1,i is its lag. The current score is missing whenever M_ti = 1, so
#   l4 is the MNAR effect of the unseen score. The random effects enter as
#   residuals (zeta), which are uncorrelated with GROUP. The random slope is not
#   a separate predictor (it enters only through Y). The model has no
#   person-level random intercept. With at most one M = 1 per person, an
#   analysis model could not estimate one.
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
# sample of 125 persons does not hit the targets exactly.
#
# OUTPUT COLUMNS
#   l2id   person identifier
#   time   occasion (0 to 19)
#   y      outcome (NA at the dropout occasion and afterward)
#   x      time-varying covariate (missing whenever y is missing)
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
N        <- 125             # persons
N_prelim <- 50000           # persons in the preliminary sample (Step 2)
times    <- 0:19            # occasions
switch_t <- 7               # first occasion where dropout can occur
outfile  <- 'intensive-dropout.csv'

# focal model parameters
p_group <- 0.36             # P(GROUP = 1)
g0a <- 4.308                # intercept mean for GROUP = 0
g1a <- -0.381               # group difference in intercepts
g0b <- -0.082               # slope mean for GROUP = 0
g1b <- -0.15                # group difference in slopes
g0o <- -1.150               # mean log residual variance
tau <- matrix(c(
   0.676,   0.0228, -0.217,
   0.0228,  0.03,   -0.0288,
  -0.217,  -0.0288,  0.457
), nrow = 3, byrow = TRUE)  # covariance matrix of (zeta_alpha, zeta_beta, zeta_omega)

# covariate parameters
x_mean    <- 4.048
x_between <- 0.582
x_within  <- 1.080

# scaling inputs for the missingness model (see the header)
ICC        <- 0.35
R2_between <- 0.50
R2_within  <- 0.50

# relative weights for the person-level predictors (sum to R2_between)
r2_group   <- 0.05          # GROUP
r2_zalpha  <- 0.20          # intercept residual
r2_zomega  <- 0.25          # log-variance residual

# relative weights for the occasion-level predictors (sum to R2_within)
r2_y       <- 0.40          # centered current outcome
r2_ylag    <- 0.10          # centered lagged outcome

# target dropout hazards for TIME = switch_t to 19 (about 53% cumulative dropout by TIME = 19)
hazard_target <- setNames(rep(0.057, length(switch_t:max(times))), as.character(switch_t:max(times)))

#------------------------------------------------------------------------------#
# FUNCTIONS ----
#------------------------------------------------------------------------------#

# simulate the complete data for n persons
make_data <- function(n) {
  dat <- data.frame(l2id = 1:n, group = rbinom(n, 1, p_group))
  u <- rmvnorm(n, c(0, 0, 0), tau)
  dat$alpha <- g0a + g1a * dat$group + u[, 1]
  dat$beta  <- g0b + g1b * dat$group + u[, 2]
  dat$omega <- g0o + u[, 3]
  long <- dat[rep(seq_len(n), each = length(times)), ]
  long$time <- rep(times, times = n)
  long$x <- rep(rnorm(n, x_mean, sqrt(x_between)), each = length(times)) +
    rnorm(nrow(long), 0, sqrt(x_within))
  xwithin <- long$x - ave(long$x, long$l2id, FUN = mean)
  long$y <- long$alpha + xwithin * long$beta + rnorm(nrow(long), 0, sqrt(exp(long$omega)))
  # outcome centered at the latent person mean, and its lag (0 at baseline, where D = 0)
  long$yc <- long$y - long$alpha
  long$yclag <- ave(long$yc, long$l2id, FUN = function(v) c(0, v[-length(v)]))
  # random effect residuals (uncorrelated with GROUP) and the dropout switch
  long$zalpha <- long$alpha - (g0a + g1a * long$group)
  long$zomega <- long$omega - g0o
  long$d <- ifelse(long$time < switch_t, 0, 1)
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
# preliminary sample with the same design (20 occasions). The preliminary
# sample uses its own seed so it does not share random numbers with the data
# in Step 4.
set.seed(seed + 1)
pre <- make_data(N_prelim)
Sigma_L2 <- cov(cbind(pre$d * pre$group, pre$d * pre$zalpha, pre$d * pre$zomega))
Sigma_L1 <- cov(cbind(pre$d * pre$yc, pre$d * pre$yclag))

#------------------------------------------------------------------------------#
# STEP 3: SOLVE FOR THE MISSINGNESS COEFFICIENTS ----
#------------------------------------------------------------------------------#

coef_L2 <- solve_coefs(c(r2_group, r2_zalpha, r2_zomega) * B, Sigma_L2)  # l1, l2, l3
coef_L1 <- solve_coefs(c(r2_y, r2_ylag) * W, Sigma_L1)                    # l4, l5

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
  cbind(long$d * long$group, long$d * long$zalpha, long$d * long$zomega) %*% coef_L2 +
  cbind(long$d * long$yc, long$d * long$yclag) %*% coef_L1)

# At each occasion, solve for the intercept that gives the target hazard among
# persons still in the study. Then draw M* = lambda_t + eta + z, and persons
# with M* > 0 drop out.
long$dropped <- FALSE
lambda <- setNames(rep(-Inf, switch_t), as.character(0:(switch_t - 1)))
for (t in names(hazard_target)) {
  idx <- which(!long$dropped & long$time == as.integer(t))
  f <- function(a) mean(pnorm(a + eta[idx])) - hazard_target[t]
  lambda[t] <- uniroot(f, interval = c(-10, 10), extendInt = 'yes')$root
  drops <- lambda[t] + eta[idx] + rnorm(length(idx)) > 0
  ids <- long$l2id[idx[drops]]
  long$dropped[long$l2id %in% ids & long$time >= as.integer(t)] <- TRUE
}

# M = 1 at the first missing occasion and NA afterward (rows kept, Y and X set to NA)
long$m <- 0
for (i in unique(long$l2id[long$dropped])) {
  rows <- which(long$l2id == i)
  first <- min(long$time[rows][long$dropped[rows]])
  long$m[rows[long$time[rows] == first]] <- 1
  long$m[rows[long$time[rows] > first]] <- NA
}
long$y[is.na(long$m) | long$m == 1] <- NA
long$x[is.na(long$y)] <- NA

#------------------------------------------------------------------------------#
# STEP 6: CHECK AND SAVE ----
#------------------------------------------------------------------------------#

# missingness coefficients and achieved hazards versus targets
print(round(c(l1 = coef_L2[1], l2 = coef_L2[2], l3 = coef_L2[3], l4 = coef_L1[1], l5 = coef_L1[2]), 3))
achieved <- sapply(names(hazard_target), function(t) mean(long$m[long$time == as.integer(t)], na.rm = TRUE))
print(round(rbind(target = hazard_target, achieved = achieved), 3))
cat('Cumulative dropout by TIME = 19:', round(mean(is.na(long$y[long$time == 19])), 3), '\n')

# writes the file to the working directory (an existing file is overwritten)
out <- long[, c('l2id', 'time', 'y', 'x', 'group')]
out$y <- round(out$y, 9)
out$x <- round(out$x, 9)
write.csv(out, outfile, row.names = FALSE, quote = FALSE)

# confirm the match when the repository's copy is in ../data
ref <- file.path('..', 'data', outfile)
if (file.exists(ref)) cat('Identical to', ref, ':', identical(readLines(ref), readLines(outfile)), '\n')
