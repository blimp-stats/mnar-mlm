#------------------------------------------------------------------------------#
# DATA GENERATION: INTENSIVE DATA WITH DROPOUT ----
#
# Enders, Keller, and Laurenceau. Missing not at random models for multilevel
# analyses of longitudinal and intensive longitudinal data.
# Online materials: https://blimp-stats.github.io/mnar-mlm/
#
# This script generates data/intensive-dropout.csv. Running it with the
# settings below reproduces that file exactly. Changing any setting, the seed,
# or the order of the steps produces a different data set.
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
#   (ICC of X = .35). Xbar_i is the person's mean of X over the 20 occasions.
#
# The population values were adapted from a location-scale model fitted to the
# diary data in Applied Data Modeling in Blimp (Enders & Keller).
#
# MISSINGNESS MODEL
# Probit model for a monotone dropout indicator M. D_ti is a switch that equals
# 0 for TIME = 0 to 6 and 1 afterward, so the first seven occasions are complete.
#
#   M*_ti = lambda_t + D_ti[l1(GROUP_i) + l2(zeta_alpha_i) + l3(zeta_omega_i)
#                           + l4(Y_ti - alpha_i) + l5(Y_t-1,i - alpha_i)] + z_ti
#
#   The last two predictors are the current and lagged outcomes centered at
#   the person's latent mean alpha_i. The current score Y_ti is missing whenever
#   M_ti = 1, so l4 is the MNAR effect of the unseen score. The random effects
#   enter as residuals (zeta), which are uncorrelated with GROUP. The random
#   slope does not predict dropout. z_ti ~ N(0, 1).
#
# HOW THE MISSINGNESS COEFFICIENTS ARE CHOSEN
# The script does not set l1 to l5 directly. It solves for the values that
# give each predictor a target share of the variance of M* (the R2 targets
# below). It then solves for each occasion intercept lambda_t so the dropout
# hazard (the probability of dropping out at TIME = t among persons still in
# the study) matches its target. A single sample of 125 persons does not hit
# the targets exactly.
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

# variance targets for the missingness model's latent response M*
ICC_target <- 0.35          # share of predictor-plus-error variance that is between persons
R2_within  <- 0.50          # share of within-person variance explained by the occasion-level predictors

r2_group   <- 0.05          # GROUP (as a share of the between-person variance)
r2_zalpha  <- 0.20          # intercept residual
r2_zomega  <- 0.25          # log-variance residual
r2_y       <- 0.40          # centered current outcome (as a share of the within-person variance)
r2_ylag    <- 0.10          # centered lagged outcome

# target dropout hazards for TIME = 7 to 19 (about 53% cumulative dropout by TIME = 19)
hazard_target <- setNames(rep(0.057, 13), as.character(7:19))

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
# and D*zeta_omega, where D = 1 on 13 of the 20 occasions.
p_d1  <- 13/20
var_g <- p_group * (1 - p_group)
Sigma_L2 <- matrix(c(
  p_d1 * var_g + p_d1 * (1 - p_d1) * p_group^2, 0,                 0,
  0,                                            p_d1 * tau[1, 1],  p_d1 * tau[1, 3],
  0,                                            p_d1 * tau[1, 3],  p_d1 * tau[3, 3]
), nrow = 3, byrow = TRUE)

#------------------------------------------------------------------------------#
# STEP 2: PRELIMINARY SAMPLE FOR THE OCCASION-LEVEL PREDICTOR COVARIANCES ----
#------------------------------------------------------------------------------#

# GROUP is drawn from a 2 x 2 table that also defines a second binary variable.
# That variable is never used, but the table must stay as is so the random
# number stream reproduces the data.
cells <- t(matrix(c(0.64 * 0.5, 0.36 * 0.5,
                    0.64 * 0.5, 0.36 * 0.5), ncol = 2))
dimnames(cells) <- list(c(0, 1), c(0, 1))
cells <- as.data.frame(as.table(cells))
draw_group <- function(n) {
  rows <- sample(seq_len(nrow(cells)), size = n, replace = TRUE, prob = cells$Freq)
  as.integer(as.character(cells$Var2[rows]))
}

# simulate the complete data for n persons (used in Steps 2 and 4)
make_data <- function(n) {
  dat <- data.frame(group = draw_group(n))
  u <- rmvnorm(n, c(0, 0, 0), tau)
  dat$alpha <- g0a + g1a * dat$group + u[, 1]
  dat$beta  <- g0b + g1b * dat$group + u[, 2]
  dat$omega <- g0o + u[, 3]
  dat$l2id  <- 1:n
  long <- dat[rep(seq_len(n), each = length(times)), ]
  long$time <- rep(times, times = n)
  long <- long[order(long$l2id, long$time), ]
  long$x <- rep(rnorm(n, x_mean, sqrt(x_between)), each = length(times)) +
    rnorm(nrow(long), 0, sqrt(x_within))
  xwithin <- long$x - ave(long$x, long$l2id, FUN = mean)
  long$y <- long$alpha + xwithin * long$beta + rnorm(nrow(long), 0, sqrt(exp(long$omega)))
  # outcome centered at the latent person mean, and its lag (0 at baseline)
  long$yc <- long$y - long$alpha
  long$yclag <- ave(long$yc, long$l2id, FUN = function(v) c(0, v[-length(v)]))
  long$d <- ifelse(long$time < switch_t, 0, 1)
  long
}

# The covariance matrix of the two switched centered outcomes has no simple
# closed form, so it is computed from a large preliminary sample.
set.seed(seed)
pre_long <- make_data(N_prelim)
Sigma_L1 <- cov(cbind(pre_long$d * pre_long$yc, pre_long$d * pre_long$yclag))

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
coef_L2 <- solve_coefs(c(r2_group, r2_zalpha, r2_zomega) * B, Sigma_L2)  # l1, l2, l3
coef_L1 <- solve_coefs(c(r2_y, r2_ylag) * W, Sigma_L1)                    # l4, l5

#------------------------------------------------------------------------------#
# STEP 4: GENERATE THE COMPLETE DATA ----
#------------------------------------------------------------------------------#

set.seed(seed)
long <- make_data(N)

# random effect residuals (uncorrelated with GROUP)
long$zalpha <- long$alpha - (g0a + g1a * long$group)
long$zomega <- long$omega - g0o

#------------------------------------------------------------------------------#
# STEP 5: GENERATE DROPOUT ----
#------------------------------------------------------------------------------#

# M* without the occasion intercepts
eta <- cbind(long$d * long$group, long$d * long$zalpha, long$d * long$zomega) %*% coef_L2 +
  cbind(long$d * long$yc, long$d * long$yclag) %*% coef_L1 +
  rnorm(nrow(long), 0, 1)

# At each occasion, solve for the intercept that gives the target hazard among
# persons still in the study, then draw who drops out.
long$dropped <- FALSE
lambda <- setNames(rep(-Inf, switch_t), as.character(0:(switch_t - 1)))
set.seed(seed)
for (t in names(hazard_target)) {
  idx <- which(!long$dropped & long$time == as.integer(t))
  f <- function(a) mean(pnorm(a + eta[idx])) - hazard_target[t]
  lambda[t] <- uniroot(f, interval = c(-10, 10), extendInt = 'yes')$root
  drops <- runif(length(idx)) < pnorm(lambda[t] + eta[idx])
  ids <- unique(long$l2id[idx[drops]])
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

# achieved hazards versus targets
achieved <- sapply(names(hazard_target), function(t) mean(long$m[long$time == as.integer(t)], na.rm = TRUE))
print(round(rbind(target = hazard_target, achieved = achieved), 3))
cat('Cumulative dropout by TIME = 19:', round(mean(is.na(long$y[long$time == 19])), 3), '\n')

out <- long[, c('l2id', 'time', 'y', 'x', 'group')]
out$y <- round(out$y, 9)
out$x <- round(out$x, 9)
write.csv(out, outfile, row.names = FALSE, quote = FALSE)

# confirm the match when the repository's copy is in ../data
ref <- file.path('..', 'data', outfile)
if (file.exists(ref)) cat('Identical to', ref, ':', identical(readLines(ref), readLines(outfile)), '\n')
