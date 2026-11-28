#------------------------------------------------------------------------------#
# IRT MISSINGNESS MODELS (CURSIO ET AL., 2019) ----
#------------------------------------------------------------------------------#
#
# This script fits two dummy-coded missingness models and their IRT
# equivalents to the intensive longitudinal data with intermittent missingness
# (N = 125, T = 20). Only the missingness model is specified, and there is no
# focal model. Group effects are omitted so that each dummy-coded model is
# fully equivalent to its IRT counterpart.
#
# Model A: dummy-coded missingness model with a random intercept (MLM form)
# Model B: 1PL IRT model with a standardized latent propensity (IRT form)
#          Model A and Model B are equivalent: the loading equals the random
#          intercept SD, and the item intercepts are the occasion intercepts.
# Model C: dummy-coded missingness model with cross-level interactions between
#          the random intercept and the occasion dummy codes (MLM form)
# Model D: 2PL IRT model with a standardized latent propensity and
#          occasion-specific loadings (IRT form)
#          Model C and Model D are equivalent: the loading at occasion t equals
#          the random intercept SD times one plus the interaction coefficient.
#
# Every model computes the same three sets of quantities in PARAMETERS:
#   lam  = IRT loadings (discriminations); loprior in Models B and D, where
#          the loadings carry the truncated priors
#   nu   = IRT item intercepts (occasion intercepts on the probit scale)
#   p    = model-implied missingness probabilities, phi(nu / sqrt(1 + lam^2))
# The p values do not depend on how the model is parameterized, so they are the
# cleanest check of the equivalence.
#
# To obtain the multiple-group versions described in the paper (metric
# invariance with scalar noninvariance), add group and (time == [t])*group
# to the right-hand side of each m equation.
#

#------------------------------------------------------------------------------#
# LOAD R PACKAGES ----
#------------------------------------------------------------------------------#

options(scipen = 999)

# load packages
library(rblimp)

# local Blimp build (remove before publishing)
set_blimp('/applications/blimp/blimp-nightly')

#------------------------------------------------------------------------------#
# READ DATA ----
#------------------------------------------------------------------------------#

# github url for raw data
filepath <- 'https://raw.githubusercontent.com/blimp-stats/mnar-mlm/main/data/intensive-intermittent.csv'

# create data frame from github data
intensive_intermittent <- read.csv(filepath)

#------------------------------------------------------------------------------#
# MODEL A: DUMMY-CODED MISSINGNESS MODEL (MLM FORM) ----
#------------------------------------------------------------------------------#
#
# A fixed intercept (occasion 0 is the reference), dummy codes for occasions
# 1 to 19, and a random intercept u with a loading of 1 at every occasion. The
# random intercept is written as a latent variable so its variance can be
# labeled. This is the same model as m ~ intercept | intercept with dummy codes.
# PARAMETERS converts the estimates to the 1PL parameterization.
#
model_dummy_1pl <- rblimp(
  data = intensive_intermittent,
  clusterid = 'l2id',
  timeid = 'time',
  dropout = 'm = y (missing)',
  latent = 'l2id = u',
  fixed = 'time',
  model = '
    structural:
    u ~ intercept@0;
    u@tau2;
    measurement:
    m ~ intercept@g0 u@1 | 1@0;
    { t in 1:19 } : m ~ (time == [t])@g[t];',
  parameters = '
    lam = sqrt(tau2);
    nu0 = g0;
    { t in 1:19 } : nu[t] = g0 + g[t];
    p0 = phi(nu0 / sqrt(1 + lam^2));
    { t in 1:19 } : p[t] = phi(nu[t] / sqrt(1 + lam^2));',
  seed = 90291,
  burn = 25000,
  iter = 25000)

# print output
output(model_dummy_1pl)

#------------------------------------------------------------------------------#
# MODEL B: 1PL IRT MODEL (IRT FORM) ----
#------------------------------------------------------------------------------#
#
# A standardized latent propensity theta (mean 0, variance 1) replaces the
# random intercept. A single common loading (discrimination) is estimated, and
# the 20 occasion dummy codes, with no overall intercept, give the item
# intercepts. The default random intercept for m is fixed to 0 because theta is
# the only source of between-person variation. The truncated prior keeps the
# loading positive, which fixes the direction of theta.
#
model_irt_1pl <- rblimp(
  data = intensive_intermittent,
  clusterid = 'l2id',
  timeid = 'time',
  dropout = 'm = y (missing)',
  latent = 'l2id = theta',
  fixed = 'time',
  model = '
    structural:
    theta ~ intercept@0;
    theta@1;
    measurement:
    m ~ 1@0 theta@loprior | 1@0;
    { t in 0:19 } : m ~ (time == [t])@nu[t];',
  parameters = '
    loprior ~ trunc(0, Inf);
    { t in 0:19 } : p[t] = phi(nu[t] / sqrt(1 + loprior^2));',
  seed = 90291,
  burn = 25000,
  iter = 25000)

# print output
output(model_irt_1pl)

#------------------------------------------------------------------------------#
# MODEL C: DUMMY-CODED 2PL MISSINGNESS MODEL (MLM FORM) ----
#------------------------------------------------------------------------------#
#
# Model A plus cross-level interactions between the random intercept u and the
# dummy codes for occasions 1 to 19. The random intercept has a loading of 1 at
# occasion 0 and a loading of 1 + d[t] at occasion t. The truncated normal
# priors keep every implied loading positive. PARAMETERS converts the estimates
# to the 2PL parameterization.
#
model_dummy_2pl <- rblimp(
  data = intensive_intermittent,
  clusterid = 'l2id',
  timeid = 'time',
  dropout = 'm = y (missing)',
  latent = 'l2id = u',
  fixed = 'time',
  model = '
    structural:
    u ~ intercept@0;
    u@tau2;
    measurement:
    m ~ intercept@g0 u@1 | 1@0;
    { t in 1:19 } : m ~ (time == [t])@g[t] (time == [t])*u@d[t];',
  parameters = '
    { t in 1:19 } : d[t] ~ trunc(-1, Inf);
    { t in 1:19 } : d[t] ~ normal(0, 5);
    lam0 = sqrt(tau2);
    { t in 1:19 } : lam[t] = sqrt(tau2)*(1 + d[t]);
    nu0 = g0;
    { t in 1:19 } : nu[t] = g0 + g[t];
    { t in 0:19 } : p[t] = phi(nu[t] / sqrt(1 + lam[t]^2));',
  seed = 90291,
  burn = 25000,
  iter = 25000)

# print output
output(model_dummy_2pl)

#------------------------------------------------------------------------------#
# MODEL D: 2PL IRT MODEL (IRT FORM) ----
#------------------------------------------------------------------------------#
#
# The latent propensity theta is standardized (mean 0, variance 1), and every
# occasion has its own loading (discrimination) and intercept. Each occasion's
# loading is the product of its dummy code and theta. The truncated normal
# priors keep every loading positive, which fixes the direction of theta.
# Model B is nested within this model (all 20 loadings equal).
#
model_irt_2pl <- rblimp(
  data = intensive_intermittent,
  clusterid = 'l2id',
  timeid = 'time',
  dropout = 'm = y (missing)',
  latent = 'l2id = theta',
  fixed = 'time',
  model = '
    structural:
    theta ~ intercept@0;
    theta@1;
    measurement:
    m ~ 1@0 | 1@0;
    { t in 0:19 } : m ~ (time == [t])@nu[t] (time == [t])*theta@loprior[t];',
  parameters = '
    { t in 0:19 } : loprior[t] ~ trunc(0, Inf);
    { t in 0:19 } : loprior[t] ~ normal(0, 5);
    { t in 0:19 } : p[t] = phi(nu[t] / sqrt(1 + loprior[t]^2));',
  seed = 90291,
  burn = 25000,
  iter = 25000)

# print output
output(model_irt_2pl)
