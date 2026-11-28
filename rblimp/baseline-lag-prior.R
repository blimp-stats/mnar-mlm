#------------------------------------------------------------------------------#
# LOAD R PACKAGES ----
#------------------------------------------------------------------------------#

options (scipen = 999)

# load packages
library(rblimp)

#------------------------------------------------------------------------------#
# READ DATA ----
#------------------------------------------------------------------------------#

# github url for raw data
filepath1 <- 'https://raw.githubusercontent.com/blimp-stats/mnar-mlm/main/data/growth-intermittent.csv'

# create data frame from github data
growth_intermittent <- read.csv(filepath1)

#------------------------------------------------------------------------------#
# BASELINE LAG PRIOR: GROWTH INTERMITTENT MODEL 5 ----
#------------------------------------------------------------------------------#

# DEFAULT PRIOR (identical to growth intermittent Model 5) ----
model_default <- rblimp(
  data = growth_intermittent,
  clusterid = 'l2id',
  timeid = 'time',
  dropout = 'm = y (missing)',
  latent = 'l2id = alpha beta',
  ordinal = 'group',
  fixed = 'group time',
  model = '
    level2:
    alpha ~ intercept@g0a group@g1a;
    beta ~ intercept@g0b group@g1b;
    alpha ~~ beta;
    level1:
    y ~ intercept@alpha time@beta;
    missingness:
    ylag = y.lag;
    m ~ intercept group y ylag | intercept;
    { t in 1:4 } : m ~ (time == [t]) (time == [t])*group;',
  simple = 'time | group',
  parameters = '
    diff = (((g0a+g1a)  + 4*(g0b+g1b)) - (g0a + 4*g0b));
    d_diff = diff / sqrt(y.totalvar + alpha.totalvar);',
  seed = 90291,
  burn = 25000,
  iter = 25000)

# print output
output(model_default)

# OPTION 1: REMOVE THE LAG (lag set to 0 at baseline, analogous to the classic SEM) ----
model_remove <- rblimp(
  data = growth_intermittent,
  clusterid = 'l2id',
  timeid = 'time',
  dropout = 'm = y (missing)',
  latent = 'l2id = alpha beta',
  ordinal = 'group',
  fixed = 'group time',
  model = '
    level2:
    alpha ~ intercept@g0a group@g1a;
    beta ~ intercept@g0b group@g1b;
    alpha ~~ beta;
    level1:
    y ~ intercept@alpha time@beta;
    missingness:
    ylag = ifelse(time == 0, 0, y.lag);
    m ~ intercept group y ylag | intercept;
    { t in 1:4 } : m ~ (time == [t]) (time == [t])*group;',
  simple = 'time | group',
  parameters = '
    diff = (((g0a+g1a)  + 4*(g0b+g1b)) - (g0a + 4*g0b));
    d_diff = diff / sqrt(y.totalvar + alpha.totalvar);',
  seed = 90291,
  burn = 25000,
  iter = 25000)

# print output
output(model_remove)

# OPTION 2: PROJECT THE TRAJECTORY (pre-baseline score drawn around alpha - beta) ----
model_project <- rblimp(
  data = growth_intermittent,
  clusterid = 'l2id',
  timeid = 'time',
  dropout = 'm = y (missing)',
  latent = 'l2id = alpha beta y_tminus1',
  ordinal = 'group',
  fixed = 'group time',
  model = '
    level2:
    alpha ~ intercept@g0a group@g1a;
    beta ~ intercept@g0b group@g1b;
    alpha ~~ beta;
    level1:
    y ~ intercept@alpha time@beta;
    y@resvar;
    missingness:
    y_tminus1 ~ intercept@alpha beta@-1;
    y_tminus1@resvar;
    ylag = ifelse(time == 0, y_tminus1, y.lag);
    m ~ intercept group y ylag | intercept;
    { t in 1:4 } : m ~ (time == [t]) (time == [t])*group;',
  simple = 'time | group',
  parameters = '
    diff = (((g0a+g1a)  + 4*(g0b+g1b)) - (g0a + 4*g0b));
    d_diff = diff / sqrt(y.totalvar + alpha.totalvar);',
  seed = 90291,
  burn = 25000,
  iter = 25000)

# print output
output(model_project)

# OPTION 3: STEADY STATE (pre-baseline score drawn around alpha) ----
model_steady <- rblimp(
  data = growth_intermittent,
  clusterid = 'l2id',
  timeid = 'time',
  dropout = 'm = y (missing)',
  latent = 'l2id = alpha beta y_tminus1',
  ordinal = 'group',
  fixed = 'group time',
  model = '
    level2:
    alpha ~ intercept@g0a group@g1a;
    beta ~ intercept@g0b group@g1b;
    alpha ~~ beta;
    level1:
    y ~ intercept@alpha time@beta;
    y@resvar;
    missingness:
    y_tminus1 ~ intercept@alpha;
    y_tminus1@resvar;
    ylag = ifelse(time == 0, y_tminus1, y.lag);
    m ~ intercept group y ylag | intercept;
    { t in 1:4 } : m ~ (time == [t]) (time == [t])*group;',
  simple = 'time | group',
  parameters = '
    diff = (((g0a+g1a)  + 4*(g0b+g1b)) - (g0a + 4*g0b));
    d_diff = diff / sqrt(y.totalvar + alpha.totalvar);',
  seed = 90291,
  burn = 25000,
  iter = 25000)

# print output
output(model_steady)

#------------------------------------------------------------------------------#
# COMPARE FOCAL MODEL ESTIMATES ----
#------------------------------------------------------------------------------#

rows <- c('alpha ~ Intercept', 'beta ~ Intercept', 'alpha ~ group', 'beta ~ group',
          'alpha residual variance', 'beta residual variance', 'Cor( alpha, beta )',
          'y residual variance', 'Parameter: diff', 'Parameter: d_diff')
round(cbind(default = model_default@estimates[rows, 'Estimate'],
            remove = model_remove@estimates[rows, 'Estimate'],
            project = model_project@estimates[rows, 'Estimate'],
            steady = model_steady@estimates[rows, 'Estimate']), 3)
