#------------------------------------------------------------------------------#
# LOAD R PACKAGES ----
#------------------------------------------------------------------------------#

options (scipen = 999)

# load packages
library(ggplot2)
library(patchwork)
library(rblimp)

#------------------------------------------------------------------------------#
# READ DATA ----
#------------------------------------------------------------------------------#

# github url for raw data
filepath <- 'https://raw.githubusercontent.com/blimp-stats/mnar-mlm/main/data/intensive-dropout.csv'

# create data frame from github data
intensive_dropout <- read.csv(filepath)



# probability_plot() requires rblimp 1.2.7 or later; until it is on CRAN, install from GitHub
# remotes::install_github('blimp-stats/rblimp')

# plotting functions
source('https://raw.githubusercontent.com/blimp-stats/blimp-book/main/misc/functions.R')

#------------------------------------------------------------------------------#
# CMAR ----
#------------------------------------------------------------------------------#

# MODEL 1: CMAR ----
model1 <- rblimp(
  data = intensive_dropout,
  clusterid = 'l2id', 
  timeid = 'time',
  dropout = 'm = y (monotone)',   # restricts the CMAR analysis to the same rows as the MNAR models
  latent = 'l2id = alpha beta omega',
  ordinal = 'group',
  fixed = 'group time',
  center = 'groupmean = x',
  model = '
    level2:
    alpha ~ intercept@g0a group@g1a;
    beta ~ intercept@g0b group@g1b;
    omega ~ intercept@g0o;
    alpha beta omega ~~ alpha beta omega;
    level1:
    y ~ intercept@alpha x@beta;
    var(y) ~ intercept@omega;',
  simple = 'x | group',
  parameters = '
    diff = g1a; 
    d_diff = diff / sqrt(alpha.totalvar);',
  seed = 90291,
  burn = 25000,
  iter = 25000)

# print output
output(model1)
simple_plot(y ~ x | group, model1)

#------------------------------------------------------------------------------#
# TIME-RELATED CHANGES (INTENSIVE MEASUREMENTS) ----
#------------------------------------------------------------------------------#

# MISSINGNESS PROBS: Linear Time ----
time_linear <- rblimp(
  data = intensive_dropout,
  clusterid = 'l2id', 
  timeid = 'time',
  dropout = 'm = y (monotone)',
  latent = 'l2id = alpha beta omega',
  ordinal = 'group',
  fixed = 'time group',
  center = 'groupmean = x',
  model = '
    level2:
    alpha ~ intercept@g0a group@g1a;
    beta ~ intercept@g0b group@g1b;
    omega ~ intercept@g0o;
    alpha beta omega ~~ alpha beta omega;
    level1:
    y ~ intercept@alpha x@beta;
    var(y) ~ intercept@omega;
    missingness:
    t_d = 7;
    d = ifelse(time < t_d, 0, 1);
    m ~ intercept@-3 d d*group d*(time - t_d) d*(time - t_d)*group | intercept@0;',
  seed = 90291,
  burn = 25000,
  iter = 25000,
  nimps = 20)   # saved imputations for probability_plot()

# print output
output(time_linear)

# MISSINGNESS PROBS: Quadratic Time ----
time_quadratic <- rblimp(
  data = intensive_dropout,
  clusterid = 'l2id', 
  timeid = 'time',
  dropout = 'm = y (monotone)',
  latent = 'l2id = alpha beta omega',
  ordinal = 'group',
  fixed = 'time group',
  center = 'groupmean = x',
  model = '
    level2:
    alpha ~ intercept@g0a group@g1a;
    beta ~ intercept@g0b group@g1b;
    omega ~ intercept@g0o;
    alpha beta omega ~~ alpha beta omega;
    level1:
    y ~ intercept@alpha x@beta;
    var(y) ~ intercept@omega;
    missingness:
    t_d = 7;
    d = ifelse(time < t_d, 0, 1);
    m ~ intercept@-3 d d*group d*(time - t_d) d*(time - t_d)^2 d*(time - t_d)*group d*(time - t_d)^2*group | intercept@0;',
  seed = 90291,
  burn = 25000,
  iter = 25000,
  nimps = 20)   # saved imputations for probability_plot()

# print output
output(time_quadratic)

# MISSINGNESS PROBS: Dummy-Coded Time ----
time_dummy <- rblimp(
  data = intensive_dropout,
  clusterid = 'l2id', 
  timeid = 'time',
  dropout = 'm = y (monotone)',
  latent = 'l2id = alpha beta omega',
  ordinal = 'group',
  fixed = 'time group',
  center = 'groupmean = x',
  model = '
    level2:
    alpha ~ intercept@g0a group@g1a;
    beta ~ intercept@g0b group@g1b;
    omega ~ intercept@g0o;
    alpha beta omega ~~ alpha beta omega;
    level1:
    y ~ intercept@alpha x@beta;
    var(y) ~ intercept@omega;
    missingness:
    t_d = 7;
    d = ifelse(time < t_d, 0, 1);
    m ~ intercept@-3 | intercept@0;
    { t in 1:19 } : m ~ d*(time == [t]) d*(time == [t])*group;',
  seed = 90291,
  burn = 25000,
  iter = 25000,
  nimps = 20)   # saved imputations for probability_plot()

# print output
output(time_dummy)

#------------------------------------------------------------------------------#
# PLOT MISSINGNESS PROBABILITIES (INTENSIVE) ----
#------------------------------------------------------------------------------#

ymax <- .15
ymin <- 0

# plot observed probabilities (raw proportions of m; any model with time as a predictor of m gives the same plot)
plot_pmiss_obs <- probability_plot(m ~ time | group, time_linear, observed = "only") +
    labs(title = "Observed Probabilities") + ylim(ymin,ymax)

# plot predicted probabilities (lines) and observed rates (markers) from linear model
plot_pmiss_linear <- probability_plot(m ~ time | group, time_linear, observed = TRUE) +
    labs(title = "Linear Time") + ylim(ymin,ymax)

# plot predicted probabilities (lines) and observed rates (markers) from quadratic model
plot_pmiss_quadratic <- probability_plot(m ~ time | group, time_quadratic, observed = TRUE) +
    labs(title = "Quadratic Time") + ylim(ymin,ymax)

# plot predicted probabilities (lines) and observed rates (markers) from dummy-coded model
plot_pmiss_dummy <- probability_plot(m ~ time | group, time_dummy, observed = TRUE) +
    labs(title = "Dummy-Coded Time") + ylim(ymin,ymax)

# combine plots with patchwork
plot_pmiss <- (plot_pmiss_obs | plot_pmiss_linear) / (plot_pmiss_quadratic | plot_pmiss_dummy)
plot_pmiss

# compute average individual probabilities by time and group
pmiss_obs <- aggregate(m ~ time + group, data = time_linear@average_imp, mean)
pmiss_linear <- aggregate(m.1.probability ~ time + group, data = time_linear@average_imp, mean)
pmiss_quadratic <- aggregate(m.1.probability ~ time + group, data = time_quadratic@average_imp, mean)
pmiss_dummy <- aggregate(m.1.probability ~ time + group, data = time_dummy@average_imp, mean)

# compute rmse of predicted vs. observed probabilities
rmse_pmiss_linear <- sqrt(mean((pmiss_linear$m.1.probability - pmiss_obs$m)^2))
rmse_pmiss_quadratic <- sqrt(mean((pmiss_quadratic$m.1.probability - pmiss_obs$m)^2))
rmse_pmiss_dummy <- sqrt(mean((pmiss_dummy$m.1.probability - pmiss_obs$m)^2))

# probability summary table
miss_fit <- data.frame(
  RMSE   = round(c(rmse_pmiss_linear, rmse_pmiss_quadratic, rmse_pmiss_dummy), 3),
  Min    = round(c(
    min(pmiss_linear$m.1.probability   - pmiss_obs$m),
    min(pmiss_quadratic$m.1.probability  - pmiss_obs$m),
    min(pmiss_dummy$m.1.probability   - pmiss_obs$m)), 3),
  Median = round(c(
    median(pmiss_linear$m.1.probability   - pmiss_obs$m),
    median(pmiss_quadratic$m.1.probability  - pmiss_obs$m),
    median(pmiss_dummy$m.1.probability   - pmiss_obs$m)), 3),
  Mean   = round(c(
    mean(pmiss_linear$m.1.probability   - pmiss_obs$m),
    mean(pmiss_quadratic$m.1.probability  - pmiss_obs$m),
    mean(pmiss_dummy$m.1.probability   - pmiss_obs$m)), 3),
  Max    = round(c(
    max(pmiss_linear$m.1.probability   - pmiss_obs$m),
    max(pmiss_quadratic$m.1.probability  - pmiss_obs$m),
    max(pmiss_dummy$m.1.probability   - pmiss_obs$m)), 3),
  row.names = c("Linear", "Quadratic", "Dummy")
)
miss_fit

#------------------------------------------------------------------------------#
# SHARED PARAMETER ----
#------------------------------------------------------------------------------#

# MODEL 2: Shared Parameter Model ----
model2 <- rblimp(
  data = intensive_dropout,
  clusterid = 'l2id',
  timeid = 'time',
  dropout = 'm = y (monotone)',
  latent = 'l2id = alpha beta omega',
  ordinal = 'group',
  fixed = 'group time',
  center = 'groupmean = x',
  model = '
    level2:
    alpha ~ intercept@g0a group@g1a;
    beta ~ intercept@g0b group@g1b;
    omega ~ intercept@g0o;
    alpha beta omega ~~ alpha beta omega;
    level1:
    y ~ intercept@alpha x@beta;
    var(y) ~ intercept@omega;
    missingness:
    d = ifelse(time < 7, 0, 1);
    m ~ intercept@-3 alpha*d omega*d | intercept@0;
    { t in 1:19 } : m ~ (time == [t])*d (time == [t])*group*d;',
  simple = 'x | group',
  parameters = '
    diff = g1a; 
    d_diff = diff / sqrt(alpha.totalvar);',
  seed = 90291,
  burn = 100000,
  iter = 100000,
  nimps = 20)   # saved imputations for probability_plot()

# print output
output(model2)
simple_plot(y ~ x | group, model2)
probability_plot(m ~ alpha | d, model2, observed = TRUE)
probability_plot(m ~ omega | d, model2, observed = TRUE)

# MODEL 3: Quadratic Shared Parameter Model ----
model3 <- rblimp(
  data = intensive_dropout,
  clusterid = 'l2id',
  timeid = 'time',
  dropout = 'm = y (monotone)',
  latent = 'l2id = alpha beta omega',
  ordinal = 'group',
  fixed = 'group time',
  center = 'groupmean = x',
  model = '
    level2:
    alpha ~ intercept@g0a group@g1a;
    beta ~ intercept@g0b group@g1b;
    omega ~ intercept@g0o;
    alpha beta omega ~~ alpha beta omega;
    level1:
    y ~ intercept@alpha x@beta;
    var(y) ~ intercept@omega;
    missingness:
    d = ifelse(time < 7, 0, 1);
    m ~ intercept@-3 alpha*d alpha^2*d omega*d omega^2*d | intercept@0;
    { t in 1:19 } : m ~ (time == [t])*d (time == [t])*group*d;',
  simple = 'x | group',
  parameters = '
    diff = g1a; 
    d_diff = diff / sqrt(alpha.totalvar);',
  seed = 90291,
  burn = 200000,
  iter = 200000,
  nimps = 20)   # saved imputations for probability_plot()

# print output
output(model3)
simple_plot(y ~ x | group, model3)
probability_plot(m ~ alpha | d, model3, observed = TRUE)
probability_plot(m ~ omega | d, model3, observed = TRUE)

# MODEL 4: Residual Shared Parameter Model ----
model4 <- rblimp(
  data = intensive_dropout,
  clusterid = 'l2id',
  timeid = 'time',
  dropout = 'm = y (monotone)',
  latent = 'l2id = alpha beta omega',
  ordinal = 'group',
  fixed = 'group time',
  center = 'groupmean = x',
  model = '
    level2:
    alpha ~ intercept@g0a group@g1a;
    beta ~ intercept@g0b group@g1b;
    omega ~ intercept@g0o;
    alpha beta omega ~~ alpha beta omega;
    level1:
    y ~ intercept@alpha x@beta;
    var(y) ~ intercept@omega;
    missingness:
    d = ifelse(time < 7, 0, 1);
    alpha_res = alpha - (g0a + g1a*group);
    m ~ intercept@-3 d*alpha_res d*omega | intercept@0;
    { t in 1:19 } : m ~ d*(time == [t]) d*(time == [t])*group;',
  simple = 'x | group',
  parameters = '
    diff = g1a; 
    d_diff = diff / sqrt(alpha.totalvar);',
  seed = 90291,
  burn = 25000,
  iter = 25000,
  nimps = 20)   # saved imputations for probability_plot()

# print output
output(model4)
simple_plot(y ~ x | group, model4)
probability_plot(m ~ alpha_res | d, model4, observed = TRUE)
probability_plot(m ~ omega | d, model4, observed = TRUE)

# MODEL 5: Shared Parameter Model With Covariate Latent Means ----
model5 <- rblimp(
  data = intensive_dropout,
  clusterid = 'l2id',
  timeid = 'time',
  dropout = 'm = y (monotone)',
  latent = 'l2id = alpha beta omega',
  ordinal = 'group',
  fixed = 'group time',
  center = 'groupmean = x',
  model = '
    level2:
    alpha ~ intercept@g0a group@g1a;
    beta ~ intercept@g0b group@g1b;
    omega ~ intercept@g0o;
    alpha beta omega ~~ alpha beta omega;
    level1:
    y ~ intercept@alpha x@beta;
    var(y) ~ intercept@omega;
    missingness:
    d = ifelse(time < 7, 0, 1);
    m ~ intercept@-3 d*alpha d*omega d*x.mean | intercept@0;
    { t in 1:19 } : m ~ d*(time == [t]) d*(time == [t])*group;',
  simple = 'x | group',
  parameters = '
    diff = g1a; 
    d_diff = diff / sqrt(alpha.totalvar);',
  seed = 90291,
  burn = 175000,
  iter = 175000,
  nimps = 20)   # saved imputations for probability_plot()

# print output
output(model5)
simple_plot(y ~ x | group, model5)
probability_plot(m ~ alpha | d, model5, observed = TRUE)
probability_plot(m ~ omega | d, model5, observed = TRUE)

#------------------------------------------------------------------------------#
# DIGGLE-KENWARD MODEL ----
#------------------------------------------------------------------------------#

# MODEL 6: Diggle-Kenward Selection Model ----
model6 <- rblimp(
  data = intensive_dropout,
  clusterid = 'l2id',
  timeid = 'time',
  dropout = 'm = y (monotone)',
  latent = 'l2id = alpha beta omega',
  ordinal = 'group',
  fixed = 'group time',
  center = 'groupmean = x',
  model = '
    level2:
    alpha ~ intercept@g0a group@g1a;
    beta ~ intercept@g0b group@g1b;
    omega ~ intercept@g0o;
    alpha beta omega ~~ alpha beta omega;
    level1:
    y ~ intercept@alpha x@beta;
    var(y) ~ intercept@omega;
    missingness:
    d = ifelse(time < 7, 0, 1);
    ylag = y.lag;
    m ~ intercept@-3 y*d ylag*d | intercept@0;
    { t in 1:19 } : m ~ (time == [t])*d (time == [t])*group*d;',
  simple = 'x | group',
  parameters = '
    diff = g1a; 
    d_diff = diff / sqrt(alpha.totalvar);',
  seed = 90291,
  burn = 25000,
  iter = 25000,
  nimps = 20)   # saved imputations for probability_plot()

# print output
output(model6)
simple_plot(y ~ x | group, model6)
probability_plot(m ~ y | d, model6, observed = TRUE)
probability_plot(m ~ ylag | d, model6, observed = TRUE)

# MODEL 7: Quadratic Diggle-Kenward Model ----
model7 <- rblimp(
  data = intensive_dropout,
  clusterid = 'l2id',
  timeid = 'time',
  dropout = 'm = y (monotone)',
  latent = 'l2id = alpha beta omega',
  ordinal = 'group',
  fixed = 'group time',
  center = 'groupmean = x',
  model = '
    level2:
    alpha ~ intercept@g0a group@g1a;
    beta ~ intercept@g0b group@g1b;
    omega ~ intercept@g0o;
    alpha beta omega ~~ alpha beta omega;
    level1:
    y ~ intercept@alpha x@beta;
    var(y) ~ intercept@omega;
    missingness:
    d = ifelse(time < 7, 0, 1);
    ylag = y.lag;
    m ~ intercept@-3 y*d y^2*d ylag*d | intercept@0;
    { t in 1:19 } : m ~ (time == [t])*d (time == [t])*group*d;',
  simple = 'x | group',
  parameters = '
    diff = g1a; 
    d_diff = diff / sqrt(alpha.totalvar);',
  seed = 90291,
  burn = 25000,
  iter = 25000,
  nimps = 20)   # saved imputations for probability_plot()

# print output
output(model7)
simple_plot(y ~ x | group, model7)
probability_plot(m ~ y | d, model7, observed = TRUE)
probability_plot(m ~ ylag | d, model7, observed = TRUE)

# MODEL 8: Residual Diggle-Kenward Model ----
model8 <- rblimp(
  data = intensive_dropout,
  clusterid = 'l2id',
  timeid = 'time',
  dropout = 'm = y (monotone)',
  latent = 'l2id = alpha beta omega',
  ordinal = 'group',
  fixed = 'group time',
  center = 'groupmean = x',
  model = '
    level2:
    alpha ~ intercept@g0a group@g1a;
    beta ~ intercept@g0b group@g1b;
    omega ~ intercept@g0o;
    alpha beta omega ~~ alpha beta omega;
    level1:
    y ~ intercept@alpha x@beta;
    var(y) ~ intercept@omega;
    missingness:
    d = ifelse(time < 7, 0, 1);
    yc = y - alpha;
    ylagc = y.lag - alpha;
    m ~ intercept@-3 yc*d ylagc*d | intercept@0;
    { t in 1:19 } : m ~ (time == [t])*d (time == [t])*group*d;',
  simple = 'x | group',
  parameters = '
    diff = g1a; 
    d_diff = diff / sqrt(alpha.totalvar);',
  seed = 90291,
  burn = 200000,
  iter = 200000,
  nimps = 20)   # saved imputations for probability_plot()

# print output
output(model8)
simple_plot(y ~ x | group, model8)
probability_plot(m ~ yc | d, model8, observed = TRUE)
probability_plot(m ~ ylagc | d, model8, observed = TRUE)

# MODEL 9: Diggle-Kenward Model With Covariate and its Lag ----
model9 <- rblimp(
  data = intensive_dropout,
  clusterid = 'l2id',
  timeid = 'time',
  dropout = 'm = y (monotone)',
  latent = 'l2id = alpha beta omega xmeans',
  ordinal = 'group',
  fixed = 'group time',
  model = '
    level2:
    xmeans ~ intercept;
    alpha ~ intercept@g0a group@g1a;
    beta ~ intercept@g0b group@g1b;
    omega ~ intercept@g0o;
    alpha beta omega ~~ alpha beta omega;
    level1:
    xcent = (x - xmeans);
    x ~ intercept@xmeans;
    y ~ intercept@alpha xcent@beta;
    var(y) ~ intercept@omega;
    missingness:
    d = ifelse(time < 7, 0, 1);
    ylag = y.lag;
    xlag = x.lag;
    m ~ intercept@-3 y*d ylag*d x*d xlag*d | intercept@0;
    { t in 1:19 } : m ~ (time == [t])*d (time == [t])*group*d;',
  simple = 'xcent | group',
  parameters = '
    diff = g1a; 
    d_diff = diff / sqrt(alpha.totalvar);',
  seed = 90291,
  burn = 25000,
  iter = 25000,
  nimps = 20)   # saved imputations for probability_plot()

# print output
output(model9)
simple_plot(y ~ xcent | group, model9)
probability_plot(m ~ y | d, model9, observed = TRUE)
probability_plot(m ~ ylag | d, model9, observed = TRUE)
probability_plot(m ~ x | d, model9, observed = TRUE)
probability_plot(m ~ xlag | d, model9, observed = TRUE)

#------------------------------------------------------------------------------#
# DISAGGREGATED MODEL ----
#------------------------------------------------------------------------------#

# MODEL 10: Disaggregated Model ----
model10 <- rblimp(
  data = intensive_dropout,
  clusterid = 'l2id',
  timeid = 'time',
  dropout = 'm = y (monotone)',
  latent = 'l2id = alpha beta omega',
  ordinal = 'group',
  fixed = 'group time',
  center = 'groupmean = x',
  model = '
    level2:
    alpha ~ intercept@g0a group@g1a;
    beta ~ intercept@g0b group@g1b;
    omega ~ intercept@g0o;
    alpha beta omega ~~ alpha beta omega;
    level1:
    y ~ intercept@alpha x@beta;
    var(y) ~ intercept@omega;
    missingness:
    d = ifelse(time < 7, 0, 1);
    yc = y - alpha;
    ylagc = y.lag - alpha;
    m ~ intercept@-3 yc*d ylagc*d alpha*d omega*d | intercept@0;
    { t in 1:19 } : m ~ (time == [t])*d (time == [t])*group*d;',
  simple = 'x | group',
  parameters = '
    diff = g1a; 
    d_diff = diff / sqrt(alpha.totalvar);',
  seed = 90291,
  burn = 200000,
  iter = 200000,
  nimps = 20)   # saved imputations for probability_plot()

# print output
output(model10)
simple_plot(y ~ x | group, model10)
probability_plot(m ~ yc | d, model10, observed = TRUE)
probability_plot(m ~ ylagc | d, model10, observed = TRUE)
probability_plot(m ~ alpha | d, model10, observed = TRUE)
probability_plot(m ~ omega | d, model10, observed = TRUE)

#------------------------------------------------------------------------------#
# EXTRACT ESTIMATES ----
#------------------------------------------------------------------------------#

# function to extract key estimates
extract_intensive_params <- function(object, method) {
  
  tab <- object@estimates
  
  rows <- c(
    "alpha ~ Intercept",
    "beta ~ Intercept",
    "alpha ~ group",
    "beta ~ group",
    "alpha residual variance",
    "beta residual variance",
    "Cor( alpha, beta )",
    "y Variance Q50%",
    "omega ~ Intercept",
    "omega residual variance",
    "Cor( alpha, omega )",
    "Cor( beta, omega )",
    "Parameter: diff",
    "Parameter: d_diff",
    "m R2: Coefficients"
  )
  
  res <- do.call(rbind, lapply(rows, function(r) {
    if (r %in% rownames(tab)) {
      round(tab[r, c("Estimate", "StdDev"), drop = FALSE], 2)
    } else {
      data.frame(Estimate = NA_real_, StdDev = NA_real_, row.names = r)
    }
  }))
  
  rownames(res) <- c(
    "Icept (G = 0)",
    "Slope (G = 0)",
    "Icept Diff.",
    "Slope Diff.",
    "Var(Icept)",
    "Var(Slope)",
    "Cor(Icept, Slope)",
    "Var(Residual)",
    "Icept Log-Var",
    "Var(Log-Var)",
    "Cor(Icept, Log-Var)",
    "Cor(Log-Var, Slope)",
    "Mean Diff.",
    "Std. Diff.",
    "Pseudo-Rsq"
  )
  
  colnames(res) <- c(
    paste0("Est_", method),
    paste0("SE_", method)
  )
  
  res
}

# main summary table ----
table_summary <- cbind(
  extract_intensive_params(model1, "Mod1"),
  extract_intensive_params(model2, "Mod2"),
  extract_intensive_params(model3, "Mod3"),
  extract_intensive_params(model4, "Mod4"),
  extract_intensive_params(model5, "Mod5"),
  extract_intensive_params(model6, "Mod6"),
  extract_intensive_params(model7, "Mod7"),
  extract_intensive_params(model8, "Mod8"),
  extract_intensive_params(model9, "Mod9"),
  extract_intensive_params(model10, "Mod10")
)
table_summary

# mean difference table ----

# extract rows
mean_row <- table_summary["Mean Diff.", ]
std_row  <- table_summary["Std. Diff.", ]

# method names
methods_short <- paste0("Mod", 1:10)
methods_long  <- paste0("Model ", 1:10)

# build table
table_diff <- do.call(rbind, lapply(seq_along(methods_short), function(i) {
  m <- methods_short[i]
  
  c(
    Mean_Diff     = as.numeric(unlist(mean_row[paste0("Est_", m)])),
    SE_Mean_Diff  = as.numeric(unlist(mean_row[paste0("SE_",  m)])),
    Std_Mean_Diff = as.numeric(unlist(std_row[paste0("Est_",  m)])),
    SE_Std_Mean   = as.numeric(unlist(std_row[paste0("SE_",   m)]))
  )
}))

rownames(table_diff) <- methods_long
table_diff <- as.data.frame(table_diff)
table_diff

# changes in SE units ----

est_cmar <- table_summary[, 1]
se_cmar  <- table_summary[, 2]

compare_methods <- c("Mod2", "Mod3", "Mod5", "Mod6", "Mod7", "Mod8")

table_change <- sapply(compare_methods, function(m) {
  round((table_summary[, paste0("Est_", m)] - est_cmar) / se_cmar, 2)
})
table_change <- as.data.frame(table_change)
rownames(table_change) <- rownames(table_summary)
table_change

# diagnostics table ----

# function to extract convergence diagnostics
extract_convergence <- function(object, method) {
  
  neff <- object@estimates[, "N_Eff"]
  neff <- neff[is.finite(neff)]
  
  psr_row <- as.numeric(object@psr[20, ])
  psr_row <- psr_row[is.finite(psr_row)]
  
  data.frame(
    Min_Neff = round(min(neff),    3),
    Max_Neff = round(max(neff),    3),
    Min_PSR  = round(min(psr_row), 3),
    Max_PSR  = round(max(psr_row), 3),
    row.names = method
  )
}

# build table
table_diag <- rbind(
  extract_convergence(model1, "Model 1"),
  extract_convergence(model2, "Model 2"),
  extract_convergence(model3, "Model 3"),
  extract_convergence(model4, "Model 4"),
  extract_convergence(model5, "Model 5"),
  extract_convergence(model6, "Model 6"),
  extract_convergence(model7, "Model 7"),
  extract_convergence(model8, "Model 8"),
  extract_convergence(model9, "Model 9"),
  extract_convergence(model10, "Model 10") 
)

# add number of iterations
table_diag$Iterations <- c(
  nrow(model1@iterations),
  nrow(model2@iterations),
  nrow(model3@iterations),
  nrow(model4@iterations),
  nrow(model5@iterations),
  nrow(model6@iterations),
  nrow(model7@iterations),
  nrow(model8@iterations),
  nrow(model9@iterations),
  nrow(model10@iterations)
)
table_diag


