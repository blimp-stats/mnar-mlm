# Data Generation Scripts

These R scripts generate the four example data sets in `data/`. Each script reproduces its data file exactly. The scripts need R and the `mvtnorm` package.

| Script | Data file | Persons | Occasions | Missing data pattern |
|---|---|---|---|---|
| `growth-dropout.R` | `growth-dropout.csv` | 500 | 5 (*TIME* = 0 to 4) | Dropout after baseline |
| `growth-intermittent.R` | `growth-intermittent.csv` | 500 | 5 (*TIME* = 0 to 4) | Intermittent, all occasions |
| `intensive-dropout.R` | `intensive-dropout.csv` | 125 | 20 (*TIME* = 0 to 19) | Dropout after *TIME* = 6 |
| `intensive-intermittent.R` | `intensive-intermittent.csv` | 125 | 20 (*TIME* = 0 to 19) | Intermittent, all occasions |

## Running a Script

Run a script in R. It writes its data file to the working directory, replacing any file with the same name, and prints the missingness coefficients and the achieved missingness rates next to their targets. To have the script also confirm that its output is identical to the repository's copy, set the working directory to the `datagen/` folder of a clone of the repository, so that `../data` holds the published files.

```r
install.packages('mvtnorm')
setwd('path/to/mnar-mlm/datagen')
source('growth-dropout.R')
```

The files were generated with R 4.3.3 and mvtnorm 1.2.4, using R's default random number settings (Mersenne-Twister, Inversion, Rejection). Other versions are expected to give the same files, but exact reproduction is guaranteed only for these.

## How the Data Were Generated

Each script header gives the focal model and the missingness model with every parameter value. In brief:

- **Focal models.** The growth data follow a linear growth model where a binary *GROUP* variable predicts the random slope. The intensive data follow a location-scale model with a random intercept, a random slope for a time-varying covariate *X*, and a random log residual variance. *GROUP* predicts the intercept and slope. Each pair of data sets (dropout and intermittent) shares the same complete data. Only the missingness differs.
- **Missingness models.** Missingness follows a probit model. The latent response is the sum of occasion-specific intercepts, the predictors, and a standard normal residual, and a value is missing when the latent response exceeds 0. The predictors are *GROUP*, the random effect residuals, and the current and lagged outcomes. The growth scripts detrend the outcomes around each person's trajectory, and the intensive scripts center them at each person's latent mean. The current outcome is the unseen score whenever it is missing, so the mechanism is MNAR. The intermittent scripts add a person-level random intercept. In the dropout scripts, a switch turns the predictors off on the occasions before dropout can occur. In the intensive data, *Y* and *X* are missing together.
- **Strength of the MNAR signal.** The missingness coefficients are not set directly. The scripts scale them so the person-level predictors and the occasion-level predictors each contribute a target variance to the latent response. In the intermittent scripts, the latent response has an intraclass correlation of .35, and each set of predictors explains half of its level's variance. The weights within each set (for example, .40 for the current outcome and .10 for its lag) are relative weights. A predictor's own share differs from its weight when the predictors are correlated.
- **Missingness rates.** The occasion intercepts are calibrated to target rates. These are dropout hazards in the dropout scripts and per-occasion rates in the intermittent scripts. The achieved rates in a single sample differ somewhat from the targets.

| Data set | Rows missing | Persons with any missing data |
|---|---|---|
| Growth, dropout | 28.0% | 52.6% |
| Growth, intermittent | 14.8% | 45.6% |
| Intensive, dropout | 22.3% | 54.4% |
| Intensive, intermittent | 14.3% | 68.0% |

In the intensive data, *X* is centered at each person's mean over all 20 complete occasions when *Y* is generated. The released *X* has missing values, so centering it gives a slightly different covariate.
