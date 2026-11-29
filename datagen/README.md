# Data Generation Scripts

These R scripts generate the four example data sets in `data/`. Each script reproduces its data file exactly. The scripts need R and the `mvtnorm` package.

| Script | Data file | Persons | Occasions | Missing data pattern |
|---|---|---|---|---|
| `growth-dropout.R` | `growth-dropout.csv` | 500 | 5 (*TIME* = 0 to 4) | Dropout after baseline |
| `growth-intermittent.R` | `growth-intermittent.csv` | 500 | 5 (*TIME* = 0 to 4) | Intermittent, all occasions |
| `intensive-dropout.R` | `intensive-dropout.csv` | 125 | 20 (*TIME* = 0 to 19) | Dropout after *TIME* = 6 |
| `intensive-intermittent.R` | `intensive-intermittent.csv` | 125 | 20 (*TIME* = 0 to 19) | Intermittent, all occasions |

## Running a Script

Save the script and run it in R. It writes its data file to the working directory and prints the achieved missingness rates next to their targets. If the repository's `data/` folder sits one level up (`../data`), the script also checks that its output is identical to the repository's copy.

```r
install.packages('mvtnorm')
source('growth-dropout.R')
```

## How the Data Were Generated

Each script header gives the full population model with every parameter value. In brief:

- **Focal models.** The growth data follow a linear growth model where a binary *GROUP* variable predicts the random slope. The intensive data follow a location-scale model with a random intercept, a random slope for a time-varying covariate *X*, and a random log residual variance. *GROUP* predicts the intercept and slope.
- **Missingness models.** Missingness follows a probit model. The predictors are *GROUP*, the random effect residuals, the current and lagged outcomes, and occasion-specific intercepts. The growth scripts detrend the outcomes around each person's trajectory, and the intensive scripts center them at each person's latent mean. The current outcome is the unseen score whenever it is missing, so the mechanism is MNAR. In the dropout scripts, a switch turns these effects off on the occasions before dropout can occur. In the intensive data, *Y* and *X* are missing together.
- **Strength of the MNAR signal.** The missingness coefficients are not set directly. The scripts solve for the values that give each predictor a target share of the latent response variance. In every script, the person-level predictors explain half of the between-person variance, and the current and lagged outcomes explain half of the within-person variance (.40 and .10).
- **Missingness rates.** The occasion intercepts are calibrated to target rates. These are dropout hazards in the dropout scripts and per-occasion rates in the intermittent scripts. The achieved rates in a single sample differ somewhat from the targets.

| Data set | Rows missing | Persons with any missing data |
|---|---|---|
| Growth, dropout | 29.5% | 54.4% |
| Growth, intermittent | 14.2% | 44.8% |
| Intensive, dropout | 18.3% | 48.8% |
| Intensive, intermittent | 13.9% | 77.6% |

The random number stream determines the data. Changing a setting, the seed, or the order of the steps produces a different data set.
