# Missing Not at Random Models for Multilevel Analyses of Longitudinal and Intensive Longitudinal Data

Online materials for Enders, Keller, and Laurenceau. Rendered documents are at
**https://blimp-stats.github.io/mnar-mlm/**.

## Documents

| Document | Description |
|---|---|
| [MNAR Tutorial](https://blimp-stats.github.io/mnar-mlm/MNAR-Tutorial.html) | Blimp and rblimp tutorial covering every model in the paper |
| [IRT Equivalence](https://blimp-stats.github.io/mnar-mlm/IRT-Equivalence.html) | Equivalence of dummy-coded and item response theory missingness models |
| [Baseline Lag Prior](https://blimp-stats.github.io/mnar-mlm/Baseline-Lag-Prior.html) | Prior distribution for the lagged outcome at baseline, with three alternative specifications |
| [Blimp Installation Guide](https://blimp-stats.github.io/mnar-mlm/Blimp-Installation-Guide.html) | Installing Blimp and rblimp |
| [Blimp Scripting Quick Start](https://blimp-stats.github.io/mnar-mlm/Blimp-Scripting-Quick-Start.html) | Introduction to the Blimp scripting language |

## Repository layout

| Folder | Contents |
|---|---|
| `data/` | Four example data sets in stacked (long) format (`growth-dropout.csv`, `growth-intermittent.csv`, `intensive-dropout.csv`, `intensive-intermittent.csv`), plus a wide version of each (`-wide.csv`) for the missing data pattern tables |
| `rblimp/` | R scripts that fit every model with rblimp (one per data set), `baseline-lag-prior.R`, and `irt-missingness-models.R` |
| `blimp/` | The same models as Blimp scripts, one folder per data set with its data files, in tutorial order |
| `datagen/` | R scripts that generate the four example data sets, with a README describing the population and missingness models |
| `docs/` | The rendered HTML documents listed above |

## Software

Blimp and rblimp are free and available at https://www.appliedmissingdata.com/blimp.
rblimp requires the Blimp application to be installed.
