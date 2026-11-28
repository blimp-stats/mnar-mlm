# Blimp Scripts

Each folder holds the Blimp scripts for one data set, in the order they appear in the [MNAR Tutorial](https://blimp-stats.github.io/mnar-mlm/MNAR-Tutorial.html). The scripts are identical to the Blimp scripts shown in the tutorial.

| Folder | Tutorial section |
|---|---|
| `growth-dropout/` | Growth Data: Dropout |
| `growth-intermittent/` | Growth Data: Intermittent |
| `intensive-dropout/` | Intensive Data: Dropout |
| `intensive-intermittent/` | Intensive Data: Intermittent |
| `baseline-lag-prior/` | Companion document: [Prior Distribution for a Lagged Outcome at Baseline](https://blimp-stats.github.io/mnar-mlm/Baseline-Lag-Prior.html) |

Within each folder, the number prefix gives the order of the scripts in the tutorial: the missing data pattern model (`00-patterns.imp`), the CMAR model (`01-model1-cmar.imp`), the empty model for the ICC in the intermittent data (`02-icc.imp`), the three time-trend models (`time-linear`, `time-quadratic`, `time-dummy`), and the MNAR models (`model2` to `model8` in the growth data, `model2` to `model10` in the intensive data), numbered as in the paper.

Each folder also contains its data in two formats, so a script runs as soon as the folder is downloaded. The stacked (long) file, for example `growth-dropout.csv`, has one row per person and occasion, and every model script reads it. The wide file, for example `growth-dropout-wide.csv`, has one row per person and one outcome column per occasion (`y0`, `y1`, and so on), and only `00-patterns.imp` reads it to print the missing data patterns. Each script reads its data file by name, so keep the scripts and data files in the same folder. The data files have a header row, so the `VARIABLES` command is not needed, but each script includes it commented out so the variable names and their order are visible. The same data files are also in the [`data/`](../data) folder.

The `baseline-lag-prior/` folder holds the four specifications from the companion document on the baseline lag prior, all fit to the growth data with intermittent missingness: the default prior (`01-default.imp`, identical to growth intermittent Model 5), the lag removed at baseline (`02-remove-lag.imp`), the projected-trajectory prior (`03-project-trajectory.imp`), and the steady-state prior (`04-steady-state.imp`). The folder includes `growth-intermittent.csv`, which every script reads.
