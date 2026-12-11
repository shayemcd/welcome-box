# Welcome-box field experiment

Analysis of a randomized comparison of a travel welcome box and a postcard
for recent movers in North Carolina. The study was
[preregistered on OSF](https://osf.io/dsknc/).

## Files and data

- `scripts/4.ci_effectsizes_selection_power.R`: manuscript-aligned estimates
  and sensitivity analyses.
- `scripts/2.survey1_and_6_analysis_nina.Rmd` and
  `scripts/3.longitudinal_analysis_nina.Rmd`: original analyses and figures;
  their rendered HTML reports are alongside them.
- `results/`: aggregate estimates, confidence intervals, sensitivity analyses
  and generated figures.
- `figures/`: three main and four appendix figures as embedded in the
  manuscript. These snapshots are not automatically updated by the scripts.
- `data/qualitative/`: qualitative study records.

Replication requires `survey1_and_6_analysis.RData` and `surveys1-6.RData`.
The original
raw-to-analysis-data processing requires missing auxiliary data and cannot
currently be reproduced from the raw exports alone.

## Reproduce the analysis

Install R, Pandoc and the following R packages:

```r
install.packages(c(
  "here", "digest", "dplyr", "tidyr", "lme4", "lmerTest", "emmeans",
  "pwr", "sandwich", "lmtest", "pbkrtest", "rmarkdown", "knitr",
  "tidyverse", "easystats", "readxl", "ggthemes", "modelr", "psych",
  "qualtRics", "data.table", "lubridate", "rstatix", "ggsignif",
  "sjPlot", "patchwork", "scales", "stringr", "datawizard", "insight"
))
```

From the project root:

```sh
mkdir -p results
WELCOME_BOX_OUTPUT="$PWD/results" Rscript scripts/4.ci_effectsizes_selection_power.R
Rscript -e 'rmarkdown::render("scripts/2.survey1_and_6_analysis_nina.Rmd", envir = new.env())'
Rscript -e 'rmarkdown::render("scripts/3.longitudinal_analysis_nina.Rmd", envir = new.env())'
```

These commands overwrite analysis outputs, reports and generated figures.
The analysis sets seed 42. It was tested with R 4.5.1; reports used datawizard
1.5.0 and insight 1.7.0. There is no package lockfile, so results may vary
slightly with package versions.

## Citation and licenses

Please cite this project using [CITATION.cff](CITATION.cff); a Zenodo DOI
will be added after deposit. Original code is available under the
[MIT License](LICENSE). Original data, results, figures and documentation
are available under [CC BY 4.0](LICENSE-DATA.md), subject to third-party
rights described there.
