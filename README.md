# Relocation and travel behaviour: welcome-box field experiment

This repository contains analysis code, data and intervention materials for
the manuscript *Relocation and the Re-Formation of Car Dependence: Field
Evidence from New Movers*.

The [preregistered field experiment](https://osf.io/dsknc/) compared a
travel welcome box with a survey postcard among recent movers in Carrboro,
Orange County and Raleigh, North Carolina. The box combined local travel and
library information, a personalised route, practical travel tips, a bicycle
light and local offers. Materials were tailored to each area.

To explore or reproduce the intervention, start with the
[welcome-box materials guide](materials/README.md) and
[survey materials](surveys/README.md). Locality bundles are provided with
offer pages removed; the materials guide explains other redactions and
uncertainties about specific versions.

## Files and data

- [scripts/](scripts/): original analyses and rendered reports,
  manuscript-aligned estimates and sensitivity analyses, and the email
  pseudonymisation script.
- [data/hashed/](data/hashed/): pseudonymised analysis datasets and survey
  exports.
- [data/qualitative/](data/qualitative/): qualitative study records.
- [results/](results/): aggregate estimates, confidence intervals, sensitivity
  analyses and generated figures.
- [figures/](figures/): main and appendix figure snapshots; these are not
  automatically updated by the scripts. Appendix image filenames retain
  their earlier numbering; for example, `figure_A5.png` corresponds to
  Appendix Figure A6.
- [materials/](materials/): box artwork, locality bundles, component
  examples, control-postcard wording and the production inventory.
- [surveys/](surveys/): adapted English survey wording for waves 1–6 and
  an in-person contact script. Fielded versions have not been independently
  verified.

Analysis replication uses `data/hashed/survey1_and_6_analysis.RData` and
`data/hashed/surveys1-6.RData`. Email values in the working files have been
pseudonymised; pseudonymisation alone does not guarantee anonymity. The original
raw-to-analysis-data processing requires missing auxiliary data and cannot
currently be reproduced from the raw exports alone.

## Reproduce the analysis

Install R, Pandoc and the following R packages:

```r
install.packages(c(
  "here", "digest", "dplyr", "tidyr", "lme4", "lmerTest", "emmeans",
  "pwr", "sandwich", "lmtest", "pbkrtest", "rmarkdown", "knitr",
  "tidyverse", "easystats", "readxl", "ggthemes", "modelr", "psych",
  "qualtRics", "data.table", "lubridate", "rstatix", "ggsignif", "ggplot2",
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
The analysis sets seed 42. Reports were tested with R 4.5.1, datawizard 1.5.0,
insight 1.7.0 and ggplot2 4.0.5. If `easystats` fails to load because of an
older dependency, update those packages with
`install.packages(c("datawizard", "insight", "ggplot2"))`. There is no package
lockfile, so results may vary slightly with package versions.

## Citation and licenses

**Software:** Bartmann, N., Hopkins, S.-A., Gavin, L., Guruprasad, S., &
Sherlock, J. (2026). *Relocation and the Re-Formation of Car Dependence:
Analysis Code* (Version v1.0.1) [Computer software]. Zenodo.
https://doi.org/10.5281/zenodo.25106837

The DOI identifies the v1.0.1 software release; materials added after that
release are not included in that archived version.

See [CITATION.cff](CITATION.cff) for software citation metadata. Original code
is available under the [MIT License](LICENSE); original data, results, figures
and documentation are available under [CC BY 4.0](LICENSE-DATA.md), subject
to the third-party rights described there.
