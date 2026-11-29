# Pain and cognition: replication package

Paper: **Trajectories of cognitive decline before and after the first observed report of moderate-to-severe pain: findings from two longitudinal studies**.

## Folders

- `Code/STATA`: the data preparation script and one script for each Stata table or figure.
- `Code/R`: the subgroup table script and one script for each R figure.
- `Input`: the three required source datasets. This folder is empty in the shared package.
- `Output`: analysis datasets and generated tables and figures.

## Reproduce the results

1. Register or apply for access as required by the [HRS](https://hrsdata.isr.umich.edu/data-products) and [ELSA](https://www.elsa-project.ac.uk/data-and-documentation) providers. Download RAND HRS and the Harmonized HRS and ELSA datasets developed by the [Gateway to Global Aging Data](https://g2aging.org/harmonized-data/overview).
2. Put `randhrs1992_2020v2.dta`, `H_HRS_d.dta`, and `gh_elsa_h.dta` directly in `Input`, keeping these filenames.
3. In Stata, set the working directory to the package root once, replacing the example path with your own: `cd "C:/path/to/pain_cog_v2"`. Run `do "Code/STATA/00_prepare_analysis_data.do"`. This creates the analysis datasets in `Output`.
4. Run the Stata script for each required exhibit, for example `do "Code/STATA/Table2_primary_results.do"`. Run `Table2_primary_results.do` before `Fig2_cognitive_trajectories.do`.
5. Install the R packages `haven`, `dplyr`, `ggplot2`, `lme4`, `mice`, and `writexl` if needed. In R, set the same working directory once with `setwd("C:/path/to/pain_cog_v2")`, using your own path. Run `source("Code/R/TableS4_subgroup_analysis.R")` before the subgroup figures, then each required figure script, for example `source("Code/R/Fig3_global_cognition_subgroup.R")`. The scripts save their tables and figures in `Output`.
Software: Stata 18 or later with the user-installed `psmatch2` command, and R 4.5.2.

The data providers' terms do not authorize the authors to redistribute the source datasets or participant-level derived data. Obtain the source datasets through the official sites above.
