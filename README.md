# ihbss_analysis
Reproducible analysis code for the paper, "HIV Testing and Pre-Exposure Prophylaxis Use among Youth aged 15-24 Years in the Philippines, 2015-2022"

## Contents
- `analysis.R`: Includes the aggregate surveillance data obtained via a Freedom of Information (FOI) request from the Philippine Department of Health – Epidemiology Bureau (DOH-EB; 2015, 2018, and 2022 IHBSS) and reproduces all design-effect-adjusted prevalence estimates (Wilson score 95% CIs), age-group disparities (Katz log-method prevalence ratios; Newcombe–Wilson hybrid score prevalence differences), and design-effect sensitivity analyses (`DEFF = 1.5, 2.0, 3.0`) in Supplementary Tables 1–3.

## Usage
Requires R (tested on R 4.5.3) and `tidyverse`. Run `analysis.R` directly—no external data files are needed. Unweighted counts `<5` are suppressed as `NA` to prevent disclosure.

## License
The analysis code is released under the MIT License (see `LICENSE`).
