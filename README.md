# FluoroTES — ICP-MS Speciation Batch Processor

An interactive R Shiny application for batch chromatographic signal processing, peak integration, calibration modeling, quality control (QC) drift monitoring and export, chromatographic peak resolution ($R_s$) calculation, and deterministic pairwise ANCOVA curve equivalence testing for ICP-MS speciation workflows.

## Overview & Features

The application provides a multi-tab workflow designed around trace elemental speciation analysis (such as fluorine and halogen speciation) and supports both **PerkinElmer** and **Agilent** data formats:

* **Dynamic Target Compounds & Project State:** Define target compounds dynamically at startup (which automatically update the retention time template and colorblind-safe palette) and save/load full session states as `.rds` files.
* **Instrument-Specific Data Loading:** Select between **PerkinElmer** (`.xl`, `.csv`) and **Agilent** (`.csv`, `.tsv`, `.txt`) parsers, with automatic sorting by file modification time and conversion of time axes from seconds to minutes where applicable.
* **Signal Processing & Peak Integration:** Apply time cropping, Savitzky-Golay smoothing, and Asymmetric Least Squares (ALS) baseline correction, followed by second-derivative peak detection, retention-time-window auto-assignment, interactive peak selection/boundary adjustment/compound assignment in Plotly, and CSV export.
* **Overlay Viewer:** Compare multiple samples for a single element or multiple elements for a single sample with optional Okabe-Ito colorblind-safe styling.
* **Calibration Modeling:** Fit linear calibration curves with optional global blank subtraction, calculate LOD and LOQ (via residual standard error S<sub>y.x</sub> or intercept standard error), view plots and summary tables, and export results to `.csv` or `.emf`.
* **Curve Comparison (Deterministic ANCOVA):** Perform pairwise comparisons of calibration curves using a deterministic expected-variance adjustment on the ANCOVA sums of squares and F-test (avoiding random Monte Carlo jitter on repeated runs), visualize heatmaps, and export matrices to `.xlsx` or `.emf`.
* **Quality Control (QC) Drift & Export:** Monitor QC recovery (%) across injection order with optional blank subtraction and export QC metrics (compound, file, order, expected concentration, calculated concentration, % recovery, RT, S/N, and area) to `.csv`.
* **Quantification & Concentration Overview:** Map detected compounds to calibration curves, apply optional QC-interpolated drift correction, flag `<LOD` and `[LOQ]` values, export quantified results to `.csv`, and inspect stacked bar charts with LOD/LOQ reference lines.
* **Chromatographic Resolution R<sub>s</sub>:** Select a sample, element, and two integrated peaks on demand to compute half-height peak widths (W<sub>0.5</sub>, FWHM) and resolution using:


**R<sub>s</sub> = 1.176(t<sub>R<sub>2</sub></sub> - t<sub>R<sub>1</sub></sub>)/W<sub>0.5,1</sub> + W<sub>0.5,2</sub>**


## Installation & Setup

### 1. Prerequisites
Install [R](https://cran.r-project.org/) (R 4.x or newer recommended) and, optionally, [RStudio](https://posit.co/download/rstudio-desktop/). Because `devEMF` is used for `.emf` exports, Windows users have native EMF device support; on other operating systems, check `devEMF` installation requirements or adjust export options as needed.

### 2. Required R Packages
Run the following in R to install all required packages:

```r
install.packages(c(
  "shiny",
  "plotly",
  "dplyr",
  "tidyr",
  "signal",
  "Matrix",
  "MESS",
  "bslib",
  "DT",
  "ggplot2",
  "devEMF",
  "readxl",
  "writexl"
))
```

### 3. Running the App
1. Clone or download this repository and place the Shiny script (e.g., `app.R`) in your working directory.
2. Open the script in R/RStudio and run it, or execute:

```r
shiny::runApp("app.R")
```

## AI Assistance Disclaimer

Portions of this R Shiny application—including UI layout, interactive Shiny/Plotly observers, instrument data parsers, deterministic ANCOVA variance adjustment logic, FWHM resolution R<sub>s</sub> calculation, and documentation—were developed and refined with assistance from **Google Gemini**. All code, statistical methods, and analytical outputs were reviewed and tested by the human author(s), who retain full responsibility for the software.

## How to Cite

If you use this script or workflow in your research, please cite the accompanying manuscript and/or repository:

* **Software / Repository:** [Roth, A.] (2026). *FluoroTES — ICP-MS Speciation Batch Processor* [R Shiny script]. GitHub. `https://github.com/[your-username]/[your-repo-name]`
* **Associated Manuscript:** To be submitted.

## Software & Package References

1. R Core Team, *R: A Language and Environment for Statistical Computing* (version 4.6.1), R Foundation for Statistical Computing, Vienna, Austria, 2026, https://www.R-project.org/.
2. W. Chang, J. Cheng, J. Allaire, C. Sievert, B. Schloerke, Y. Xie, J. Allen, J. McPherson, A. Dipert and B. Borges, *shiny: Web Application Framework for R*, R package, https://CRAN.R-project.org/package=shiny.
3. C. Sievert, *Interactive Web-Based Data Visualization with R, plotly, and shiny*, Chapman and Hall/CRC, Boca Raton, FL, 2020, https://plotly-r.com.
4. H. Wickham, R. François, L. Henry, K. Müller and D. Vaughan, *dplyr: A Grammar of Data Manipulation*, R package, https://CRAN.R-project.org/package=dplyr.
5. H. Wickham, D. Vaughan and M. Girlich, *tidyr: Tidy Messy Data*, R package, https://CRAN.R-project.org/package=tidyr.
6. signal developers, *signal: Signal Processing*, R package, https://CRAN.R-project.org/package=signal.
7. D. Bates, M. Maechler and M. Jagan, *Matrix: Sparse and Dense Matrix Classes and Methods*, R package, https://CRAN.R-project.org/package=Matrix.
8. T. R. Ekstrøm, *MESS: Miscellaneous Esoteric Statistical Scripts*, R package, https://CRAN.R-project.org/package=MESS.
9. C. Sievert, J. Cheng and G. Aden-Buie, *bslib: Custom 'Bootstrap' 'Sass' Themes for 'shiny' and 'rmarkdown'*, R package, https://CRAN.R-project.org/package=bslib.
10. Y. Xie, J. Cheng and X. Tan, *DT: A Wrapper of the Python Library 'DataTables'*, R package, https://CRAN.R-project.org/package=DT.
11. H. Wickham, *ggplot2: Elegant Graphics for Data Analysis*, Springer-Verlag, New York, 2016, https://ggplot2.tidyverse.org.
12. P. Johnson, *devEMF: EMF Graphics Device*, R package, https://CRAN.R-project.org/package=devEMF.
13. H. Wickham and J. Bryan, *readxl: Read Excel Files*, R package, https://CRAN.R-project.org/package=readxl.
14. J. Ooms, *writexl: Export Data Frames to 'xlsx' Format*, R package, https://CRAN.R-project.org/package=writexl.
