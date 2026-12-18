# Structural Reliability Analysis — Elastoplastic Frame Structure

[![MATLAB](https://img.shields.io/badge/MATLAB-R2020a+-0076A8?style=flat)](https://www.mathworks.com/products/matlab.html)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)

MATLAB implementation of structural reliability analysis methods applied to an elastoplastic frame structure with four collapse mechanisms. Developed for the Engineering Risk Analysis Group at the Technical University of Munich (TUM).

## Problem Overview

The frame is governed by three uncertain plastic moment capacities ($M_1, M_2, M_3$) and one external horizontal load ($S$):

| Variable | Description | Mean ($\mu$) | Coefficient of Variation ($\text{CV}$) |
| :--- | :--- | :---: | :---: |
| $M_1, M_2, M_3$ | Plastic moment capacities | $200\text{ tm}$ | $0.15$ |
| $S$ | Applied load | $50\text{ tm}$ | $0.40$ |

The four failure-mode limit state functions (LSFs) forming the series system $g_{\text{sys}} = \min(g_1, g_2, g_3, g_4)$ are:

- $g_1(\mathbf{X}) = 2M_1 + 2M_3 - 4.5S$
- $g_2(\mathbf{X}) = 2M_1 + M_2 + M_3 - 4.5S$
- $g_3(\mathbf{X}) = M_1 + M_2 + 2M_3 - 4.5S$
- $g_4(\mathbf{X}) = M_1 + 2M_2 + M_3 - 4.5S$

<p align="center">
  <img src="docs/figures/portal_frame.png" alt="Elastoplastic Portal Frame and Collapse Mechanisms" width="780">
</p>

See [docs/problem_statement.pdf](docs/problem_statement.pdf) and [docs/analysis_report.pdf](docs/analysis_report.pdf) for full derivations and discussion.

## Key Results & Visualizations

| Task | Analysis | Reliability Index ($\beta$) | Failure Probability ($P_f$) |
| :--- | :--- | :---: | :---: |
| **1a** | Gaussian exact ($g_3$, $\rho_M = 0$) | `4.9488` | `3.733e-07` |
| **1b** | Gaussian exact ($g_3$, $\rho_M = 0.25$) | `4.5817` | `2.306e-06` |
| **2** | FORM single mode ($g_2$, lognormal) | `3.3638` | `3.843e-04` |
| **3** | Series system Monte Carlo ($N = 10^6$) | — | `5.480e-04` ($\text{CV} = 4.27\%$) |
| **4** | Series system FORM ($g_1$ – $g_4$) | — | `5.482e-04` |

### FORM Convergence & Importance Factors (Task 2)
The HLRF algorithm converges in 8 iterations to $\beta = 3.3638$, with the external load $S$ accounting for 94.75% of the variance importance ($\alpha_S = +0.9734$).

<p align="center">
  <img src="docs/figures/form_g2_analysis.png" alt="FORM HLRF Convergence and Importance Factors" width="760">
</p>

### Series System Monte Carlo Simulation (Task 3)
With $N = 10^6$ lognormal samples, $N_f = 548$ failures occur in the tail $g_{\text{sys}} \le 0$, yielding $\hat{P}_f = 5.48 \times 10^{-4}$ ($\text{CV} = 4.27\%$).

<p align="center">
  <img src="docs/figures/mc_convergence.png" alt="Monte Carlo Convergence and System LSF Distribution" width="760">
</p>

### Series System FORM & Cross-Method Comparison (Task 4)
Because the load $S$ dominates all four modes, the linearized modal correlations are strongly positive (0.975–0.992), and the series-system FORM estimate ($5.482 \times 10^{-4}$) closely matches Monte Carlo ($5.480 \times 10^{-4}$).

<p align="center">
  <img src="docs/figures/series_system_summary.png" alt="Failure Probability Comparison Across Methods" width="540">
</p>

## Repository Structure

```text
Structural-Reliability-Analysis/
├── README.md
├── LICENSE
├── .gitignore
├── run_all.m                             # Runs all four tasks and prints a summary
├── docs/
│   ├── problem_statement.pdf             # Elastoplastic frame problem description
│   ├── analysis_report.pdf               # Full reliability analysis report
│   └── figures/                          # Generated figures (300 DPI PNG)
│       ├── portal_frame.png
│       ├── form_g2_analysis.png
│       ├── mc_convergence.png
│       └── series_system_summary.png
└── src/
    ├── generate_figures.m                # Reproduces all figures in docs/figures/
    ├── lib/
    │   ├── get_frame_parameters.m        # Physical moments & lognormal (lambda, zeta) parameters
    │   ├── get_lsf_definitions.m         # U-space LSFs, gradients, transforms, and physical evaluator
    │   └── runHLRF.m                     # Hasofer-Lind-Rackwitz-Fiessler (HLRF) solver
    └── tasks/
        ├── task1_gaussian_exact.m        # Task 1: Exact Gaussian reliability for g3 (rho = 0, 0.25)
        ├── task2_form_single_mode.m      # Task 2: FORM (HLRF) for single mode g2 (lognormal)
        ├── task3_series_system_mc.m      # Task 3: Series system Monte Carlo simulation (N = 1e6)
        └── task4_series_system_form.m    # Task 4: Series system FORM via multivariate normal CDF
```

## Requirements

- **MATLAB** (R2020a or newer recommended for `tiledlayout` / `exportgraphics`)
- **Statistics and Machine Learning Toolbox** (used for `normcdf`, `lognrnd`, `mvncdf`, and `statset`)

## Usage

### Run all tasks
From the repository root in MATLAB:
```matlab
run_all
```

### Run an individual task
Each task function automatically adds `src/lib` to the MATLAB path and returns a `results` struct:
```matlab
addpath('src/tasks');

res1 = task1_gaussian_exact();
res2 = task2_form_single_mode();
res3 = task3_series_system_mc();        % Optional: task3_series_system_mc(N, seed)
res4 = task4_series_system_form();
```

### Regenerate figures
```matlab
run('src/generate_figures.m');
```

## Author & License

**Rithi Reach, Mean**  
Engineering Risk Analysis Group, Technical University of Munich

Licensed under the [MIT License](LICENSE).
