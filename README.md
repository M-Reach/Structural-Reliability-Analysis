# Structural Reliability Analysis — Elastoplastic Frame Structure

MATLAB implementation of structural reliability analysis methods applied to an elastoplastic frame structure with four collapse mechanisms. Developed for the Engineering Risk Analysis Group at the Technical University of Munich (TUM).

## Problem Overview

The frame is governed by three uncertain plastic moment capacities ($M_1, M_2, M_3$) and one external load ($S$):

| Variable | Description | Mean ($\mu$) | Coefficient of Variation ($\text{CV}$) |
| :--- | :--- | :---: | :---: |
| $M_1, M_2, M_3$ | Plastic moment capacities | $200\text{ tm}$ | $0.15$ |
| $S$ | Applied load | $50\text{ tm}$ | $0.40$ |

The four failure-mode limit state functions (LSFs) forming the series system $g_{\text{sys}} = \min(g_1, g_2, g_3, g_4)$ are:

- $g_1(\mathbf{X}) = 2M_1 + 2M_3 - 4.5S$
- $g_2(\mathbf{X}) = 2M_1 + M_2 + M_3 - 4.5S$
- $g_3(\mathbf{X}) = M_1 + M_2 + 2M_3 - 4.5S$
- $g_4(\mathbf{X}) = M_1 + 2M_2 + M_3 - 4.5S$

See [docs/problem_statement.pdf](docs/problem_statement.pdf) and [docs/analysis_report.pdf](docs/analysis_report.pdf) for full derivations and discussion.

## Repository Structure

```text
Structural-Reliability-Analysis/
├── README.md
├── .gitignore
├── run_all.m                             # Runs all four tasks and prints a summary
├── docs/
│   ├── problem_statement.pdf             # Elastoplastic frame problem description
│   └── analysis_report.pdf               # Full reliability analysis report
└── src/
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

- **MATLAB** (R2018b or newer recommended)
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

## Author & License

**Rithi Reach, Mean**  
Engineering Risk Analysis Group, Technical University of Munich

Licensed under the [MIT License](LICENSE).
