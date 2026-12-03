# Lake Mendota phycocyanin dynamics

This repository contains the MATLAB code and input data used to reproduce Figures 1–6 of the manuscript. The analysis reconstructs a Lévy-driven stochastic model from Lake Mendota phycocyanin observations.

## Requirements

- MATLAB R2020b
- Statistics and Machine Learning Toolbox
- Signal Processing Toolbox for Figure 4

## Input data

Keep the two input CSV files in the `data/` directory beside the MATLAB files.

| File | Contents |
| --- | --- |
| `data/BGA_stdlevel_2011.csv` | Standardized phycocyanin observations |
| `data/ntl129_3_v10_2011.csv` | Raw phycocyanin observations for Figure 1 |

## Reproduce the figures

Set the MATLAB current folder to the repository root and run these commands in order.

| Figure | MATLAB command | Contents |
| --- | --- | --- |
| 1 | `data` | Raw and standardized phycocyanin time series |
| 2 | `D1D2_levy` | Estimated drift, diffusion variance, and observed and simulated densities |
| 3 | `transition` | Conditional transition densities and a Chapman–Kolmogorov comparison |
| 4 | `survival` | Survival probabilities, first-passage densities, and mean exit times |
| 5 | `residence` | Observed and simulated residence-time survival and probabilities in 100-minute bins |
| 6 | `levy_bandwidth` | Sensitivity of drift, diffusion variance, and density to kernel bandwidth |

The `data` command generates `data/Lake_Mendota_r4_clip.mat`. The `D1D2_levy` command uses this series to estimate the Lévy parameters and saves the model coefficients used by Figures 3–5. To print the Lévy parameters and the number of valid increment pairs, run `levy_params` after `data`.

## Outputs

Figures are exported as PNG and EPS files to `figures_out/`. Figure 5 is saved as `Fig5_probability.png` and `Fig5_probability.eps`. Derived data and statistics are written to `data/` and `data/statistics/`. The scripts generate these outputs from the two input CSV files.
