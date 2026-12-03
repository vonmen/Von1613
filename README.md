# Lake Mendota phycocyanin analysis

MATLAB code for Figures 1–6 of the paper.

## Run the code

Open the repository folder in MATLAB. The code uses Statistics and Machine Learning Toolbox and Signal Processing Toolbox (Figure 4).

Put these two files in `data/`:

- `BGA_stdlevel_2011.csv`
- `ntl129_3_v10_2011.csv`

Run the commands below in order.

| Figure | Command | Description |
| --- | --- | --- |
| 1 | `data` | Phycocyanin time series |
| 2 | `D1D2_levy` | Drift, diffusion variance, and density |
| 3 | `transition` | Transition densities and Chapman–Kolmogorov comparison |
| 4 | `survival` | Survival, first-passage density, and mean exit time |
| 5 | `residence` | Residence-time survival and probabilities in 100-minute bins |
| 6 | `levy_bandwidth` | Bandwidth sensitivity |

`data` writes the four-minute series. `D1D2_levy` saves the model coefficients for Figures 3–5. To print the Lévy parameters, run `levy_params` after `data`.

The figures are saved as PNG and EPS files in `figures_out/`. The scripts also save intermediate data and statistics under `data/`.
