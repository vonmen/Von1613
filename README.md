# Lake Mendota figures 1–4

Run these scripts in order from this folder in MATLAB R2020b with Statistics and Machine Learning Toolbox and Signal Processing Toolbox.

1. `data.m` reads the two input CSVs in `data/`, creates Fig. 1, and saves the subsampled record.
2. `Lake_Levy_params.m` estimates the Lévy parameters and saves them in `data/`.
3. `D1D2_levy.m` estimates the drift and squared diffusion, saves their grids in `data/`, and creates Fig. 2 using outer-boundary projection.
4. `transition.m` creates Fig. 3. Panels A and B use 600 simulated trajectories with a pointwise 2.5th–97.5th percentile band. Panel D uses the first simulated trajectory. This version uses the existing mirror boundary rule.
5. `survival.m` creates Fig. 4 with outer-boundary projection and absorption at the state threshold. Vertical dashed lines mark the model and observation density peaks.

`stblrnd.m` supplies the stable random variates. The scripts write intermediate MAT files to `data/` and export the figures to `figures_out/` as PNG, PDF, and EPS.
