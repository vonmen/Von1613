# Zheng et al. 2026

**Data-driven Lévy framework quantifies persistence and abrupt transitions in lake ecosystems**

**Target Journal**: *PLOS Climate*

**Manuscript status:** Under revision for *PLOS Climate*.

Yayun Zheng, Zhili Wang, Fang Yang, Sirapong Sooktawee, Jinqiao Duan

*corresponding author: [duan@gbu.edu.cn](mailto:duan@gbu.edu.cn)

## Abstract

Lake ecosystems can exhibit tipping dynamics, undergoing abrupt transitions between contrasting ecological states in response to environmental variability, with profound consequences for water quality and ecosystem functioning. High frequency observations from Lake Mendota reveal that phycocyanin dynamics are strongly non-Gaussian, characterized by intermittent burst-like changes and heavy-tailed fluctuations that may trigger rapid state shifts. Here, we developed a data-driven stochastic framework based on a nonlocal Kramers-Moyal approach to reconstruct the drift, diffusion coefficients, and Lévy measure governing phycocyanin dynamics. The reconstructed model revealed a bistable drift structure, in which low and high phycocyanin regimes represent alternative metastable states. We quantified the persistence and abrupt transition behavior of these states using survival probabilities, exit-time distributions, and mean exit times. Exit times exhibited strongly right-skewed distributions, indicating that stochastic forcing can generate both abrupt tipping events and prolonged residence within a given ecological state. The low phycocyanin state showed a slower decay in survival probability and longer mean exit times than the high phycocyanin state, indicating greater resilience to stochastic perturbations. These results suggest that, under the fitted model, persistence and transitions of the observed phycocyanin signal reflect both the deterministic stability landscape and the magnitude and frequency of stochastic disturbances. Beyond steady-state descriptions and conventional early-warning indicators, our framework provides a dynamical perspective for quantifying ecological resilience, transition risk, and noise-induced tipping in lakes exposed to intermittent environmental disturbances.

## Requirements

MATLAB; Statistics and Machine Learning Toolbox (`ksdensity`, `ecdf`, `prctile`) and Signal Processing Toolbox (`sgolayfilt`).

Keep the two input CSV files in the repository's `data/` folder. Run `data`, `D1D2_levy`, `transition`, `survival`, and `residence` to generate Figures 1–5. Run `levy_bandwidth` after `data` to generate Appendix Figure A (bandwidth sensitivity).

## Data and code

- Processed data set: Figshare, doi:[10.6084/m9.figshare.35231929](https://doi.org/10.6084/m9.figshare.35231929)
- Previous archived code (v1.0.2): Zenodo, doi:[10.5281/zenodo.24886416](https://doi.org/10.5281/zenodo.24886416)
