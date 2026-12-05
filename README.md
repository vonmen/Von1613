# Zheng et al. 2026

**Data-driven Lévy framework quantifies persistence and abrupt transitions in lake ecosystems**

**Target Journal**: *PLOS Climate*
**doi**: https://doi.org/10.1371/journal.pclm.XXXXXXX

Yayun Zheng, Zhili Wang, Fang Yang, Sirapong Sooktawee, Jinqiao Duan

*corresponding author: [duan@gbu.edu.cn](mailto:duan@gbu.edu.cn)

## Abstract

Lake ecosystems can exhibit tipping dynamics, undergoing abrupt transitions between contrasting ecological states in response to environmental variability, with profound consequences for water quality and ecosystem functioning. High frequency observations from Lake Mendota reveal that phycocyanin dynamics are strongly non-Gaussian, characterized by intermittent burst-like changes and heavy-tailed fluctuations that may trigger rapid state shifts. Here, we developed a data-driven stochastic framework based on a nonlocal Kramers-Moyal approach to reconstruct the drift, diffusion coefficients, and Lévy measure governing phycocyanin dynamics. The reconstructed model revealed a bistable drift structure, in which low and high phycocyanin regimes represent alternative metastable states. We quantified the persistence and abrupt transition behavior of these states using survival probabilities, exit-time distributions, and mean exit times. Exit times exhibited strongly right-skewed distributions, indicating that stochastic forcing can generate both abrupt tipping events and prolonged residence within a given ecological state. The low phycocyanin state showed a slower decay in survival probability and longer mean exit times than the high phycocyanin state, indicating greater resilience to stochastic perturbations. These results suggest that, under the fitted model, persistence and transitions of the observed phycocyanin signal reflect both the deterministic stability landscape and the magnitude and frequency of stochastic disturbances. Beyond steady-state descriptions and conventional early-warning indicators, our framework provides a dynamical perspective for quantifying ecological resilience, transition risk, and noise-induced tipping in lakes exposed to intermittent environmental disturbances.

## Contents

- `run_all.m`: Matlab script that runs the analysis and plots every figure
- `*.m`: one function per figure
- `data/`: input data (phycocyanin series, NTL-LTER record)
- `figures/`: figures of the manuscript (PNG and TIFF)

## Requirements

Matlab R2020b with Statistics and Machine Learning Toolbox and Signal Processing Toolbox.

## Run

    run_all

Figures are written to `figures_out/` (PNG, EPS, PDF and TIFF).
Original observations: NTL-LTER, doi:10.6073/pasta/ab6872e23055211b6b61ae4dc0a14bba.

## License

MIT.
