%% run_all.m
% Recreates Figures 1-6 of the manuscript
%   "Data-driven Levy framework quantifies persistence and abrupt transitions
%    in lake ecosystems", PLOS Climate (PCLM-D-26-00414).
%
% Run this script in MATLAB R2020b from the folder that contains these files.

data;            % Figure 1  (also writes the processed four-minute series)
D1D2_levy;       % Figure 2  (reconstructs the nonlocal Kramers-Moyal coefficients)
transition;      % Figure 3  (conditional transition densities and CK test)
survival;        % Figure 4  (survival probability, exit-time density, mean exit time)
residence;       % Figure 5  (observed vs simulated residence times)
levy_bandwidth;  % Figure 6  (bandwidth sensitivity)

fprintf('All figures written to %s\n', fullfile(pwd,'figures_out'));