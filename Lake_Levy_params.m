%% Levy parameter estimation — Lake Mendota case #2
% In:  data/Lake_Mendota_author_case2_r4_clip_for_levy.mat
% Out: data/Lake_Mendota_author_case2_Levy_Params.mat

clc; format long;
data_dir = fullfile(fileparts(mfilename('fullpath')), 'data');
processed_mat_file = fullfile(data_dir, 'Lake_Mendota_author_case2_r4_clip_for_levy.mat');
saveFileName = fullfile(data_dir, 'Lake_Mendota_author_case2_Levy_Params.mat');

epsilon = 0.10;
m = 5;
N = 2;

S = load(processed_mat_file, 'Age', 'dt', 'dt_unit', 'x_rarify4_clip');
X_raw = S.x_rarify4_clip(:);
valid_pair = isfinite(X_raw(1:end-1)) & isfinite(X_raw(2:end));
X0 = X_raw(1:end-1);
X1 = X_raw(2:end);
X_data = X0(valid_pair);
Y = X1(valid_pair) - X0(valid_pair);
n = numel(X_data);
M = numel(Y);
h_int = S.dt;
dt_unit = char(S.dt_unit);

n_plus = zeros(1, N+1);
n_minus = zeros(1, N+1);
for k = 0:N
    c1_pos = m^k * epsilon;
    c2_pos = m^(k+1) * epsilon;
    n_plus(k+1) = sum(Y >= c1_pos & Y < c2_pos);
    n_minus(k+1) = sum(Y > -c2_pos & Y <= -c1_pos);
end

alpha_estimates = zeros(1, N);
for k = 1:N
    alpha_estimates(k) = (1 / (k * log(m))) * log((n_plus(1) + n_minus(1)) / (n_plus(k+1) + n_minus(k+1)));
end
alpha_learned = mean(alpha_estimates);

rho = sum(n_plus) / sum(n_minus);
beta_learned = (rho - 1) / (rho + 1);
k_a = k_alpha_func(alpha_learned);

sigma_estimates = zeros(1, N+1);
for k = 0:N
    total_points_k = n_plus(k+1) + n_minus(k+1);
    num = alpha_learned * (epsilon^alpha_learned) * (m^(k*alpha_learned)) * total_points_k;
    den = k_a * h_int * M * (1 - m^(-alpha_learned));
    sigma_estimates(k+1) = (num / den)^(1/alpha_learned);
end
sigma_learned = mean(sigma_estimates);

fprintf('alpha=%.6f beta=%.6f sigma=%.6f k_alpha=%.6f | pairs=%d\n', ...
    alpha_learned, beta_learned, sigma_learned, k_a, n);

levy_params = struct( ...
    'alpha', alpha_learned, 'beta', beta_learned, 'sigma', sigma_learned, ...
    'k_alpha', k_a, 'h_step', h_int, 'dt', h_int, 'dt_unit', dt_unit, ...
    'source_file', processed_mat_file, 'epsilon_used', epsilon, ...
    'm', m, 'N', N, 'valid_pair_count', n, 'case_label', '#2 feasible set');
save(saveFileName, 'levy_params');

function k_a = k_alpha_func(alpha)
if abs(alpha - 1.0) < 1e-9
    k_a = 2 / pi;
else
    k_a = (alpha * (1 - alpha)) / (gamma(2 - alpha) * cos(pi * alpha / 2));
end
end
