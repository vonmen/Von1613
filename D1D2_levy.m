%% D1D2_levy.m — Levy KM + Fig 2 (drift / diffusion / density)
% Prereq: data.m + Lake_Levy_params.m

clc; clear; close all;
rng(18);
script_dir = fileparts(mfilename('fullpath'));
data_dir = fullfile(script_dir, 'data');
addpath(script_dir);
series_file = fullfile(data_dir, 'Lake_Mendota_author_case2_r4_clip_for_levy.mat');
levy_p_file = fullfile(data_dir, 'Lake_Mendota_author_case2_Levy_Params.mat');

eps_jump = 0.5;
bins = 100;
h_scale = 0.8;
min_pts = 20;

S = load(series_file, 'x_rarify4_clip', 'dt', 'dt_unit', 'meta');
x = S.x_rarify4_clip(:).';
ok = isfinite(x(1:end-1)) & isfinite(x(2:end));
X = x(1:end-1); X = X(ok);
dX = diff(x); dX = dX(ok);

p = load(levy_p_file, 'levy_params').levy_params;
km = estimate_levy_km(X, dX, S.dt, bins, h_scale, min_pts, ...
    p.alpha, p.beta, p.sigma, p.k_alpha, eps_jump);
zc = d1_zero_crossings(km.C, smoothdata(km.D1, 'sgolay', 11, 'omitnan'));
fprintf('KM: pairs=%d dt=%.2f %s | alpha=%.4f h=%.4f | D1 zeros: %s\n', ...
    numel(X), S.dt, char(S.dt_unit), p.alpha, km.h_bw, fmt_zeros(zc));

C_levy_lake_author  = km.C(:).';
D1_levy_lake_author = km.D1(:).';
D2_levy_lake_author = km.D2(:).';
levy_km_meta = struct( ...
    'h_bw', km.h_bw, 'eps_jump', eps_jump, 'R_levy', km.R, 'S_levy', km.S, ...
    'dt', S.dt, 'dt_unit', char(S.dt_unit), 'levy_params', p, ...
    'source', series_file, 'meta', S.meta, 'zero_crossings', zc, ...
    'D2_formula', 'D2_raw - S');

save(fullfile(data_dir, 'Lake_Mendota_author_case2_C_levy.mat'), 'C_levy_lake_author', 'levy_km_meta');
save(fullfile(data_dir, 'Lake_Mendota_author_case2_D1_levy.mat'), 'D1_levy_lake_author', 'levy_km_meta');
save(fullfile(data_dir, 'Lake_Mendota_author_case2_D2_levy.mat'), 'D2_levy_lake_author', 'levy_km_meta');

% Keep the simulation domain explicit and independent of the plot window.
simulation_bounds = [-6, 6];
xlim_state = [-6, 6];
col_levy = [0.92, 0.45, 0.18];
col_data = [0.20, 0.20, 0.20];
x_data = x(isfinite(x)).';
x_grid = linspace(xlim_state(1), xlim_state(2), 400);
D1_g = interp1(km.C, km.D1, x_grid, 'linear', NaN);
D2_g = interp1(km.C, km.D2, x_grid, 'linear', NaN);
alpha = min(max(p.alpha, 1.05), 1.99);
x_levy = simulate_levy_series(x_grid, D1_g, D2_g, alpha, p.beta, p.sigma, ...
    S.dt, 15000, 80000, median(x_data, 'omitnan'), simulation_bounds);
x_clip = x_data(x_data >= xlim_state(1) & x_data <= xlim_state(2));

fig = figure('Color', 'w', 'Position', [40, 40, 780, 480], ...
    'Name', 'Lake case2 Levy drift diffusion density');
tlo = tiledlayout(fig, 3, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
ax1 = nexttile(tlo, 1);
plot_d1_panel(ax1, x_grid, D1_g/4, col_levy, xlim_state);   % per-step -> per-minute
add_panel_tag(ax1, 'A');
ax2 = nexttile(tlo, 2);
plot_d2_panel(ax2, x_grid, D2_g/4, col_levy, xlim_state);   % per-step -> per-minute
add_panel_tag(ax2, 'B');
ax3 = nexttile(tlo, 3);
pd_data = normalized_kde(x_clip, x_grid); pd_model = normalized_kde(x_levy, x_grid);
plot_density_panel(ax3, x_grid, pd_data, pd_model, col_data, col_levy, xlim_state);
xu = zc(2);
P_low_d  = mean(x_clip  < xu); P_high_d = 1 - P_low_d;
P_low_m  = mean(x_levy  < xu); P_high_m = 1 - P_low_m;
pk_d = x_grid(find(pd_data == max(pd_data), 1)); pk_m = x_grid(find(pd_model == max(pd_model), 1));
add_panel_tag(ax3, 'C');
fprintf('Done D1D2_levy.m\n');

% ---- export (added) ----
out_dir = fullfile(fileparts(mfilename('fullpath')),'figures_out');
if ~isfolder(out_dir), mkdir(out_dir); end
exportgraphics(fig, fullfile(out_dir,'Fig2.png'), 'Resolution', 600);
exportgraphics(fig, fullfile(out_dir,'Fig2.pdf'), 'ContentType','vector');
exportgraphics(fig, fullfile(out_dir,'Fig2.eps'), 'ContentType','vector');
fprintf('saved Fig2\n');


function km = estimate_levy_km(X, dX, dt, bins, h_scale, min_pts, alpha, beta, sigma, k_a, eps_jump)
use = abs(dX) < eps_jump;
X = X(use);
dX = dX(use);

h = h_scale * 1.06 * std(X, 'omitnan') * numel(X)^(-1/5);
edges = linspace(min(X), max(X), bins + 1);
C = 0.5 * (edges(1:end-1) + edges(2:end));
K = @(z) ((2-alpha)./(pi*(1+z.^2))) + ((alpha-1)./(2*sqrt(pi))).*exp(-z.^2/4);
[D1_raw, D2_raw] = km_moments(C, X, dX, dt, h, K, min_pts);

R = (k_a * beta * sigma^alpha * eps_jump^(1-alpha)) / (1-alpha);
S = (k_a * sigma^alpha * eps_jump^(2-alpha)) / (2-alpha);
km = struct('C', C, 'D1', D1_raw - R, 'D2', D2_raw - S, 'R', R, 'S', S, 'h_bw', h);
end

function [D1, D2] = km_moments(C, X, dX, dt, h, K, min_pts)
nb = numel(C);
D1 = nan(1, nb);
D2 = nan(1, nb);
for i = 1:nb
    w = K((X - C(i)) / h);
    use = w > 0 & isfinite(w);
    if nnz(use) < min_pts, continue; end
    wi = w(use);
    dx = dX(use);
    W = sum(wi);
    if W <= 1e-12, continue; end
    m1 = sum(wi .* dx) / W;
    m2 = sum(wi .* dx.^2) / W;
    D1(i) = m1 / dt;
    D2(i) = max(m2 - m1^2, 0) / dt;
end
end

function zc = d1_zero_crossings(C, D1)
zc = [];
for k = 1:numel(D1)-1
    if isfinite(D1(k)) && isfinite(D1(k+1)) && D1(k)*D1(k+1) < 0
        zc(end+1) = interp1([D1(k), D1(k+1)], [C(k), C(k+1)], 0);
    end
end
zc = sort(zc);
end

function s = fmt_zeros(v)
s = strtrim(sprintf('%.3f ', v));
end

function add_panel_tag(ax, tag)
text(ax, 0.02, 0.98, tag, 'Units', 'normalized', ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', ...
    'FontWeight', 'bold', 'FontSize', 12, 'FontName', 'Arial');
end

function plot_d1_panel(ax, x, D1, col, xlim_plot)
axes(ax); hold on;
plot(x, D1, '-', 'Color', col, 'LineWidth', 1.5);
mark_equilibria(ax, x, D1);
yline(0, 'k--', 'LineWidth', 0.8);
grid on; box on; ylabel('drift f(x) [1/min]'); xlim(xlim_plot);
end

function plot_d2_panel(ax, x, D2, col, xlim_plot)
axes(ax); hold on;
plot(x, D2, '-', 'Color', col, 'LineWidth', 1.5);
grid on; box on; ylabel('diffusion \lambda^2(x) [1/min]'); xlim(xlim_plot);
ok = isfinite(D2) & x >= xlim_plot(1) & x <= xlim_plot(2);
ylim(ax, [min(min(D2(ok)), 0), max(D2(ok)) * 1.12]);
end

function plot_density_panel(ax, x, pdf_data, pdf_model, col_data, col_model, xlim_plot)
axes(ax); hold on;
plot(x, pdf_data, '-', 'Color', col_data, 'LineWidth', 1.6);
plot(x, pdf_model, '-', 'Color', col_model, 'LineWidth', 1.4);
grid on; box on; ylabel('PDF'); xlabel('standardized level b_t/s_t'); xlim(xlim_plot);
legend({'Data', 'Levy model'}, 'Location', 'northeast', 'Box', 'off');
end

function mark_equilibria(ax, C, D1)
for x0 = equilibria_by_slope(C, D1, -1)
    plot(ax, x0, 0, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 4);
end
for x0 = equilibria_by_slope(C, D1, +1)
    plot(ax, x0, 0, 'ko', 'MarkerFaceColor', 'w', 'MarkerSize', 4);
end
end

function xs = equilibria_by_slope(C, D1, want_sign)
xs = [];
for k = 1:numel(D1)-1
    if ~isfinite(D1(k)) || ~isfinite(D1(k+1)), continue; end
    if D1(k)*D1(k+1) < 0
        x0 = interp1([D1(k), D1(k+1)], [C(k), C(k+1)], 0);
        sl = (interp1(C, D1, x0+0.02, 'linear', 'extrap') - interp1(C, D1, x0-0.02, 'linear', 'extrap')) / 0.04;
        if sign(sl) == want_sign, xs(end+1) = x0; end
    end
end
xs = unique(xs);
end

function p = normalized_kde(x, x_grid)
p = ksdensity(x(isfinite(x(:))), x_grid);
p = p / trapz(x_grid, p);
end

function x_keep = simulate_levy_series(C, D1, D2, alpha, beta, sigma, dt, n_burn, n_keep, x0, bounds)
n_total = n_burn + n_keep;
x = zeros(n_total, 1);
x(1) = min(max(x0, bounds(1)), bounds(2));
C = C(:).'; D1 = D1(:).'; D2 = D2(:).';
v = isfinite(C) & isfinite(D1) & isfinite(D2);
Cq = C(v); D1q = D1(v); D2q = D2(v);
for t = 2:n_total
    xp = x(t-1);
    f = interp1(Cq, D1q, xp, 'linear', 'extrap');
    d2 = max(interp1(Cq, D2q, xp, 'linear', 'extrap'), 1e-8);
    dW = sqrt(d2*dt) * randn();
    dL = sigma * (dt^(1/alpha)) * stblrnd(alpha, beta, 1, 0);
    x_raw = xp + f*dt + dW + dL;
    % Project an overshoot to the endpoint it crossed.
    x(t) = min(max(x_raw, bounds(1)), bounds(2));
end
x_keep = x(n_burn+1:end);
end
