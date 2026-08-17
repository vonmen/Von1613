%% survival.m — Survival + FPT density + MET (Levy, Low/High)

clear; clc; close all;
tic; rng(18);

script_dir = fileparts(mfilename('fullpath'));
data_dir = fullfile(script_dir, 'data');
addpath(script_dir);

series_mat_file = fullfile(data_dir, 'Lake_Mendota_author_case2_r4_clip_for_levy.mat');
c_levy_file = fullfile(data_dir, 'Lake_Mendota_author_case2_C_levy.mat');
d1_levy_file = fullfile(data_dir, 'Lake_Mendota_author_case2_D1_levy.mat');
d2_levy_file = fullfile(data_dir, 'Lake_Mendota_author_case2_D2_levy.mat');
levy_param_file = fullfile(data_dir, 'Lake_Mendota_author_case2_Levy_Params.mat');

dt = 1.0;
T_max_low = 7000;
T_xlim_low = 4000;
T_max_high = 2500;
N_surv = 100000;
N_met_per_x = 12000;
N_met_x = 80;
pdf_bin_dt = 5;
pdf_smooth_min = 90;
pdf_zero_onset_bins = 2;

col_by_state = [0.13, 0.47, 0.71; 0.78, 0.28, 0.14];
fill_alpha = 0.18;

Ss = load(series_mat_file, 'x_rarify4_clip', 'meta');
x_case2 = Ss.x_rarify4_clip(:).';
dt_obs_min = double(Ss.meta.rarify_stride);

pack_levy = build_levy_pack(c_levy_file, d1_levy_file, d2_levy_file, levy_param_file, dt_obs_min);
fprintf('Levy x1=%.3f x2=%.3f x3=%.3f | alpha=%.4f beta=%.4f sigma=%.4f(mat)\n', ...
    pack_levy.x1, pack_levy.x2, pack_levy.x3, pack_levy.alpha, pack_levy.beta, pack_levy.sigma_mat);

state_names = {'Low', 'High'};
T_max_by_state = [T_max_low, T_max_high];
T_xlim_by_state = [T_xlim_low, T_max_high];

R = struct();
for s = 1:2
    T_max = T_max_by_state(s);
    N_steps = round(T_max / dt);
    B = make_state_basin(pack_levy, state_names{s});
    [surv, fpt] = simulate_survival_by_pack(pack_levy, B, dt, N_steps, N_surv, ...
        pdf_bin_dt, pdf_smooth_min, pdf_zero_onset_bins);
    x_eval = linspace(B.x_met_lo, B.x_met_hi, N_met_x);
    met = compute_met_by_pack(pack_levy, B, x_eval, dt, N_steps, N_met_per_x);
    met.weighted_MET = weighted_met_from_empirical_states(x_case2, B, met.x_eval, met.MET);
    R(s).surv = surv;
    R(s).fpt = fpt;
    R(s).met = met;
    fprintf('%s | T_max=%g escape=%.2f%% MET=%.1f min weightedMET=%.1f min | peak=%.0f min\n', ...
        state_names{s}, T_max, 100*fpt.escape_frac, fpt.MET, met.weighted_MET, surv.t_peak);
end

fig = figure('Color', 'w', 'Position', [40, 40, 1000, 580], 'Name', 'Lake case2 LowHigh Levy');
tlo = tiledlayout(fig, 3, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
col_titles = {'Low phycocyanin state', 'High phycocyanin state'};
labels = 'ABCDEF';

for c = 1:2
    t_axis = T_xlim_by_state(c);
    col_line = col_by_state(c, :);
    S = R(c).surv;

    ax1 = nexttile(tlo, c); hold(ax1, 'on'); grid(ax1, 'on'); box(ax1, 'on');
    title(ax1, col_titles{c}, 'FontWeight', 'normal', 'FontSize', 11);
    yline(ax1, 0.3, 'k--', 'LineWidth', 1.0, 'HandleVisibility', 'off');
    fill(ax1, [S.t_plot(:); flipud(S.t_plot(:))], [S.S_plot(:); zeros(numel(S.S_plot),1)], ...
        col_line, 'FaceAlpha', fill_alpha, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    plot(ax1, S.t_plot, S.S_plot, '-', 'Color', col_line, 'LineWidth', 1.4);
    if c == 1, xlim(ax1, [0, 4000]); xticks(ax1, [0, 1000, 2000, 3000, 4000]); else, xlim(ax1, [0, t_axis]); end
    ylim(ax1, [0, 1.05]); yticks(ax1, [0, 0.3, 0.6, 1.0]);
    xlabel(ax1, 'Time (min)');
    if c == 1, ylabel(ax1, 'Survival probability $S(t)$', 'Interpreter', 'latex'); end
    style_ax(ax1); add_panel_tag(ax1, labels(c));

    ax2 = nexttile(tlo, 2 + c); hold(ax2, 'on'); grid(ax2, 'on'); box(ax2, 'on');
    fill(ax2, [S.t_pdf_vis(:); flipud(S.t_pdf_vis(:))], [S.pdf_vis(:); zeros(numel(S.pdf_vis),1)], ...
        col_line, 'FaceAlpha', fill_alpha, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    plot(ax2, S.t_pdf_vis, S.pdf_vis, '-', 'Color', col_line, 'LineWidth', 1.4);
    if c == 1, xlim(ax2, [0, 4000]); xticks(ax2, [0, 1000, 2000, 3000, 4000]); else, xlim(ax2, [0, t_axis]); end
    ylim(ax2, [0, max(1e-6, 1.22*max(S.pdf_vis))]);
    xline(ax2, S.t_peak, '--', 'Color', col_line, 'LineWidth', 1.3);
    tx = S.t_peak + max(0.04 * diff(ax2.XLim), 25);
    text(ax2, tx, max(S.pdf_vis), sprintf('%d min', round(S.t_peak)), ...
        'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle', ...
        'FontSize', 11, 'FontWeight', 'bold', 'Color', col_line, ...
        'BackgroundColor', 'w', 'EdgeColor', col_line, 'LineWidth', 0.9, 'Margin', 3);
    xlabel(ax2, 'Time (min)');
    if c == 1, ylabel(ax2, 'Density of exit time'); end
    style_ax(ax2); add_panel_tag(ax2, labels(2 + c));

    ax3 = nexttile(tlo, 4 + c); hold(ax3, 'on'); grid(ax3, 'on'); box(ax3, 'on');
    plot(ax3, R(c).met.x_eval, R(c).met.MET, '-', 'Color', col_line, 'LineWidth', 1.5);
    xlim(ax3, [min(R(c).met.x_eval), max(R(c).met.x_eval)]);
    ylim(ax3, [0, 1.08*max(R(c).met.MET)]);
    xlabel(ax3, 'Phycocyanin state');
    if c == 1, ylabel(ax3, 'MET [min]'); end
    style_ax(ax3); add_panel_tag(ax3, labels(4 + c));
end

fprintf('Done in %.1f s.\n', toc);

function pack = build_levy_pack(c_file, d1_file, d2_file, levy_file, dt_obs_min)
Sc = load(c_file, 'C_levy_lake_author');
S1 = load(d1_file, 'D1_levy_lake_author');
S2 = load(d2_file, 'D2_levy_lake_author');
Sl = load(levy_file, 'levy_params');

C = Sc.C_levy_lake_author(:).';
D1_mat = S1.D1_levy_lake_author(:).';
D2_mat = S2.D2_levy_lake_author(:).';
alpha = Sl.levy_params.alpha;
beta = Sl.levy_params.beta;
sigma_mat = Sl.levy_params.sigma;

D1_min = D1_mat / dt_obs_min;
D2_min = max(D2_mat / dt_obs_min, 1e-8);
sigma = sigma_mat / (dt_obs_min^(1/alpha));
c_min = min(C); c_max = max(C);
GetDrift = @(xv) interp1(C, D1_min, min(max(xv, c_min), c_max), 'linear', 'extrap');
GetDiff = @(xv) max(interp1(C, D2_min, min(max(xv, c_min), c_max), 'linear', 'extrap'), 1e-8);

zc = find_d1_zero_crossings(C, D1_mat);
pack = struct('GetDrift', GetDrift, 'GetDiff', GetDiff, ...
    'x1', zc(1), 'x2', zc(2), 'x3', zc(3), ...
    'c_min', c_min, 'c_max', c_max, ...
    'alpha', alpha, 'beta', beta, 'sigma', sigma, 'sigma_mat', sigma_mat);
end

function B = make_state_basin(pack, state_name)
if strcmpi(state_name, 'Low')
    B = struct('name', 'Low', 'bc_mode', 'left_reflect_right_absorb', ...
        'x_left_refl', pack.c_min, 'x_right_abs', pack.x2, ...
        'x_start', pack.x1, 'x_met_lo', pack.c_min, 'x_met_hi', pack.x2);
else
    B = struct('name', 'High', 'bc_mode', 'left_absorb_right_reflect', ...
        'x_left_abs', pack.x2, 'x_right_refl', pack.c_max, ...
        'x_start', pack.x3, 'x_met_lo', pack.x2, 'x_met_hi', pack.c_max);
end
end

function [surv, fpt] = simulate_survival_by_pack(pack, B, dt, N_steps, N_surv, ...
    bin_dt, smooth_min, zero_onset_bins)
X = B.x_start * ones(N_surv, 1);
alive = true(N_surv, 1);
time_escape = nan(N_surv, 1);
for step = 1:N_steps
    idx = find(alive);
    if isempty(idx), break; end
    Xc = X(idx);
    Xn = euler_levy_step(Xc, pack.GetDrift, pack.GetDiff, pack.alpha, pack.beta, pack.sigma, dt);
    [Xn, esc] = apply_basin_boundaries(Xn, B);
    if any(esc)
        time_escape(idx(esc)) = step * dt;
        alive(idx(esc)) = false;
    end
    X(idx(~esc)) = Xn(~esc);
end
[surv, fpt] = build_survival_density_from_times(time_escape, dt, N_steps, ...
    bin_dt, smooth_min, zero_onset_bins);
end

function met = compute_met_by_pack(pack, B, x_eval, dt, N_steps, N_per)
X = repmat(x_eval(:).', N_per, 1);
alive = true(size(X));
T = nan(size(X));
escaped0 = is_outside_mixed_start(X, B);
T(escaped0) = 0;
alive(escaped0) = false;
for step = 1:N_steps
    t_curr = step * dt;
    idx = find(alive);
    if isempty(idx), break; end
    Xc = X(idx);
    Xn = euler_levy_step(Xc, pack.GetDrift, pack.GetDiff, pack.alpha, pack.beta, pack.sigma, dt);
    [Xn, esc] = apply_basin_boundaries(Xn, B);
    if any(esc)
        T(idx(esc)) = t_curr;
        alive(idx(esc)) = false;
    end
    X(idx(~esc)) = Xn(~esc);
end
T_max = N_steps * dt;
T(isnan(T)) = T_max;
MET_raw = mean(T, 1);
w = adaptive_odd_window(numel(MET_raw), 15, 5);
if w > 3, MET_raw = smoothdata(MET_raw, 'sgolay', w); end
met = struct('x_eval', x_eval(:), 'MET', MET_raw(:));
end

function [surv, fpt] = build_survival_density_from_times(time_escape, dt, N_steps, ...
    bin_dt, smooth_min, zero_onset_bins)
T_max = N_steps * dt;
escaped = ~isnan(time_escape);
time_filled = time_escape;
time_filled(~escaped) = T_max;
valid_times = time_escape(escaped);

[cdf_vals, t_cdf] = ecdf(time_filled);
S_prob = 1 - cdf_vals;
[tu, iu] = unique(t_cdf, 'last');
Su = S_prob(iu);
if tu(1) > 0
    tu = [0; tu(:)]; Su = [1; Su(:)];
else
    tu(1) = 0; Su(1) = 1;
end

t_uniform = (0:dt:T_max).';
S_raw = interp1(tu, Su, t_uniform, 'pchip', 'extrap');
S_raw(t_uniform > tu(end)) = Su(end);
S_raw = min(max(S_raw, 0), 1);
w_s = adaptive_odd_window(numel(S_raw), 101, 5);
if w_s > 3, S_smooth = sgolayfilt(S_raw, 3, w_s); else, S_smooth = S_raw; end
S_smooth = min(max(S_smooth, 0), 1);
S_smooth(1) = 1;
S_smooth = flipud(cummax(flipud(S_smooth(:)))).';

t_pdf = (0:bin_dt:T_max).';
pdf_bins = ksdensity(valid_times, t_pdf, 'Support', 'positive');
pdf_bins = max(pdf_bins(:), 0);
w_pdf = adaptive_odd_window(numel(pdf_bins), 2*round(smooth_min/bin_dt)+1, 9);
if w_pdf > 3, pdf_bins = smoothdata(pdf_bins, 'gaussian', w_pdf); end
pdf_bins = max(pdf_bins, 0);
pdf_bins(1:(zero_onset_bins+1)) = 0;
pdf_vis = pdf_bins / trapz(t_pdf, pdf_bins);
pdf_vis(1) = 0;
pdf_vis(2:(1+zero_onset_bins)) = 0;
[~, idp] = max(pdf_vis);
t_peak = t_pdf(idp);

surv = struct('t_plot', t_uniform, 'S_plot', S_smooth, 't_pdf_vis', t_pdf, ...
    'pdf_vis', pdf_vis, 't_peak', t_peak);
fpt = struct('MET', mean(valid_times), 'escape_frac', mean(escaped));
end

function Xn = euler_levy_step(Xc, GetDrift, GetDiff, alpha, beta, sigma, dt)
dW = sqrt(GetDiff(Xc) * dt) .* randn(numel(Xc), 1);
Sn = stblrnd(alpha, beta, 1, 0, numel(Xc), 1);
Sn(abs(Sn) > 1e4) = 0;
Xn = Xc + GetDrift(Xc) * dt + dW + sigma * (dt^(1/alpha)) .* Sn;
end

function [X_out, escaped] = apply_basin_boundaries(X_in, B)
if strcmp(B.bc_mode, 'left_reflect_right_absorb')
    X_out = apply_left_mirror_reflection(X_in, B.x_left_refl);
    escaped = X_out >= B.x_right_abs;
else
    X_out = apply_right_mirror_reflection(X_in, B.x_right_refl);
    escaped = X_out <= B.x_left_abs;
end
end

function out = is_outside_mixed_start(X, B)
if strcmp(B.bc_mode, 'left_reflect_right_absorb')
    out = X >= B.x_right_abs;
else
    out = X <= B.x_left_abs;
end
end

function X_ref = apply_left_mirror_reflection(X, a)
X_ref = X; below = X_ref < a;
while any(below)
    X_ref(below) = 2*a - X_ref(below);
    below = X_ref(below) < a;
end
end

function X_ref = apply_right_mirror_reflection(X, b)
X_ref = X; above = X_ref > b;
while any(above)
    X_ref(above) = 2*b - X_ref(above);
    above = X_ref(above) > b;
end
end

function zc = find_d1_zero_crossings(C, D1v)
valid = isfinite(C) & isfinite(D1v);
C = C(valid); D1v = D1v(valid);
zc = [];
for k = 1:numel(D1v)-1
    if D1v(k) * D1v(k+1) < 0
        zc(end+1) = interp1([D1v(k), D1v(k+1)], [C(k), C(k+1)], 0);
    end
end
zc = sort(zc);
end

function w_met = weighted_met_from_empirical_states(x_series, B, x_eval, MET_curve)
x = x_series(isfinite(x_series(:)));
xb = x(x >= B.x_met_lo & x <= B.x_met_hi);
met_samples = interp1(x_eval, MET_curve, xb, 'linear', 'extrap');
w_met = mean(met_samples, 'omitnan');
end

function w = adaptive_odd_window(n, w_target, w_min)
w = min(w_target, max(n, 1));
if mod(w, 2) == 0, w = w - 1; end
w = max(w, w_min);
if w > n, w = n - mod(n+1, 2); end
if w < 1, w = 1; end
end

function style_ax(ax)
set(ax, 'FontName', 'Arial', 'FontSize', 10, 'LineWidth', 0.8, 'TickDir', 'out');
end

function add_panel_tag(ax, tag)
text(ax, 0.02, 0.98, ['(' tag ')'], 'Units', 'normalized', ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', ...
    'FontWeight', 'bold', 'FontSize', 12, 'FontName', 'Arial');
end
