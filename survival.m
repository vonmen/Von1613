%% Survival.m ——————  Fig 4
clear; clc; close all;
tic; rng(18);

script_dir = fileparts(mfilename('fullpath'));
data_dir   = fullfile(script_dir, 'data');
out_dir    = fullfile(script_dir, 'figures_out');
if ~isfolder(out_dir), mkdir(out_dir); end
addpath(script_dir);

series_file  = fullfile(data_dir, 'Lake_Mendota_author_case2_r4_clip_for_levy.mat');
c_levy_file  = fullfile(data_dir, 'Lake_Mendota_author_case2_C_levy.mat');
d1_levy_file = fullfile(data_dir, 'Lake_Mendota_author_case2_D1_levy.mat');
d2_levy_file = fullfile(data_dir, 'Lake_Mendota_author_case2_D2_levy.mat');
levy_file    = fullfile(data_dir, 'Lake_Mendota_author_case2_Levy_Params.mat');

dt = 1.0;
T_max_low = 7000;
T_max_high = 2500;
T_xlim_low = 4000;
N_surv = 100000;
N_met_per_x = 12000;
N_met_x = 80;
pdf_bin_dt = 5;
pdf_smooth_min = 90;
pdf_zero_onset_bins = 2;

Ss = load(series_file, 'x_rarify4_clip', 'meta');
x_series = Ss.x_rarify4_clip(:).';
dt_obs = double(Ss.meta.rarify_stride);

pack_levy = build_levy_pack(c_levy_file, d1_levy_file, d2_levy_file, levy_file, dt_obs);
fprintf('Lévy: x1=%.3f  x2=%.3f  x3=%.3f | alpha=%.4f  beta=%.4f  sigma=%.4f\n', ...
    pack_levy.x1, pack_levy.x2, pack_levy.x3, ...
    pack_levy.alpha, pack_levy.beta, pack_levy.sigma_mat);

state_names = {'Low', 'High'};
T_max_by_state = [T_max_low, T_max_high];
R = struct();
for s = 1:2
    T_max = T_max_by_state(s);
    N_steps = round(T_max / dt);
    B = make_state_basin(pack_levy, state_names{s});

    [surv, fpt] = simulate_survival(pack_levy, B, dt, N_steps, N_surv, ...
        pdf_bin_dt, pdf_smooth_min, pdf_zero_onset_bins);

    x_eval = linspace(B.x_met_lo, B.x_met_hi, N_met_x);
    met = compute_met(pack_levy, B, x_eval, dt, N_steps, N_met_per_x);
    met.weighted_MET = weighted_met_from_states(x_series, B, met.x_eval, met.MET);

    R(s).surv = surv;
    R(s).fpt = fpt;
    R(s).met = met;
    fprintf('%s: escape=%.2f%%  MET=%.1f min  weightedMET=%.1f min  peak=%.0f min\n', ...
        state_names{s}, 100*fpt.escape_frac, fpt.MET, met.weighted_MET, surv.t_peak);
end

[t_obs, f_obs] = observed_sojourn_density(series_file, pack_levy.x2);

draw_fig4(R, pack_levy, t_obs, f_obs, out_dir);
fprintf('Fig. 4 saved to %s  (%.1f s)\n', out_dir, toc);

function pack = build_levy_pack(c_file, d1_file, d2_file, levy_file, dt_obs)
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

D1_min = D1_mat / dt_obs;
D2_min = max(D2_mat / dt_obs, 1e-8);
sigma = sigma_mat / (dt_obs^(1/alpha));
c_min = min(C);
c_max = max(C);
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
    B = struct('bc_mode', 'left_project_right_absorb', ...
        'x_left_proj', pack.c_min, 'x_right_abs', pack.x2, ...
        'x_start', pack.x1, 'x_met_lo', pack.c_min, 'x_met_hi', pack.x2);
else
    B = struct('bc_mode', 'left_absorb_right_project', ...
        'x_left_abs', pack.x2, 'x_right_proj', pack.c_max, ...
        'x_start', pack.x3, 'x_met_lo', pack.x2, 'x_met_hi', pack.c_max);
end
end

function [surv, fpt] = simulate_survival(pack, B, dt, N_steps, N_surv, ...
    bin_dt, smooth_min, zero_onset_bins)
X = B.x_start * ones(N_surv, 1);
alive = true(N_surv, 1);
time_escape = nan(N_surv, 1);
for step = 1:N_steps
    idx = find(alive);
    if isempty(idx), break; end
    Xn = euler_levy_step(X(idx), pack.GetDrift, pack.GetDiff, ...
        pack.alpha, pack.beta, pack.sigma, dt);
    [Xn, esc] = apply_basin_boundaries(Xn, B);
    if any(esc)
        time_escape(idx(esc)) = step * dt;
        alive(idx(esc)) = false;
    end
    X(idx(~esc)) = Xn(~esc);
end
[surv, fpt] = build_survival_density(time_escape, dt, N_steps, ...
    bin_dt, smooth_min, zero_onset_bins);
end

function met = compute_met(pack, B, x_eval, dt, N_steps, N_per)
X = repmat(x_eval(:).', N_per, 1);
alive = true(size(X));
T = nan(size(X));
outside = is_outside_start(X, B);
T(outside) = 0;
alive(outside) = false;
for step = 1:N_steps
    idx = find(alive);
    if isempty(idx), break; end
    Xn = euler_levy_step(X(idx), pack.GetDrift, pack.GetDiff, ...
        pack.alpha, pack.beta, pack.sigma, dt);
    [Xn, esc] = apply_basin_boundaries(Xn, B);
    if any(esc)
        T(idx(esc)) = step * dt;
        alive(idx(esc)) = false;
    end
    X(idx(~esc)) = Xn(~esc);
end
T(isnan(T)) = N_steps * dt;
MET = mean(T, 1);
w = adaptive_odd_window(numel(MET), 15, 5);
if w > 3, MET = smoothdata(MET, 'sgolay', w); end
met = struct('x_eval', x_eval(:), 'MET', MET(:));
end

function [surv, fpt] = build_survival_density(time_escape, dt, N_steps, ...
    bin_dt, smooth_min, zero_onset_bins)
T_max = N_steps * dt;
escaped = ~isnan(time_escape);
time_filled = time_escape;
time_filled(~escaped) = T_max;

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

valid_times = time_escape(escaped);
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

surv = struct('t_plot', t_uniform, 'S_plot', S_smooth, 't_pdf_vis', t_pdf, ...
    'pdf_vis', pdf_vis, 't_peak', t_pdf(idp));
fpt = struct('MET', mean(valid_times), 'escape_frac', mean(escaped));
end

function Xn = euler_levy_step(Xc, GetDrift, GetDiff, alpha, beta, sigma, dt)
dW = sqrt(GetDiff(Xc) * dt) .* randn(numel(Xc), 1);
Sn = stblrnd(alpha, beta, 1, 0, numel(Xc), 1);
Sn(abs(Sn) > 1e4) = 0;
Xn = Xc + GetDrift(Xc) * dt + dW + sigma * (dt^(1/alpha)) .* Sn;
end

function [X_out, escaped] = apply_basin_boundaries(X_raw, B)
X_out = X_raw;
% Detect threshold crossings before projecting surviving proposals.
if strcmp(B.bc_mode, 'left_project_right_absorb')
    escaped = X_raw >= B.x_right_abs;
    X_out(~escaped) = max(X_raw(~escaped), B.x_left_proj);
else
    escaped = X_raw <= B.x_left_abs;
    X_out(~escaped) = min(X_raw(~escaped), B.x_right_proj);
end
end

function out = is_outside_start(X, B)
if strcmp(B.bc_mode, 'left_project_right_absorb')
    out = X >= B.x_right_abs;
else
    out = X <= B.x_left_abs;
end
end

function zc = find_d1_zero_crossings(C, D1v)
valid = isfinite(C) & isfinite(D1v);
C = C(valid); D1v = D1v(valid);
zc = [];
for k = 1:numel(D1v)-1
    if D1v(k) * D1v(k+1) < 0
        zc(end+1) = interp1([D1v(k), D1v(k+1)], [C(k), C(k+1)], 0); %#ok<AGROW>
    end
end
zc = sort(zc);
end

function w_met = weighted_met_from_states(x_series, B, x_eval, MET_curve)
x = x_series(isfinite(x_series(:)));
xb = x(x >= B.x_met_lo & x <= B.x_met_hi);
w_met = mean(interp1(x_eval, MET_curve, xb, 'linear', 'extrap'), 'omitnan');
end

function w = adaptive_odd_window(n, w_target, w_min)
w = min(w_target, max(n, 1));
if mod(w, 2) == 0, w = w - 1; end
w = max(w, w_min);
if w > n, w = n - mod(n+1, 2); end
if w < 1, w = 1; end
end

function [t_out, f_out] = observed_sojourn_density(series_file, xu)
Sd = load(series_file, 'x_rarify4_clip', 'meta');
x = Sd.x_rarify4_clip(:);
dt = double(Sd.meta.rarify_stride);
[lo, hi] = sojourn_runs(x, dt, xu - 1.10, xu + 0.70);
t = (0:5:1800)';
t_out = {t, t};
f_out = {pdf(fitdist(lo(:), 'lognormal'), t), pdf(fitdist(hi(:), 'lognormal'), t)};
end

function [lo, hi] = sojourn_runs(x, dt, lo_thr, hi_thr)
fin = isfinite(x);
runs = zeros(0, 2);
i = 1; n = numel(x);
while i <= n
    if ~fin(i), i = i + 1; continue; end
    j = i;
    while j + 1 <= n && fin(j+1), j = j + 1; end
    runs(end+1, :) = [i, j];
    i = j + 1;
end
lo = []; hi = [];
for r = 1:size(runs, 1)
    seg = x(runs(r,1):runs(r,2));
    s = 0; k0 = 1;
    for k = 1:numel(seg)
        v = seg(k);
        if v < lo_thr, nw = -1;
        elseif v > hi_thr, nw = 1;
        else, nw = s; end
        if nw ~= s
            if s ~= 0 && k > k0
                if s < 0, lo(end+1) = (k-k0)*dt;
                else,     hi(end+1) = (k-k0)*dt;
                end
            end
            s = nw; k0 = k;
        end
    end
end
end

function draw_fig4(R, pack_levy, t_obs, f_obs, out_dir)
col_state = [0.13, 0.47, 0.71; 0.78, 0.28, 0.14];
col_data  = [0.6350, 0.0780, 0.1840];
col_model = [0.0000, 0.4470, 0.7410];
fill_alpha = 0.18;
titles = {'Low phycocyanin state', 'High phycocyanin state'};
labels = 'ABCDEF';
T_xlim = [4000, 2500];
x0_by_state = [pack_levy.x1, pack_levy.x3];

tg = (0:5:1800)';
dm = zeros(numel(tg), 2);
for c = 1:2
    dm(:, c) = interp1(R(c).surv.t_pdf_vis, R(c).surv.pdf_vis, tg, 'pchip', 'extrap');
end
dd = zeros(numel(tg), 2);
for c = 1:2
    dd(:, c) = interp1(t_obs{c}, f_obs{c}, tg, 'pchip', 'extrap');
end
dm = max(dm, 0); dd = max(dd, 0);
[~, ipk] = max(dm);
t_peak_model = tg(ipk);
[~, ipk_data] = max(dd);
t_peak_data = tg(ipk_data);

fig = figure('Color', 'w', 'Position', [40, 40, 1000, 620], 'Name', 'Fig4');
tlo = tiledlayout(fig, 3, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

for c = 1:2
    col_line = col_state(c, :);
    S = R(c).surv;

    % ---- A/B: survival probability ----
    ax1 = nexttile(tlo, c); hold(ax1, 'on'); grid(ax1, 'on'); box(ax1, 'on');
    title(ax1, titles{c}, 'FontWeight', 'normal', 'FontSize', 11);
    S1000 = interp1(S.t_plot, S.S_plot, 1000);
    yline(ax1, S1000, ':', 'Color', [0.20 0.20 0.20], 'LineWidth', 2.0, 'HandleVisibility','off');
    fill(ax1, [S.t_plot(:); flipud(S.t_plot(:))], ...
        [S.S_plot(:); zeros(numel(S.S_plot),1)], col_line, ...
        'FaceAlpha', fill_alpha, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    plot(ax1, S.t_plot, S.S_plot, '-', 'Color', col_line, 'LineWidth', 1.4);
    plot(ax1, 1000, S1000, 'o', 'MarkerSize', 6, 'MarkerFaceColor', col_line, ...
        'MarkerEdgeColor', 'k', 'LineWidth', 0.6, 'HandleVisibility', 'off');
    xlim(ax1, [0, T_xlim(c)]);
    if c == 1, xticks(ax1, [0, 1000, 2000, 3000, 4000]);
    else, xticks(ax1, [0, 500, 1000, 1500, 2000, 2500]); end
    ylim(ax1, [0, 1.05]);
    xlabel(ax1, 'Time (min)');
    if c == 1, ylabel(ax1, 'Survival probability $S(t)$', 'Interpreter', 'latex'); end
    style_ax(ax1); panel_tag(ax1, labels(c));

    % ---- C/D: exit-time densities ----
    ax2 = nexttile(tlo, 2 + c); hold(ax2, 'on'); grid(ax2, 'on'); box(ax2, 'on');
    i0m = find(dm(:, c) > 0, 1); if isempty(i0m), i0m = 1; end
    i0d = find(dd(:, c) > 0, 1); if isempty(i0d), i0d = 1; end
    ym = dm(:, c);  ym(1:i0m-1) = ym(i0m);
    yd = dd(:, c);  yd(1:i0d-1) = yd(i0d);
    h1 = plot(ax2, tg, ym, '-', 'Color', col_model, 'LineWidth', 1.5);
    h2 = plot(ax2, tg, yd, '-', 'Color', col_data,  'LineWidth', 1.5);
    yl2 = 1.18 * max([ym(:); yd(:)]);
    xline(ax2, t_peak_model(c), '--', 'Color', col_model, 'LineWidth', 0.9, ...
        'HandleVisibility', 'off');
    xline(ax2, t_peak_data(c), '--', 'Color', col_data, 'LineWidth', 0.9, ...
        'HandleVisibility', 'off');
    text(ax2, t_peak_model(c) + 60, 0.92*yl2, sprintf('%.0f min', t_peak_model(c)), ...
        'FontName','Arial','FontSize',9,'Color',col_model,'BackgroundColor','w', ...
        'EdgeColor',col_model,'LineWidth',0.6,'Margin',2,'VerticalAlignment','middle');
    text(ax2, t_peak_data(c)+60, 0.78*yl2, sprintf('%.0f min',t_peak_data(c)), 'FontSize',9,'Color',col_data,'BackgroundColor','w');
    xlim(ax2, [0 1800]); xticks(ax2, 0:300:1800); ylim(ax2, [0 yl2]);
    ylabel(ax2, 'Density [1/min]');
    legend([h1 h2], {'model', 'data'}, 'Location', 'northeast', 'Box', 'off', ...
        'FontName', 'Arial', 'FontSize', 9);
    xlabel(ax2, 'Time (min)');
    style_ax(ax2); panel_tag(ax2, labels(2 + c));

    % ---- E/F: mean exit time ----
    ax3 = nexttile(tlo, 4 + c); hold(ax3, 'on'); grid(ax3, 'on'); box(ax3, 'on');
    plot(ax3, R(c).met.x_eval, R(c).met.MET, '-', 'Color', col_line, 'LineWidth', 1.5);
    xlim(ax3, [min(R(c).met.x_eval), max(R(c).met.x_eval)]);
    xL_ax = min(R(c).met.x_eval); xR_ax = max(R(c).met.x_eval);
    ylim(ax3, [0, 1.08*max(R(c).met.MET)]);
    xline(ax3, x0_by_state(c), ':', 'Color', col_line, 'LineWidth', 1.0, ...
        'HandleVisibility', 'off');
    text(ax3, x0_by_state(c) + 0.08*(xR_ax-xL_ax), 0.80*max(R(c).met.MET), ...
        sprintf('initial state $x_0$ = %.2f', x0_by_state(c)), ...
        'Interpreter', 'latex', 'FontSize', 9, 'Color', col_line);
    y_model = interp1(R(c).met.x_eval, R(c).met.MET, x0_by_state(c), 'linear', 'extrap');
    hm = plot(ax3, x0_by_state(c), y_model, 'o', 'MarkerSize', 8, ...
        'MarkerFaceColor', col_model, 'MarkerEdgeColor', 'k', 'LineWidth', 0.6);
    hd = plot(ax3, x0_by_state(c), R(c).met.weighted_MET, 'o', 'MarkerSize', 8, ...
        'MarkerFaceColor', col_data, 'MarkerEdgeColor', 'k', 'LineWidth', 0.6);
    if c == 1
        legend([hm hd], {'model', 'data'}, 'Location', 'southwest', 'Box', 'off', ...
            'FontName', 'Arial', 'FontSize', 9);
    else
        legend([hm hd], {'model', 'data'}, 'Location', 'southeast', 'Box', 'off', ...
            'FontName', 'Arial', 'FontSize', 9);
    end
    xlabel(ax3, 'Phycocyanin state');
    if c == 1, ylabel(ax3, 'u(x)'); end
    style_ax(ax3); panel_tag(ax3, labels(4 + c));
end

ax_all = findall(fig, 'Type', 'axes');
for k = 1:numel(ax_all)
    try, ax_all(k).Toolbar.Visible = 'off'; catch, end
    try, disableDefaultInteractivity(ax_all(k)); catch, end
end
drawnow;
exportgraphics(fig, fullfile(out_dir, 'Fig4.png'), 'Resolution', 600);
exportgraphics(fig, fullfile(out_dir, 'Fig4.pdf'), 'ContentType', 'vector');
exportgraphics(fig, fullfile(out_dir, 'Fig4.eps'), 'ContentType', 'vector');

% ---- 保存后把图窗留在屏幕上（原来的 close(fig) 会让窗口一闪就消失）----
try
    set(fig, 'Visible', 'on');
    figure(fig);        % 提到最前，免得被编辑器/命令行窗口挡住
    drawnow;
catch
    % 无显示环境（如 matlab -batch）下忽略，文件已保存
end
end

function style_ax(ax)
ax.TickDir = 'in'; ax.FontName = 'Arial'; ax.FontSize = 9;
ax.Box = 'on'; ax.LineWidth = 0.7;
end

function panel_tag(ax, tag)
text(ax, 0.02, 0.98, tag, 'Units', 'normalized', ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', ...
    'FontWeight', 'bold', 'FontSize', 12, 'FontName', 'Arial');
end
