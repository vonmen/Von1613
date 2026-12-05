%% Figure 4. Survival, first-passage density, and mean exit time.

function survival
clc; close all;
tic; rng(18);

script_dir = fileparts(mfilename('fullpath'));
data_dir   = fullfile(script_dir, 'data');
out_dir    = fullfile(script_dir, 'figures_out');
if ~isfolder(out_dir), mkdir(out_dir); end
addpath(script_dir);

series_file  = fullfile(data_dir, 'Lake_Mendota_r4_clip.mat');
dt = 1.0;
T_max_low = 7000;
T_max_high = 2500;
N_surv = 100000;
N_met_per_x = 12000;
N_met_x = 80;
pdf_bin_dt = 5;
pdf_smooth_min = 90;
pdf_zero_onset_bins = 2;

%% Load the model and time step
Ss = load(series_file, 'x_rarify4_clip', 'meta');
dt_obs = double(Ss.meta.rarify_stride);

pack_levy = build_levy_pack(data_dir, dt_obs);
fprintf('Lévy: x1=%.3f  x2=%.3f  x3=%.3f | alpha=%.4f  beta=%.4f  sigma=%.4f\n', ...
    pack_levy.x1, pack_levy.x2, pack_levy.x3, ...
    pack_levy.alpha, pack_levy.beta, pack_levy.sigma_mat);

%% Simulate low- and high-state exits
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

    R(s).surv = surv;
    R(s).fpt = fpt;
    R(s).met = met;
    fprintf('%s: escape=%.2f%% MET=%.1f min peak=%.0f min\n', state_names{s}, 100*fpt.escape_frac, fpt.MET, surv.t_peak);
end


%% Plot and export Figure 4
draw_fig4(R, pack_levy, out_dir);
fprintf('Fig. 4 saved to %s  (%.1f s)\n', out_dir, toc);

end

%% Model setup and exit simulation
function pack = build_levy_pack(data_dir, dt_obs)
m=load_lake_coefficients(data_dir);
C=m.C; D1_mat=m.D1; D2_mat=m.D2;
alpha=m.alpha; beta=m.beta; sigma_mat=m.sigma;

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
time_escape = simulate_exits(pack,B,dt,N_steps,X);
[surv, fpt] = build_survival_density(time_escape, dt, N_steps, ...
    bin_dt, smooth_min, zero_onset_bins);
end

function met = compute_met(pack, B, x_eval, dt, N_steps, N_per)
X = repmat(x_eval(:).', N_per, 1);
T = simulate_exits(pack,B,dt,N_steps,X);
T(isnan(T)) = N_steps * dt;
MET = mean(T, 1);
w = adaptive_odd_window(numel(MET), 15, 5);
if w > 3, MET = smoothdata(MET, 'sgolay', w); end
met = struct('x_eval', x_eval(:), 'MET', MET(:));
end

function T = simulate_exits(pack,B,dt,N_steps,X)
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
        zc(end+1) = interp1([D1v(k), D1v(k+1)], [C(k), C(k+1)], 0);  
    end
end
zc = sort(zc);
end

function w = adaptive_odd_window(n, w_target, w_min)
w = min(w_target, max(n, 1));
if mod(w, 2) == 0, w = w - 1; end
w = max(w, w_min);
if w > n, w = n - mod(n+1, 2); end
if w < 1, w = 1; end
end

%% Figure layout
function draw_fig4(R, pack_levy, out_dir)
col_state = [0.13, 0.47, 0.71; 0.78, 0.28, 0.14];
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
dm = max(dm,0);
[~, ipk] = max(dm);
t_peak_model = tg(ipk);

fig = figure('Color', 'w', 'Position', [40, 40, 720, 518], 'Name', 'Fig4');
tlo = tiledlayout(fig, 3, 2, 'TileSpacing', 'compact', 'Padding', 'loose');

for c = 1:2
    col_line = col_state(c, :);
    S = R(c).surv;

    % ---- A/B: survival probability ----
    ax1 = nexttile(tlo, c); hold(ax1, 'on'); grid(ax1, 'on'); box(ax1, 'on');
    hT = title(ax1, titles{c}, 'FontWeight', 'normal', 'FontSize', 11);
    hT.Units = 'normalized'; hT.Position = [0.5, 1.12, 0];
    S1000 = interp1(S.t_plot, S.S_plot, 1000);
    fill(ax1, [S.t_plot(:); flipud(S.t_plot(:))], ...
        [S.S_plot(:); zeros(numel(S.S_plot),1)], 1 - fill_alpha*(1 - col_line), ...
        'EdgeColor', 'none', 'HandleVisibility', 'off');
    plot(ax1, S.t_plot, S.S_plot, '-', 'Color', col_line, 'LineWidth', 1.4);
    plot(ax1, [0 1000], [S1000 S1000], '--', 'Color', [0.20 0.20 0.20], ...
        'LineWidth', 1.0, 'HandleVisibility', 'off');
    plot(ax1, [1000 1000], [0 S1000], '--', 'Color', [0.20 0.20 0.20], ...
        'LineWidth', 1.0, 'HandleVisibility', 'off');
    fprintf('%s: S(1000)=%.4f\n', titles{c}, S1000);
    xlim(ax1, [0, T_xlim(c)]);
    if c == 1, xticks(ax1, [0, 1000, 2000, 3000, 4000]);
    else, xticks(ax1, [0, 500, 1000, 1500, 2000, 2500]); end
    ylim(ax1, [0, 1.05]);
    xlabel(ax1, 'Time (min)');
    ylabel(ax1, 'Survival probability S(t)');
    style_ax(ax1); panel_tag(ax1, labels(c));

    % ---- C/D: exit-time densities ----
    ax2 = nexttile(tlo, 2 + c); hold(ax2, 'on'); grid(ax2, 'on'); box(ax2, 'on');
    i0m = find(dm(:, c) > 0, 1); if isempty(i0m), i0m = 1; end
    ym = dm(:, c);  ym(1:i0m-1) = ym(i0m);
    plot(ax2, tg, ym, '-', 'Color', col_line, 'LineWidth', 1.5);
    yl2 = 1.18 * max(ym);
    ypk = interp1(tg, ym, t_peak_model(c));
    plot(ax2, [t_peak_model(c) t_peak_model(c)], [0 ypk], '--', ...
        'Color', col_line, 'LineWidth', 0.9, 'HandleVisibility', 'off');
    xlim(ax2, [0 1800]); ylim(ax2, [0 yl2]);
    xt = unique([t_peak_model(c), 600:300:1800]);
    xticks(ax2, xt);
    xl = arrayfun(@(v) sprintf('%.0f', v), xt, 'UniformOutput', false);
    xticklabels(ax2, xl);
    ax2.XAxis.TickLabelInterpreter = 'none';
    ylabel(ax2, 'Exit-time density');
    xlabel(ax2, 'Time (min)');
    style_ax(ax2); panel_tag(ax2, labels(2 + c));

    % ---- E/F: mean exit time ----
    ax3 = nexttile(tlo, 4 + c); hold(ax3, 'on'); grid(ax3, 'on'); box(ax3, 'on');
    plot(ax3, R(c).met.x_eval, R(c).met.MET, '-', 'Color', col_line, 'LineWidth', 1.5);
    xlim(ax3, [min(R(c).met.x_eval), max(R(c).met.x_eval)]);
    xL_ax = min(R(c).met.x_eval);
    ylim(ax3, [0, 1.08*max(R(c).met.MET)]);
    y_model = interp1(R(c).met.x_eval, R(c).met.MET, x0_by_state(c), 'linear', 'extrap');
    fprintf('%s: u(x0=%.4f)=%.2f | fpt.MET=%.2f\n', titles{c}, x0_by_state(c), y_model, R(c).fpt.MET);
    plot(ax3, [xL_ax x0_by_state(c)], [y_model y_model], '--', ...
        'Color', col_line, 'LineWidth', 1.0, 'HandleVisibility', 'off');
    plot(ax3, [x0_by_state(c) x0_by_state(c)], [0 y_model], '--', ...
        'Color', col_line, 'LineWidth', 1.0, 'HandleVisibility', 'off');
    if c == 1, xlabel(ax3, 'Low phycocyanin state'); else, xlabel(ax3, 'High phycocyanin state'); end
    ylabel(ax3, 'Mean exit time u(x)');
    style_ax(ax3); panel_tag(ax3, labels(4 + c));
end

ax_all = findall(fig, 'Type', 'axes');
for k = 1:numel(ax_all)
    try, ax_all(k).Toolbar.Visible = 'off'; catch, end
    try, disableDefaultInteractivity(ax_all(k)); catch, end
end
drawnow;

imageDir = out_dir;
if ~isfolder(imageDir), mkdir(imageDir); end
%% Uniform typography across figures (Arial; ticks 9 pt, labels 10 pt, panels 12 pt)
allAx = findall(fig,'Type','axes');
for a = allAx'
    set(a,'FontName','Arial','FontSize',9,'TickDir','in','LineWidth',0.8,'GridAlpha',1,'GridColor',[0.85 0.85 0.85]);
    if ~isempty(a.XLabel), set(a.XLabel,'FontName','Arial','FontSize',10); end
    if ~isempty(a.YLabel), set(a.YLabel,'FontName','Arial','FontSize',10); end
    if ~isempty(a.Title),  set(a.Title,'FontName','Arial','FontSize',11); end
end
for t = findall(fig,'Type','text')'
    set(t,'FontName','Arial');
end
for lg = findall(fig,'Type','legend')'
    set(lg,'FontName','Arial','FontSize',9);
end

exportgraphics(fig,fullfile(imageDir,'Fig4.png'),'Resolution',600);
exportgraphics(fig,fullfile(imageDir,'Fig4.eps'),'ContentType','vector');
exportgraphics(fig,fullfile(imageDir,'Fig4.tif'),'Resolution',600);
fig.PaperUnits = 'inches';
fig.PaperPosition = [0 0 7.500000 5.395833];
fig.PaperSize = [7.500000 5.395833];
print(fig,fullfile(imageDir,'Fig4.pdf'),'-dpdf','-painters');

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

%% Load saved coefficients
function model = load_lake_coefficients(dataDir)
prefix = fullfile(dataDir,'Lake_Mendota_');
grid = load([prefix 'C_levy.mat'],'C_levy','levy_km_meta');
drift = load([prefix 'D1_levy.mat'],'D1_levy');
diffusion = load([prefix 'D2_levy.mat'],'D2_levy');
params = load([prefix 'Levy_Params.mat'],'levy_params');
model = params.levy_params;
model.C = grid.C_levy;
model.D1 = drift.D1_levy;
model.D2 = diffusion.D2_levy;
model.xu = grid.levy_km_meta.zero_crossings(2);
end
