%% data.m — Figure 1 + case #2 series for Lévy pipeline

clc; close all;
data_dir = fullfile(fileparts(mfilename('fullpath')), 'data');
bga_csv = fullfile(data_dir, 'BGA_stdlevel_2011.csv');
case2_mat = fullfile(data_dir, 'Lake_Mendota_author_case2_r4_clip_for_levy.mat');

rarify_stride = 4;
L_state = -6.5;
R_state = 6.0;
dt = 1;
dt_unit = 'author_step';

%% Panel A — NTL-LTER phyco_rfu (2011, 1 min)
T = readtable(fullfile(data_dir, 'ntl129_3_v10_2011.csv'), 'VariableNamingRule', 'preserve');
T = T(T.year4 == 2011, :);
dt_obs = datetime(T.sampledate, 'InputFormat', 'yyyy-MM-dd') + duration(T.sampletime);
t_raw = day(dt_obs - datetime(2011, 1, 1), 'day') + 1 + ...
    hour(dt_obs)/24 + minute(dt_obs)/1440 + second(dt_obs)/86400;
x_raw = T.phyco_rfu;
ok = isfinite(t_raw) & isfinite(x_raw);
t_raw = t_raw(ok);
x_raw = x_raw(ok);

%% Panel B — DLM std level, rarify x4 + clip + save mat
A = readmatrix(bga_csv);
doy_raw = A(:, 2);
x_bga_raw = A(:, 3);
ok_bga = isfinite(doy_raw) & isfinite(x_bga_raw);
doy = doy_raw(ok_bga);
x = x_bga_raw(ok_bga);
idx = 1:rarify_stride:numel(x);
Age_day = doy(idx);
x_rarify4 = x(idx);
x_rarify4_clip = x_rarify4;
mask_outside = (x_rarify4_clip < L_state) | (x_rarify4_clip > R_state);
x_rarify4_clip(mask_outside) = NaN;
N = numel(x_rarify4_clip);
Age = (0:N-1)' * dt;

meta = struct('source_csv', bga_csv, 'rarify_stride', rarify_stride, ...
    'state_clip', [L_state, R_state], 'dt', dt, 'dt_unit', dt_unit, ...
    'n_rarify', N, 'n_clipped_to_nan', nnz(mask_outside), 'case_label', '#2 feasible set');

save(case2_mat, 'Age', 'Age_day', 'dt', 'dt_unit', 'x_rarify4_clip', 'x_rarify4', 'meta');
fprintf('Saved %s | N(rarify)=%d clipped=%d\n', case2_mat, N, nnz(mask_outside));

okp = isfinite(x_rarify4_clip);
t_proc = Age_day(okp);
x_proc = x_rarify4_clip(okp);

%% Plot Figure 1
t_lo = max(min(t_raw), min(t_proc));
t_hi = min(max(t_raw), max(t_proc));
in_raw = t_raw >= t_lo & t_raw <= t_hi;
in_proc = t_proc >= t_lo & t_proc <= t_hi;

col = [0, 0.4470, 0.7410];
fig = figure('Color', 'w', 'Position', [60, 40, 780, 400], 'Name', 'Lake Mendota');
tlo = tiledlayout(fig, 2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tlo, 'Lake Mendota', 'FontWeight', 'normal', 'FontName', 'Arial', 'FontSize', 12);

ax1 = nexttile(tlo, 1);
plot(ax1, t_raw(in_raw), x_raw(in_raw), '-', 'Color', col, 'LineWidth', 0.5);
style_panel(ax1, t_raw(in_raw), x_raw(in_raw), 'A', [t_lo, t_hi]);
ylabel(ax1, 'Phycocyanin (RFU)');

ax2 = nexttile(tlo, 2);
plot(ax2, t_proc(in_proc), x_proc(in_proc), '-', 'Color', col, 'LineWidth', 0.9);
style_panel(ax2, t_proc(in_proc), x_proc(in_proc), 'B', [t_lo, t_hi]);
xlabel(ax2, 'Time (day of year, 2011)');
ylabel(ax2, 'Standardized level');

% ---- export (added) ----
out_dir = fullfile(fileparts(mfilename('fullpath')),'figures_out');
if ~isfolder(out_dir), mkdir(out_dir); end
exportgraphics(fig, fullfile(out_dir,'Fig1.png'), 'Resolution', 600);
exportgraphics(fig, fullfile(out_dir,'Fig1.pdf'), 'ContentType','vector');
exportgraphics(fig, fullfile(out_dir,'Fig1.eps'), 'ContentType','vector');
fprintf('saved Fig1\n');


function style_panel(ax, t, x, label, t_win)
box(ax, 'on');
set(ax, 'TickDir', 'out', 'FontName', 'Arial', 'FontSize', 11, 'LineWidth', 0.8);
pad_t = 0.02 * (t_win(2) - t_win(1));
pad_x = 0.04 * max(max(x) - min(x), eps);
xlim(ax, [t_win(1) - pad_t, t_win(2) + pad_t]);
ylim(ax, [min(x) - pad_x, max(x) + pad_x]);
text(ax, 0.98, 0.98, label, 'Units', 'normalized', ...
    'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', ...
    'FontWeight', 'bold', 'FontSize', 12);
end
