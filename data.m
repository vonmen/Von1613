%% Figure 1. Raw and standardized phycocyanin time series.


function data
clc; close all;
data_dir = fullfile(fileparts(mfilename('fullpath')), 'data');
bga_csv = fullfile(data_dir, 'BGA_stdlevel_2011.csv');
case2_mat = fullfile(data_dir, 'Lake_Mendota_r4_clip.mat');

rarify_stride = 4;
L_state = -6.5;
R_state = 6.0;
dt = 1;
dt_unit = '4_min_step';

%% Read raw observations
T = readtable(fullfile(data_dir, 'ntl129_3_v10_2011.csv'), 'VariableNamingRule', 'preserve');
T = T(T.year4 == 2011, :);
dt_obs = datetime(T.sampledate, 'InputFormat', 'yyyy-MM-dd') + duration(T.sampletime);
t_raw = day(dt_obs - datetime(2011, 1, 1), 'day') + 1 + ...
    hour(dt_obs)/24 + minute(dt_obs)/1440 + second(dt_obs)/86400;
x_raw = T.phyco_rfu;
ok = isfinite(t_raw) & isfinite(x_raw);
t_raw = t_raw(ok);
x_raw = x_raw(ok);

%% Sample and save the standardized series
A = readmatrix(bga_csv);
validRows = find(isfinite(A(:,2)) & isfinite(A(:,3)));
sampleRows = validRows(1:rarify_stride:end);
Age_day = A(sampleRows,2);
x_rarify4 = A(sampleRows,3);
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
fig = figure('Color', 'w', 'Position', [60, 40, 720, 520], 'Name', 'Lake Mendota');
tlo = tiledlayout(fig, 2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tlo, 'Lake Mendota', 'FontWeight', 'normal', 'FontName', 'Arial', 'FontSize', 11);

ax1 = nexttile(tlo, 1);
plot(ax1, t_raw(in_raw), x_raw(in_raw), '-', 'Color', col, 'LineWidth', 0.5);
style_panel(ax1, t_raw(in_raw), x_raw(in_raw), 'A', [t_lo, t_hi]);
ylabel(ax1, 'Phycocyanin (RFU)', 'FontSize', 10);

ax2 = nexttile(tlo, 2);
plot(ax2, t_proc(in_proc), x_proc(in_proc), '-', 'Color', col, 'LineWidth', 0.9);
style_panel(ax2, t_proc(in_proc), x_proc(in_proc), 'B', [t_lo, t_hi]);
xlabel(ax2, 'Time (day of year, 2011)');
ylabel(ax2, 'Standardized level', 'FontSize', 10);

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

%% Export Figure 1
out_dir = fullfile(fileparts(mfilename('fullpath')),'figures_out');
if ~isfolder(out_dir), mkdir(out_dir); end

imageDir = out_dir;
if ~isfolder(imageDir), mkdir(imageDir); end
exportgraphics(fig,fullfile(imageDir,'Fig1.png'),'Resolution',600);
exportgraphics(fig,fullfile(imageDir,'Fig1.eps'),'ContentType','vector');
exportgraphics(fig,fullfile(imageDir,'Fig1.tif'),'Resolution',600);
fig.PaperUnits = 'inches';
fig.PaperPosition = [0 0 7.500000 5.416667];
fig.PaperSize = [7.500000 5.416667];
print(fig,fullfile(imageDir,'Fig1.pdf'),'-dpdf','-painters');
fprintf('saved Fig1\n');


end

%% Panel styling
function style_panel(ax, t, x, label, t_win)
box(ax, 'on');
set(ax, 'TickDir', 'in', 'FontName', 'Arial', 'FontSize', 9, 'LineWidth', 0.8);
pad_t = 0.02 * (t_win(2) - t_win(1));
pad_x = 0.04 * max(max(x) - min(x), eps);
xlim(ax, [t_win(1) - pad_t, t_win(2) + pad_t]);
ylim(ax, [min(x) - pad_x, max(x) + pad_x]);
text(ax, 0.98, 0.98, label, 'Units', 'normalized', ...
    'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', ...
    'FontWeight', 'bold', 'FontSize', 12);
end
