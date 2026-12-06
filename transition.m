%% Figure 3. Conditional transition densities and Chapman–Kolmogorov comparison.

function transition
clc; close all;
rng(18);

data_dir = fullfile(fileparts(mfilename('fullpath')), 'data');
addpath(fileparts(mfilename('fullpath')));

domain = [-6, 6];
bins_cond = 50;
nmesh_cond = 300;
nreplicates = 6000; % Independent long trajectories for panel B.
matched_replicates = 6000;% trajectories for panel A

matched_dt = 0.25;

matched_bandwidth = 0.15;

perc = [0.025, 0.5, 0.975];
plot_bin_ratio = 0.1:0.1:0.9;
ck_bins = 100;
ck_timescale = 1;

%% Load observations and model
Ss = load(fullfile(data_dir, 'Lake_Mendota_r4_clip.mat'), ...
    'x_rarify4_clip', 'dt', 'dt_unit', 'Age_day', 'meta');
Sc = load(fullfile(data_dir, 'Lake_Mendota_C_levy.mat'), 'C_levy');
S1 = load(fullfile(data_dir, 'Lake_Mendota_D1_levy.mat'), 'D1_levy');
S2 = load(fullfile(data_dir, 'Lake_Mendota_D2_levy.mat'), 'D2_levy');
p = load(fullfile(data_dir, 'Lake_Mendota_Levy_Params.mat'), 'levy_params').levy_params;

x_data = Ss.x_rarify4_clip(:);
x_data = x_data(isfinite(x_data) & x_data >= domain(1) & x_data <= domain(2));
C = Sc.C_levy(:).';
D1 = S1.D1_levy(:).';
D2 = S2.D2_levy(:).';
alpha = min(max(p.alpha, 1.05), 1.99);

fprintf('Loaded data: N=%d, dt=%g %s\n', numel(x_data), Ss.dt, char(Ss.dt_unit));
fprintf('Levy params: alpha=%.4f beta=%.4f sigma=%.4f\n', alpha, p.beta, p.sigma);

%% Simulate and estimate transition densities
y0 = x_data(randi(numel(x_data), nreplicates, 1));
simul = simulate_levy_paths(C, D1, D2, alpha, p.beta, p.sigma, Ss.dt, numel(x_data), y0, domain);

res2 = condition_pair_distr(x_data, simul, 2, 4, domain, bins_cond, nmesh_cond, perc, plot_bin_ratio);

res1 = matched_density(Ss, C, D1, D2, p, 1, domain, bins_cond, perc, ...
    matched_replicates, matched_dt, matched_bandwidth);

%% Compare direct and composed densities
[p31_data, pck_data, C_ck] = CK_local(x_data, domain, ck_bins, ck_timescale);
[p31_mod, pck_mod] = CK_local(simul(:, 1), domain, ck_bins, ck_timescale);
d_data = ck_distance(C_ck, p31_data, pck_data);
d_mod = ck_distance(C_ck, p31_mod, pck_mod);
fprintf('CK TimeScale=%d | data chi2=%.4f L1=%.4f | model chi2=%.4f L1=%.4f\n', ...
    ck_timescale, d_data.chi2, d_data.l1, d_mod.chi2, d_mod.l1);

%% Plot Figure 3
fig = figure('Color', 'w', 'Position', [40, 40, 720, 528], 'Name', 'Lake case2 transition + CK');
tlo = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
ax = gobjects(1, 4);
for k = 1:4, ax(k) = nexttile(tlo, k); end
plot_conditional_overlay(ax(1), res1, plot_bin_ratio, [0, 2.8], 'pointwise central 95% simulation interval');
plot_conditional_overlay(ax(2), res2, plot_bin_ratio, [0, 2.8], 'pointwise central 95% simulation interval');
plot_ck_overlay(ax(3), C_ck, p31_data, pck_data, [0.1 0.25 0.85], [0.1 0.6 0.1]);
plot_ck_overlay(ax(4), C_ck, p31_mod, pck_mod, [0.85 0.2 0.2], [0.25 0.25 0.25]);
text(ax(3),0.07,0.97,'CK test on data','Units','normalized','VerticalAlignment','top','FontName','Arial','FontSize',9);
text(ax(4),0.07,0.97,'CK test on reconstructed SDE','Units','normalized','VerticalAlignment','top','FontName','Arial','FontSize',9);
labs_x = {'x_1', 'x_3', 'x_3', 'x_3'};
labs_y = {'P(x_1|x_0)', 'P(x_3|x_1)', 'P(x_3|x_1)', 'P(x_3|x_1)'};
tags = 'ABCD';
for k = 1:4
    xlabel(ax(k), labs_x{k});
    ylabel(ax(k), labs_y{k});
    add_panel_tag(ax(k), tags(k));
end
fprintf('A: %d matched replicates per bin. B: %d long trajectories.\n', matched_replicates, size(simul,2));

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

%% Export Figure 3
out_dir = fullfile(fileparts(mfilename('fullpath')),'figures_out');
if ~isfolder(out_dir), mkdir(out_dir); end

imageDir = out_dir;
if ~isfolder(imageDir), mkdir(imageDir); end
exportgraphics(fig,fullfile(imageDir,'Fig3.png'),'Resolution',600);
exportgraphics(fig,fullfile(imageDir,'Fig3.eps'),'ContentType','vector');
exportgraphics(fig,fullfile(imageDir,'Fig3.tif'),'Resolution',600);
fig.PaperUnits = 'inches';
fig.PaperPosition = [0 0 7.500000 5.500000];
fig.PaperSize = [7.500000 5.500000];
print(fig,fullfile(imageDir,'Fig3.pdf'),'-dpdf','-painters');
fprintf('saved Fig3\n');


end

%% Transition simulation and density functions
function simul = simulate_levy_paths(C, D1, D2, alpha, beta, sigma, dt, n_time, y0, domain)
ok = isfinite(C) & isfinite(D1) & isfinite(D2);
C = C(ok); D1 = D1(ok); D2 = D2(ok);
simul = zeros(n_time, numel(y0));
simul(1,:) = y0(:).';
for t = 2:n_time
    x = simul(t-1,:);
    f = interp1(C, D1, x, 'linear', 'extrap');
    g2 = max(interp1(C, D2, x, 'linear', 'extrap'), 1e-8);
    dW = sqrt(g2*dt).*randn(size(x));
    dL = sigma*dt^(1/alpha).*stblrnd(alpha, beta, 1, 0, size(x));
    simul(t,:) = reflect_bounds(x + f*dt + dW + dL, domain);
end
end

function x = reflect_bounds(x, domain)
for k = 1:8
    low = x < domain(1); x(low) = 2*domain(1) - x(low);
    high = x > domain(2); x(high) = 2*domain(2) - x(high);
    if ~any(x < domain(1) | x > domain(2)), break; end
end
x = min(max(x, domain(1)), domain(2));
end

function res = condition_pair_distr(data, simul, cond_t, resp_t, domain, bins, nmesh, perc, ratios)
lag = resp_t - cond_t;
centers = linspace(domain(1), domain(2), bins);
mesh = linspace(domain(1), domain(2), nmesh);
hw = (centers(2)-centers(1))/2;
[datadistr, sizes] = kde_by_bin(data(cond_t:end-lag), data(resp_t:end), centers, hw, mesh);
modeldistr = cell(bins, 1);
nrep = size(simul, 2);
for i = unique(round(ratios*bins))
    F = zeros(nrep, numel(mesh));
    for j = 1:nrep
        use = simul(cond_t:end-lag, j) > centers(i)-hw & simul(cond_t:end-lag, j) < centers(i)+hw;
        vals = simul(resp_t:end, j); vals = vals(use); vals = vals(isfinite(vals));
        F(j,:) = normalized_kde(vals, mesh);
    end
    modeldistr{i} = quantile(F, perc);
end
res = struct('bincenters', centers, 'mesh', mesh, 'datadistr', {datadistr}, ...
    'modeldistr', {modeldistr}, 'sizes', sizes);
end

function [distr, sizes] = kde_by_bin(x0, x1, centers, hw, mesh)
distr = cell(numel(centers), 1);
sizes = zeros(numel(centers), 1);
for i = 1:numel(centers)
    vals = x1(x0 > centers(i)-hw & x0 < centers(i)+hw);
    vals = vals(isfinite(vals));
    sizes(i) = numel(vals);
    distr{i} = normalized_kde(vals, mesh);
end
end

function F = normalized_kde(values, mesh)
if isempty(values)
    F = zeros(size(mesh));
    return;
end
F = ksdensity(values(:), mesh);
F = F / trapz(mesh, F);
end

function plot_conditional_overlay(ax, res, ratio_list, y_lim, band_label)
hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
nb = numel(res.bincenters);
pick = unique(max(1, min(nb, round(ratio_list*nb))));
dx = res.bincenters(2)-res.bincenters(1);
h_model = gobjects(1); h_data = gobjects(1);
for i = 1:numel(pick)
    b = pick(i);
    if res.sizes(b) <= 50, continue; end
    lo = res.bincenters(b)-dx/2; hi = res.bincenters(b)+dx/2;
    fill(ax, [lo lo hi hi], [0 y_lim(2) y_lim(2) 0], [0.92 0.92 0.92], ...
        'EdgeColor', 'none', 'HandleVisibility', 'off');
    dist = res.modeldistr{b};
    h_band = fill(ax, [res.mesh fliplr(res.mesh)], [dist(1,:) fliplr(dist(3,:))], ...
        [1 0.70 0.70], 'EdgeColor', 'none');
    h_model = plot(ax, res.mesh, dist(2,:), '-', 'Color', [0.85 0.2 0.2], 'LineWidth', 1.2);
    h_data = plot(ax, res.mesh, res.datadistr{b}, '-', 'Color', [0.1 0.25 0.85], 'LineWidth', 1.1);
end
xlim(ax, [min(res.mesh), max(res.mesh)]); ylim(ax, y_lim);
legend(ax, [h_band h_model h_data], {band_label, 'Model', 'Data'}, ...
    'Location', 'northeast', 'Box', 'off');
end

function [p_31, p_ck, C] = CK_local(data, domain, bins, TimeScale)
data = data(:).';
data = data(isfinite(data) & data >= domain(1) & data <= domain(2));
imax = find(data == max(data), 1, 'first');
data(imax) = data(imax) - 1e-6 * range(data);
x = linspace(domain(1), domain(2), bins + 1);
dx = x(2) - x(1);
C = x(1:end-1) + dx/2;
y = linspace(C(1), C(end), bins);
P_x3x1 = cond_future_kde(data, C, dx, 2*TimeScale, y);
P_x3x2 = cond_future_kde(data, C, dx, TimeScale, y);
[Xq, Yq] = meshgrid(y, y);
X = repmat(C, [bins 1]);
Y = repmat(y', [1 bins]);
p_32 = interp2(X, Y, P_x3x2, Xq, Yq, 'cubic', 0);
p_ck = zeros(bins);
for i = 1:bins
    for j = 1:bins
        p_ck(i, j) = trapz(y, p_32(i, :) .* p_32(:, j)');
    end
end
for j = 1:bins
    p_ck(:, j) = p_ck(:, j) / trapz(y, p_ck(:, j));
end
p_31 = interp2(X, Y, P_x3x1, Xq, Yq, 'cubic', 0);
end

function P = cond_future_kde(data, C, dx, lag, y)
P = zeros(numel(y), numel(C));
for i = 1:numel(C)
    idx = find(data(1:end-lag) >= C(i)-dx/2 & data(1:end-lag) < C(i)+dx/2);
    P(:, i) = normalized_kde(data(idx + lag), y);
end
end

function d = ck_distance(Ck, p31, pck)
F = (p31 - pck).^2 ./ max(p31 + pck, 1e-12);
F(~isfinite(F)) = 0;
d.chi2 = trapz(Ck, trapz(Ck, F, 1));
d.l1 = trapz(Ck, trapz(Ck, abs(p31 - pck), 1));
end

function plot_ck_overlay(ax, Ck, p31, pck, color_direct, color_ck)
hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
z = linspace(Ck(1), Ck(end), size(p31, 1));
n = size(p31, 2);
pick = unique(max(1, min(n, round((0.1:0.1:0.9)*n))));
dx = Ck(2) - Ck(1);
h_direct = gobjects(1); h_ck = gobjects(1);
for jj = 1:numel(pick)
    x1i = pick(jj);
    fill(ax, [Ck(x1i)-dx/2 Ck(x1i)-dx/2 Ck(x1i)+dx/2 Ck(x1i)+dx/2], [0 4 4 0], ...
        [0.92 0.92 0.92], 'EdgeColor', 'none', 'HandleVisibility', 'off');
    h_direct = plot(ax, z, p31(:, x1i), '-', 'Color', color_direct, 'LineWidth', 1.0);
    h_ck = plot(ax, z, pck(:, x1i), '-', 'Color', color_ck, 'LineWidth', 1.0);
end
xlim(ax, [Ck(1), Ck(end)]); ylim(ax, [0 4]);
legend(ax, [h_direct, h_ck], {'Direct', 'CK'}, 'Location', 'northeast', 'Box', 'off');
end

function add_panel_tag(ax, tag)
text(ax, 0.02, 0.98, tag, 'Units', 'normalized', ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', ...
    'FontWeight', 'bold', 'FontSize', 12, 'FontName', 'Arial');
end

function res = matched_density(S, C, D1, D2, p, lag, domain, bins, perc, nRep, dt, bw)
x=S.x_rarify4_clip(:); t=S.Age_day(:)*1440;
idx=(1:numel(x)-lag)'; good=true(size(idx));
for k=0:lag
    v=x(idx+k);
    good=good & isfinite(v) & v>=domain(1) & v<=domain(2);
    if k>0, good=good & abs(t(idx+k)-t(idx+k-1)-4)<.01; end
end
idx=idx(good);
centers=linspace(domain(1),domain(2),bins);
half=(centers(2)-centers(1))/2;
mesh=(domain(1):.04:domain(2))';
edges=[mesh-.02;mesh(end)+.02];
kernel=exp(-((-.8:.04:.8)'/bw).^2/2);
kernel=kernel/sum(kernel);
ok=isfinite(C)&isfinite(D1)&isfinite(D2);
f=griddedInterpolant(C(ok),D1(ok),'linear','linear');
d=griddedInterpolant(C(ok),D2(ok),'linear','linear');
data=cell(bins,1); model=cell(bins,1); sizes=zeros(bins,1);
pick=unique(round((.1:.1:.9)*bins));
for j=1:numel(pick)
    b=pick(j);
    ids=idx(abs(x(idx)-centers(b))<half); sizes(b)=numel(ids);
    if sizes(b)<=50, continue; end
    rng(1260+lag*50+j);
    starts=x(ids);
    data{b}=matched_kde(x(ids+lag),edges,kernel).';
    pdfs=zeros(numel(mesh),nRep);
    for first=1:100:nRep
        cols=first:min(first+99,nRep);
        X=repmat(starts,1,numel(cols));
        for step=1:round(lag/dt)
            X=X+dt*f(X)+sqrt(dt*max(d(X),1e-8)).*randn(size(X)) ...
                +p.sigma*dt^(1/p.alpha)*stblrnd(p.alpha,p.beta,1,0,size(X));

            X=min(max(X,domain(1)),domain(2));
        end
        pdfs(:,cols)=matched_kde(X,edges,kernel);
    end
    model{b}=prctile(pdfs,100*perc,2).';
end
res=struct('bincenters',centers,'mesh',mesh.','datadistr',{data},'modeldistr',{model},'sizes',sizes);
end

function pdf = matched_kde(X,edges,kernel)
idx=discretize(X,edges);
cols=repmat(1:size(X,2),size(X,1),1);
ok=isfinite(idx);
H=full(sparse(idx(ok),cols(ok),1,numel(edges)-1,size(X,2)));
pdf=conv2(H,kernel,'same');
pdf=pdf./(.04*trapz(pdf,1));
end
