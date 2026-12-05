%% Figure 2. Reconstructed drift, diffusion variance, and density.

function D1D2_levy
clc; close all;rng(18);
%% Prepare observations and Lévy parameters
folder = fileparts(mfilename('fullpath'));
[sampled,obs,X,dX,len,initial]=lake_samples(folder);
dt=1; nSim=50; bounds=[-8 8]; plotWindow=[-6 6];
[alpha,beta,sigma,k,~,epsilon]=levy_params();
M=numel(dX); cutoff=1.5;
xs=X(abs(dX)<cutoff);
writetable(sampled,fullfile(folder,'data','sampled_4min_MATLAB.csv'));
%% Estimate drift and diffusion
h=0.8*1.06*std(xs)*numel(xs)^(-1/5);
[C,D1,D2,Pkeep,zerosD1,xu]=lake_moments(X,dX,h,cutoff,alpha,beta,sigma,k,dt);
fprintf('Pkeep range: %.4f to %.4f\n',min(Pkeep),max(Pkeep));
%% Save model coefficients
prefix=fullfile(folder,'data','Lake_Mendota_');
C_levy=C; D1_levy=D1; D2_levy=D2;
params=struct('alpha',alpha,'beta',beta,'sigma',sigma,'k_alpha',k);
levy_km_meta=struct('eps_jump',cutoff,'zero_crossings',zerosD1,'Pkeep',Pkeep);
save([prefix 'C_levy.mat'],'C_levy','levy_km_meta');
save([prefix 'D1_levy.mat'],'D1_levy','levy_km_meta');
save([prefix 'D2_levy.mat'],'D2_levy','levy_km_meta');
parameterFile = struct('levy_params',params);
save([prefix 'Levy_Params.mat'],'-struct','parameterFile');
%% Simulate and summarize densities
fit=lake_density_fit(obs,len,initial,C,D1,D2,xu,alpha,beta,sigma,dt,nSim,bounds,plotWindow);
xGrid=fit.grid; pObs=fit.observed; band=fit.band; result=fit.statistics;
disp(result);
writetable(result,fullfile(folder,'data','density_comparison_statistics.csv'));
%% Plot Figure 2
fig=figure('Color','w','Position',[100 70 716 687], ...
    'Name','Drift, diffusion and density comparison');
tiledlayout(fig,3,1,'TileSpacing','compact','Padding','compact');
ax1=nexttile; plot(ax1,C,D1/4,'Color',[.85 .33 .10],'LineWidth',1.6); hold(ax1,'on');
yline(ax1,0,'k--','Alpha',1); s=interp1(C,gradient(D1,C),zerosD1);
plot(ax1,zerosD1(s<0),0,'ko','MarkerFaceColor','k','MarkerSize',6);
plot(ax1,zerosD1(s>0),0,'ko','MarkerFaceColor','w','MarkerSize',6);
xlim(ax1,plotWindow); ylim(ax1,[-0.04 0.035]); yticks(ax1,-0.04:0.01:0.03); ylabel(ax1,'f(x)');
text(ax1,0.015,0.965,'(A)','Units','normalized','VerticalAlignment','top','FontWeight','bold','FontSize',12);
grid(ax1,'on'); box(ax1,'on');
ax2=nexttile; plot(ax2,C,D2/4,'Color',[.85 .33 .10],'LineWidth',1.6);
xlim(ax2,plotWindow); ylim(ax2,[0 0.05]); yticks(ax2,0:0.01:0.05); ylabel(ax2,'\lambda^2(x)');
text(ax2,0.015,0.965,'(B)','Units','normalized','VerticalAlignment','top','FontWeight','bold','FontSize',12);
grid(ax2,'on'); box(ax2,'on');
ax3=nexttile; hold(ax3,'on');
hBand=fill(ax3,[xGrid fliplr(xGrid)],[band(1,:) fliplr(band(2,:))], ...
    [0.9775 0.8830 0.8110],'EdgeColor','none');
hSim=plot(ax3,xGrid,fit.median,'Color',[.85 .33 .10],'LineWidth',1.8);
hObs=plot(ax3,xGrid,pObs,'k-','LineWidth',1.8);
xline(ax3,xu,'--','Color',[.2 .2 .2],'LineWidth',1.3,'Alpha',1,'HandleVisibility','off');
xlim(ax3,plotWindow); ylim(ax3,[0 0.2]); yticks(ax3,0:0.05:0.2);
xticks(ax3,[-6 -4 -2 0 xu 2 4 6]);
xticklabels(ax3,{'-6','-4','-2','0','0.86','2','4','6'});
xlabel(ax3,'Standardized phycocyanin level'); ylabel(ax3,'Probability density function');
text(ax3,0.015,0.965,'(C)','Units','normalized','VerticalAlignment','top','FontWeight','bold','FontSize',12);
legend(ax3,[hObs hSim hBand],{'Data','SDE median', ...
    'SDE pointwise 95% simulation interval'},'Location','northeast','Box','off');
grid(ax3,'on'); box(ax3,'on');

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

%% Export Figure 2
imageDir = fullfile(folder,'figures_out');
if ~isfolder(imageDir), mkdir(imageDir); end
for axT = [ax1 ax2 ax3]
    try, axT.Toolbar.Visible = 'off'; catch, end
end
drawnow;
fig.PaperUnits = 'inches';
fig.PaperPosition = [0 0 716/96 687/96];
exportgraphics(fig,fullfile(imageDir,'Fig2.png'),'Resolution',600);
print(fig,fullfile(imageDir,'Fig2.eps'),'-depsc');
exportgraphics(fig,fullfile(imageDir,'Fig2.tif'),'Resolution',600);
%% PLOS 合规 PDF：宽 5.2 in = 13.21 cm（正文按 0.8\linewidth 排版）
fig.PaperPosition = [0 0 716/96 687/96];
fig.PaperSize = [716/96 687/96];
print(fig,fullfile(imageDir,'Fig2.pdf'),'-dpdf','-painters');

fprintf('\nSampling: %d valid 4-minute states, %d valid pairs, %d segments.\n',numel(obs),M,numel(len));
fprintf('alpha=%.6f, beta=%.6f, sigma=%.6f per 4-minute step; xu=%.6f\n',alpha,beta,sigma,xu);
fprintf('Local moment cutoff=%.3f; tail estimation threshold epsilon=%.3f\n',cutoff,epsilon);
fprintf('Negative D2 at %d/%d coefficient-grid points.\n',sum(D2<0),numel(D2));
fprintf('Projection left=%.4f, right=%.4f; coefficient extrapolation=%.4f; D2 floor=%.4f\n', ...
    fit.left/(M*nSim),fit.right/(M*nSim),fit.outside/(M*nSim),fit.floored/(M*nSim));
fprintf('Obs outside display window=%.4f; SDE median outside=%.4f\n', ...
    mean(obs<plotWindow(1)|obs>plotWindow(2)), ...
    median(mean(fit.sim<plotWindow(1)|fit.sim>plotWindow(2),1)));
fprintf('SDE peak-height table summarizes individual KDE maxima; it need not equal the peak height of the pointwise median curve.\n');
end

%% Kernel moment estimation
function [C,D1,D2,Pkeep,zerosD1,xu]=lake_moments(X,dX,h,cutoff,alpha,beta,sigma,k,dt)
X = X(:);
dX = dX(:);
valid = isfinite(X) & isfinite(dX);
Xv = X(valid);
dXv = dX(valid);
keep = abs(dXv) < cutoff;
xs = Xv(keep);
edges = linspace(min(xs), max(xs), 101);
C = (edges(1:end-1) + edges(2:end))/2;
D1 = nan(size(C));
D2 = nan(size(C));
Pkeep = nan(size(C));

R = k * beta * sigma^alpha * cutoff^(1-alpha) / (1-alpha);
J = k * sigma^alpha * cutoff^(2-alpha) / (2-alpha);
for j = 1:numel(C)
    q = (Xv - C(j)) / h;
    w = (2-alpha) ./ (pi*(1+q.^2)) ...
        + (alpha-1)/(2*sqrt(pi)) .* exp(-q.^2/4);
    denominator = sum(w);
    if denominator <= 0
        continue
    end
    m1 = sum(w(keep).*dXv(keep)) / denominator;
    m2 = sum(w(keep).*dXv(keep).^2) / denominator;
    Pkeep(j) = sum(w(keep)) / denominator;
    D1(j) = m1/dt - R;
    D2(j) = m2/dt - J;
end
idx=find(D1(1:end-1)<0 & D1(2:end)>0);
roots=C(idx)-D1(idx).*(C(idx+1)-C(idx))./(D1(idx+1)-D1(idx));
[~,j]=min(abs(roots)); xu=roots(j);
idx=find(D1(1:end-1).*D1(2:end)<0);
zerosD1=C(idx)-D1(idx).*(C(idx+1)-C(idx))./(D1(idx+1)-D1(idx));
end

%% SDE simulation and density statistics
function fit=lake_density_fit(obs,len,initial,C,D1,D2,xu,alpha,beta,sigma,dt,nSim,bounds,plotWindow)
sim=zeros(numel(obs),nSim); offset=0; left=0; right=0; outside=0; floored=0;
for s=1:numel(len)
    n=len(s); state=repmat(initial(s),1,nSim); sim(offset+1,:)=state;
    for j=2:n
        drift=interp1(C,D1,state,'linear','extrap');
        rawD2=interp1(C,D2,state,'linear','extrap');
        outside=outside+sum(state<C(1) | state>C(end));
        floored=floored+sum(rawD2<1e-8);
        eta = stblrnd(alpha, beta, 1, 0, 1, nSim);
        proposed=state+drift*dt+sqrt(max(rawD2,1e-8)*dt).*randn(1,nSim) ...
            +sigma*dt^(1/alpha)*eta;
  
        left=left+sum(proposed<bounds(1)); right=right+sum(proposed>bounds(2));
        state=min(max(proposed,bounds(1)),bounds(2)); sim(offset+j,:)=state;
    end
    offset=offset+n;
end
xGrid=linspace(plotWindow(1),plotWindow(2),400);
bw=1.06*std(obs)*numel(obs)^(-1/5);
pObs=ksdensity(obs,xGrid,'Bandwidth',bw);
pSim=zeros(nSim,numel(xGrid));
for j=1:nSim
    pSim(j,:)=ksdensity(sim(:,j),xGrid,'Bandwidth',bw);
end
mid=median(pSim,1); band=prctile(pSim,[2.5 97.5],1);

obsStat=density_statistics(obs,pObs,xGrid,xu);
simStat=nan(nSim,6); W1=nan(nSim,1);
for j=1:nSim
    simStat(j,:)=density_statistics(sim(:,j),pSim(j,:),xGrid,xu);
    W1(j)=wasserstein1_empirical(obs,sim(:,j));
end
simMedian=nan(1,6); simLower=nan(1,6); simUpper=nan(1,6);
for j=1:6
    vals=simStat(isfinite(simStat(:,j)),j);
    if ~isempty(vals)
        simMedian(j)=median(vals);
        q=prctile(vals,[2.5 97.5]); simLower(j)=q(1); simUpper(j)=q(2);
    end
end
qW=prctile(W1,[2.5 97.5]);
names={'Low peak location';'Low peak height';'High peak location'; ...
       'High peak height';'Low occupancy';'High occupancy';'W1 distance'};
result=table(names,[obsStat(:);NaN],[simMedian(:);median(W1)], ...
    [simLower(:);qW(1)],[simUpper(:);qW(2)], ...
    'VariableNames',{'Metric','Observed','SDE_Median','SDE_025','SDE_975'});
fit=struct('median',mid,'band',band,'statistics',result,'grid',xGrid, ...
    'observed',pObs,'bandwidth',bw,'sim',sim,'replicateStats',simStat, ...
    'left',left,'right',right,'outside',outside,'floored',floored);
end

function v=density_statistics(samples,pdfValues,xGrid,xu)
    samples=samples(isfinite(samples)); samples=samples(:);
    v=nan(1,6);
    ix=find(pdfValues(2:end-1)>pdfValues(1:end-2) & ...
            pdfValues(2:end-1)>=pdfValues(3:end))+1;
    low=ix(xGrid(ix)<xu); high=ix(xGrid(ix)>=xu);
    if ~isempty(low), [v(2),j]=max(pdfValues(low)); v(1)=xGrid(low(j)); end
    if ~isempty(high), [v(4),j]=max(pdfValues(high)); v(3)=xGrid(high(j)); end
    if ~isempty(samples), v(5)=mean(samples<xu); v(6)=mean(samples>=xu); end
end

function W1=wasserstein1_empirical(x,y)
    x=x(isfinite(x)); y=y(isfinite(y)); x=x(:); y=y(:);
    nx=numel(x); ny=numel(y);
    if nx==0 || ny==0, W1=NaN; return; end
    [z,order]=sort([x;y]); weights=[ones(nx,1)/nx;-ones(ny,1)/ny];
    diffCDF=cumsum(weights(order)); W1=sum(abs(diffCDF(1:end-1)).*diff(z));
end

%% Four-minute sampling
function [sampled,obs,X,dX,len,initial]=lake_samples(folder)
T = readtable(fullfile(folder,'data','BGA_stdlevel_2011.csv'), 'VariableNamingRule','preserve');
xall = T.('X.stdlevel'); xall=xall(:); time=T.('Tstep'); time=time(:);
finite=isfinite(xall) & isfinite(time);
breaks=[true; ~finite(2:end) | ~finite(1:end-1) | abs(diff(time)*1440-1)>0.05];
starts=find(finite & breaks); ends=zeros(size(starts));
for j=1:numel(starts)
    q=find(~finite(starts(j)+1:end) | breaks(starts(j)+1:end),1);
    if isempty(q), ends(j)=numel(xall); else, ends(j)=starts(j)+q-1; end
end
obs=[]; X=[]; dX=[]; len=[]; initial=[]; sourceRow=[]; segmentId=[];
for j=1:numel(starts)
    ids=(starts(j):4:ends(j))'; v=xall(ids);
    if numel(v)<2, continue; end
    obs=[obs;v]; X=[X;v(1:end-1)]; dX=[dX;diff(v)];  
    len(end+1)=numel(v); initial(end+1)=v(1);  
    sourceRow=[sourceRow;ids]; segmentId=[segmentId;repmat(numel(len),numel(ids),1)];  
end
sampled=table(sourceRow,time(sourceRow),obs,segmentId, ...
    'VariableNames',{'source_row_1based','Tstep','X_stdlevel','segment'});
end
