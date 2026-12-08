%% Appendix Figure A. Sensitivity of drift, diffusion, and density to bandwidth.

function levy_bandwidth
clc; close all;
%% Prepare observations and bandwidths
folder = fileparts(mfilename('fullpath'));
[~,obs,X,dX,len,initial]=lake_samples(folder);
dt=1; nSim=50; bounds=[-8 8]; plotWindow=[-6 6];
[alpha,beta,sigma,k]=levy_params();
M=numel(dX); cutoff=1.5;
xs=X(abs(dX)<cutoff);
hS=1.06*std(xs)*numel(xs)^(-1/5);
factors=[0.5 0.8 1 1.5];
nFits=numel(factors);
drift=zeros(nFits,100);
diffusion=drift;
density=zeros(nFits,400);
tables=cell(nFits,1);
rootsByFit=cell(nFits,1);
diagnostics=zeros(nFits,6);
%% Fit and simulate each bandwidth
for fitIndex=1:nFits
    factor=factors(fitIndex);
    h=factor*hS;
    fprintf('Running h/h_S = %.1f (h = %.6f)\n',factor,h);
    [C,D1,D2,~,zerosD1,xu]=lake_moments(X,dX,h,cutoff,alpha,beta,sigma,k,dt);
    rng(18);
    fit=lake_density_fit(obs,len,initial,C,D1,D2,xu,alpha,beta,sigma,dt,nSim,bounds,plotWindow);
    xGrid=fit.grid; pObs=fit.observed; bw=fit.bandwidth;
    result=fit.statistics; simStat=fit.replicateStats;
    drift(fitIndex,:)=D1;
    diffusion(fitIndex,:)=D2;
    density(fitIndex,:)=fit.median;
    rootsByFit{fitIndex}=zerosD1;
    result=addvars(result,repmat(factor,height(result),1),'Before',1, ...
        'NewVariableNames','Bandwidth_factor');
    tables{fitIndex}=result;
    diagnostics(fitIndex,:)=[factor h numel(zerosD1) sum(D2<0) ...
        (fit.left+fit.right)/(M*nSim) fit.floored/(M*nSim)];
    fprintf('  Drift zeros: %s; finite model peak estimates (low/high): %d/%d and %d/%d\n', ...
        mat2str(zerosD1,6),nnz(isfinite(simStat(:,1))),nSim,nnz(isfinite(simStat(:,3))),nSim);
end

%% Save bandwidth statistics
outDir=fullfile(folder,'figures_out');
if ~isfolder(outDir), mkdir(outDir); end
statDir=fullfile(folder,'data','statistics');
if ~isfolder(statDir), mkdir(statDir); end
statistics=vertcat(tables{:});
writetable(statistics,fullfile(statDir,'bandwidth_density_statistics.csv'));
checks=array2table(diagnostics,'VariableNames',{'Bandwidth_factor','Bandwidth', ...
    'Drift_zero_count','Negative_D2_grid_points','Projection_fraction','D2_floor_fraction'});
writetable(checks,fullfile(statDir,'bandwidth_diagnostics.csv'));
save(fullfile(folder,'data','bandwidth_curves.mat'),'factors','C','drift','diffusion', ...
    'xGrid','pObs','density','rootsByFit','hS','bw','cutoff','alpha','beta','sigma');
disp(checks);

%% Plot Appendix Figure A
fig=figure('Color','w','Position',[60 60 720 533]);
tiles=tiledlayout(fig,3,1,'TileSpacing','compact','Padding','compact');
ax1=nexttile(tiles);
ax2=nexttile(tiles);
ax3=nexttile(tiles);
for ax=[ax1 ax2 ax3]
    hold(ax,'on');
    grid(ax,'on');
    box(ax,'on');
    xlim(ax,plotWindow);
    ax.FontName='Arial'; ax.FontSize=9; ax.TickDir='in';
end
ylabel(ax1,'f(x)');
ylabel(ax2,'\lambda^2(x)');
ylabel(ax3,'Probability density');
xlabel(ax3,'Standardized phycocyanin level');
yline(ax1,0,'k--','Alpha',1,'HandleVisibility','off');
hObs=plot(ax3,xGrid,pObs,'k-','LineWidth',2);
colors=[.32 .56 .78; .86 .33 .10; .08 .35 .62; .37 .37 .37];
lineStyles={':','-','-','--'};
curves=gobjects(nFits,1);
for fitIndex=1:nFits
    style={'Color',colors(fitIndex,:),'LineStyle',lineStyles{fitIndex},'LineWidth',1.55};
    plot(ax1,C,drift(fitIndex,:)/4,style{:});
    plot(ax2,C,diffusion(fitIndex,:)/4,style{:});
    curves(fitIndex)=plot(ax3,xGrid,density(fitIndex,:),style{:});
end
referenceRoots=rootsByFit{factors==0.8};
slopes=interp1(C,gradient(drift(factors==0.8,:),C),referenceRoots);
plot(ax1,referenceRoots(slopes<0),zeros(1,nnz(slopes<0)),'ko','MarkerFaceColor','k','MarkerSize',5);
plot(ax1,referenceRoots(slopes>0),zeros(1,nnz(slopes>0)),'ko','MarkerFaceColor','w','MarkerSize',5);
legend(ax3,[hObs;curves],{'Data','0.5h_S','0.8h_S','h_S','1.5h_S'}, ...
    'Location','northeast');

% Panel labels for Figure A.
panelAxes=[ax1 ax2 ax3];
panelLetters='ABC';
panelX=[.07 .025 .025];
for j=1:numel(panelAxes)
    text(panelAxes(j),panelX(j),.97,panelLetters(j),'Units','normalized', ...
        'VerticalAlignment','top','FontName','Arial','FontWeight','bold','FontSize',12);
end

%% Export Appendix Figure A
imageDir = outDir;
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

exportgraphics(fig,fullfile(imageDir,'FigA.png'),'Resolution',600);
exportgraphics(fig,fullfile(imageDir,'FigA.eps'),'ContentType','vector');
imwrite(imread(fullfile(imageDir,'FigA.png')),fullfile(imageDir,'FigA.tif'), ...
    'Compression','lzw','Resolution',600);
fig.PaperUnits = 'inches';
fig.PaperPosition = [0 0 7.500000 5.552083];
fig.PaperSize = [7.500000 5.552083];
print(fig,fullfile(imageDir,'FigA.pdf'),'-dpdf','-painters');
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
