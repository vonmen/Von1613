%% Figure 5. Observed and simulated residence-time probabilities.

function residence
clc; close all;
%% Load observations and model
root=fileparts(mfilename('fullpath'));
out=fullfile(root,'figures_out');
statDir=fullfile(root,'data','statistics');
if ~isfolder(statDir), mkdir(statDir); end
if ~isfolder(out), mkdir(out); end
model=load_lake_coefficients(fullfile(root,'data'));
sampled=lake_samples(root);
rng(2718); nRep=100; tau=500; Tmax=12000;
%% Extract observed residence events
episodes=cell(max(sampled.segment),1);
for sid=unique(sampled.segment)'
    states=sampled.X_stdlevel(sampled.segment==sid);
    high=states>=model.xu;
    starts=find(diff(high)~=0)+1;
    if isempty(starts), continue; end
    ends=[starts(2:end);numel(states)];
    count=numel(starts);
    events=[true(count-1,1);false];
    episodes{sid}=[repmat(sid,count,1),(2:count+1)',high(starts),states(starts), ...
        4*(ends-starts),events,4*(numel(states)-starts),ones(count,1)];
end
E=array2table(vertcat(episodes{:}),'VariableNames', ...
    {'segment','episode','high','x0','duration_min','event','followup_min','observed_entry'});
writetable(E,fullfile(statDir,'probability_events_A_MATLAB.csv'));
%% Simulate matched events and plot Figure 5
gridT=(0:4:2000)';
fig=figure('Color','w','Position',[100 100 720 504]);
tiles=tiledlayout(fig,2,2,'TileSpacing','compact','Padding','loose');
regionLabel={'Low';'High'};
colTitle={'Low phycocyanin region';'High phycocyanin region'};
labels='ABCD';
metrics=zeros(2,14);
for k=1:2
    e=E(E.high==(k==2),:); n=height(e);
    [sd,rd]=km_stats(e.duration_min,e.event,gridT,tau);
    curves=nan(numel(gridT),nRep); modrmst=nan(nRep,1); diagAll=zeros(nRep,3);
    for r=1:nRep
        [vals,delta,diagAll(r,:)]=matched_simulation(model,e,Tmax);
        [curves(:,r),modrmst(r)]=km_stats(vals,delta,gridT,tau);
    end
    q=prctile(curves,[2.5 50 97.5],2); qrm=prctile(modrmst,[2.5 50 97.5]);
    if k==1
        outside=sum(e.x0< -6);
        color=[.14 .46 .70];
    else
        outside=sum(e.x0>6);
        color=[.83 .30 .13];
    end
    crossings=sum(e.event);
    metrics(k,:)=[n,crossings,n-crossings,sum(e.duration_min>=tau), ...
        sd(tau/4+1),q(tau/4+1,2),rd,qrm(2),qrm(1),qrm(3),outside, ...
        mean(diagAll(:,[1 2 3]),1)];
    ax=nexttile(tiles,k); hold(ax,'on');
    hT=title(ax,colTitle{k},'FontWeight','normal','FontSize',10);
    hT.Units='normalized'; hT.Position=[0.5 1.06 0];
    fill(ax,[gridT;flipud(gridT)],[q(:,1);flipud(q(:,3))],1-.15*(1-color),'EdgeColor','none','HandleVisibility','off');
    stairs(ax,gridT,q(:,2),'Color',color,'LineWidth',1.4); stairs(ax,gridT,sd,'k','LineWidth',1.4);
    xlim(ax,[0 1500]); ylim(ax,[0 1]); xlabel(ax,'Time (min)');
    ylabel(ax,'Residence-time survival probability');
    legend(ax,{'Reconstructed SDE','Observed'},'Location','northeast');
    grid(ax,'on'); style_ax(ax); panel_tag(ax,labels(k));
    bins=0:100:1500; ix=bins/4+1; centers=(bins(1:end-1)+bins(2:end))/2;
    dataMass=sd(ix(1:end-1))-sd(ix(2:end));
    modelMass=curves(ix(1:end-1),:)-curves(ix(2:end),:);
    mass=table(centers(:),dataMass(:),median(modelMass,2),'VariableNames',{'Time_mid_min','Observed','SDE_median'});
    writetable(mass,fullfile(statDir,['Fig5' regionLabel{k} '.csv']));
    ax=nexttile(tiles,k+2); hold(ax,'on');
    plot(ax,centers,median(modelMass,2),'Color',color,'LineWidth',1.4);
    plot(ax,centers,dataMass,'k-o','MarkerSize',3);
    xlim(ax,[0 1500]); ylim(ax,[0 0.9]); yticks(ax,0:0.2:0.8);
    xlabel(ax,'Time (min)'); ylabel(ax,'Residence time probability');
    legend(ax,{'Reconstructed SDE','Observed'},'Location','northeast');
    grid(ax,'on'); style_ax(ax); panel_tag(ax,labels(k+2));
end
summary=array2table(metrics,'VariableNames',{'Starts','ObservedCrossings','Censored', ...
    'AtRisk500','DataS500','ModelS500Median','DataRMST500','ModelRMST500Median', ...
    'ModelRMST500_025','ModelRMST500_975','InitialOutside','ProjectionFraction', ...
    'ExtrapolationFraction','D2FloorFraction'});
summary=addvars(summary,regionLabel,'Before',1,'NewVariableNames','Region');
%% Export Figure 5 and summary
disp(summary); writetable(summary,fullfile(statDir,'probability_summary_A_MATLAB.csv')); 
imageDir = out;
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

exportgraphics(fig,fullfile(imageDir,'Fig5.png'),'Resolution',600);
exportgraphics(fig,fullfile(imageDir,'Fig5.eps'),'ContentType','vector');
exportgraphics(fig,fullfile(imageDir,'Fig5.tif'),'Resolution',600);
fig.PaperUnits = 'inches';
fig.PaperPosition = [0 0 7.500000 5.250000];
fig.PaperSize = [7.500000 5.250000];
print(fig,fullfile(imageDir,'Figres.pdf'),'-dpdf','-painters');
end

%% Axis styling shared with Figures 2-4
function style_ax(ax)
ax.TickDir = 'in'; ax.FontName = 'Arial'; ax.FontSize = 9;
ax.Box = 'on'; ax.LineWidth = 0.7;
end

function panel_tag(ax, tag)
text(ax, 0.02, 0.98, tag, 'Units', 'normalized', ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', ...
    'FontWeight', 'bold', 'FontSize', 12, 'FontName', 'Arial');
end

%% Matched simulation and survival estimates
function [duration,event,diag]=matched_simulation(model,E,Tmax)
 n=height(E); x=E.x0'; high=E.high(1); limit=min(E.followup_min',Tmax);
 if high, x=min(x,6); else, x=max(x,-6); end
 T=inf(1,n); alive=limit>=4; proj=0;extra=0;floorCount=0;updates=0;
 for j=1:floor(max(limit)/4)
    ids=find(alive); if isempty(ids), break; end
    z=x(ids); f=interp1(model.C,model.D1,z,'linear','extrap'); d=interp1(model.C,model.D2,z,'linear','extrap');
    extra=extra+sum(z<model.C(1)|z>model.C(end)); floorCount=floorCount+sum(d<1e-8); updates=updates+numel(ids);
    proposed=z+f+sqrt(max(d,1e-8)).*randn(size(z))+model.sigma*stblrnd(model.alpha,model.beta,1,0,1,numel(ids));
    if high, escape=proposed<model.xu; outside=proposed>6; proposed(~escape)=min(proposed(~escape),6);
    else, escape=proposed>=model.xu; outside=proposed< -6; proposed(~escape)=max(proposed(~escape),-6); end
    proj=proj+sum(outside & ~escape); gone=ids(escape); T(gone)=4*j; alive(gone)=false; x(ids(~escape))=proposed(~escape); alive=alive & (4*j<limit);
 end
 event=(T<=limit); duration=min(T,limit); duration=duration'; event=event'; diag=[proj,extra,floorCount]/max(updates,1);
end

function [S,RMST]=km_stats(duration,event,grid,tau)
 duration=duration(:); event=logical(event(:)); t=unique(duration(event));
 S=ones(numel(grid),1); value=1;
 for i=1:numel(t)
    nr=sum(duration>=t(i)); nd=sum(event & duration==t(i)); value=value*(1-nd/nr); S(grid>=t(i))=value;
 end
 if max(duration)<tau && value>0, RMST=NaN; return; end
 idx=grid<=tau; g=grid(idx); y=S(idx);
 RMST=sum(y(1:end-1).*diff(g));
 if max(duration)<max(grid) && value>0, S(grid>max(duration))=NaN; end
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
