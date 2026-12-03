%% Used for figures 2 and 6. Estimate Lévy parameters from observed increments.

function [alpha,beta,sigma,k,counts,epsilon]=levy_params()
%% Load valid increments
folder = fileparts(mfilename('fullpath'));
seriesFile = fullfile(folder,'data','Lake_Mendota_r4_clip.mat');
S = load(seriesFile,'x_rarify4_clip','dt');
states = S.x_rarify4_clip(:);
valid = isfinite(states(1:end-1)) & isfinite(states(2:end));
dX = diff(states);
dX = dX(valid);
dt = S.dt;
M = numel(dX);
%% Count tail increments
epsilon=0.1; ratio=5; N=2; counts=zeros(N+1,2);
for j=0:N
    a=epsilon*ratio^j; b=a*ratio;
    counts(j+1,:)=[sum(dX>=a & dX<b),sum(dX>-b & dX<=-a)];
end
%% Estimate Lévy parameters
total=sum(counts,2);
alphaBins=log(total(1)./total(2:end))./((1:N)'*log(ratio));
alpha=mean(alphaBins);
rho=sum(counts(:,1))/sum(counts(:,2));
beta=(rho-1)/(rho+1);
k=alpha*(1-alpha)/(gamma(2-alpha)*cos(pi*alpha/2));
sigmaBins=zeros(N+1,1);
for j=0:N
    sigmaBins(j+1)=(alpha*epsilon^alpha*ratio^(j*alpha)*total(j+1)/ ...
        (k*dt*M*(1-ratio^(-alpha))))^(1/alpha);
end
sigma=mean(sigmaBins);
if nargout == 0
    fprintf('alpha=%.6f beta=%.6f sigma=%.6f k_alpha=%.6f | pairs=%d\n', ...
        alpha,beta,sigma,k,M);
    clear alpha
end
end
