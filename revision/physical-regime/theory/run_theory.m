function run_theory(cases,out)
%RUN_THEORY Compare the sampled full-support theorem with single-tone tests.
% Input cases already contain effective gains. Never rescale a received-power
% target inside an objective or while changing the allocation.
cfg = physical_config;
assert(isequal(cfg.k(:)',1457:1472) && abs(cfg.alpha-10/(1.05*0.02586))<1e-10, ...
    'The single-tone formulas and archive checks below assume the submitted grid and diode.');
assert(numel(unique(cases.id))==height(cases));
if ~isfolder(out), mkdir(out); end
b = cfg.alpha*sqrt(cases.PT).*cases{:,compose("h%d",1:16)};
assert(all(isfinite(b)&b>0,'all') && all(vecnorm(b,2,2)<46.59), ...
    'Use positive gains in the declared physical regime.');
Q = cfg.Q;
grid = rf_grid(cfg.k,Q);
sampled = sampled_checks(b,grid);
[structure,direction] = single_tone_checks(b);
probes = perturbations(cases.id,b,structure,direction,grid);
clear grid
assert(all(~structure.intervalPass | structure.local=="strict"));
assert(all(~structure.closedPass | structure.intervalPass));
assert(~any(sampled.pass95));
physical = [cases(:,{'id','shape','mode','level','pilot','PT'}), sampled, structure];
run_transitions(cases,physical,out,cfg);
writetable(physical,fullfile(out,'theory.csv'));
writetable(probes,fullfile(out,'probes.csv'));

% Load the archive rows verbatim. LHS matrices are explicitly labelled
% reconstructions. Preserve the caller's random stream for later experiments.
base = cfg.base;
R = rng; restore = onCleanup(@()rng(R)); %#ok<NASGU>
A = load(fullfile(base,'adversarial_endpoints_corrected.mat'),'h_samples');
W = load(fullfile(base,'expt_basin_results_corrected.mat'),'H_expt');
raw = abs(readmatrix(fullfile(base,'H_fulldata_expt.xlsx')));
assert(max(abs(W.H_expt-raw./max(raw,[],2)),[],'all')<1e-13);
rng(42,'twister');
assert(max(abs(A.h_samples-(.001+.499*lhsdesign(20,16))),[],'all')<1e-13);
rng(1,'twister'); step1 = .001+.499*lhsdesign(36,16);
rng(1,'twister'); pre = .001+.999*lhsdesign(500,16);
rng(1,'twister'); phi = .001+.999*lhsdesign(500,16,'criterion','maximin','iterations',20);

adversarial = archive("adversarial",A.h_samples,1,2000,cfg);
normalized = archive("normalized",W.H_expt,1,1000,cfg);
stored = archive("stored",raw,1,1000,cfg);
% Rounded checks from revision/research-review.md. A change here means
% we have lost parity with at least one of the original reviewed matrices.
assert(height(adversarial)==20 && all(adversarial.pass95) && ...
    abs(min(adversarial.minPhi)-.99816)<5e-6 && abs(max(adversarial.chi)-.01764)<5e-6);
assert(height(normalized)==36 && all(normalized.pass95) && ...
    abs(min(normalized.minPhi)-.99995)<5e-6 && abs(max(normalized.chi)-.000274)<5e-7);
assert(~any(stored.pass95) && abs(min(stored.minPhi)-.10738)<5e-6 && ...
    abs(max(stored.chi)-2.4382)<5e-5);
history = [adversarial; normalized; stored; ...
    archive("step1",step1,1,10000,cfg); ...
    archive("step1_fine",step1,1,100000,cfg); ...
    archive("prefactor",pre,10,100000,cfg); ...
    archive("phi",phi,10,100000,cfg)];
writetable(history,fullfile(out,'historical.csv'));
fprintf('Theory rows %d, historical checks %d. Local probe sign matches %d/%d.\n', ...
    height(physical),height(history),sum(probes.agrees),height(probes));
end

function R = archive(name,H,power,Q,cfg)
n = size(H,1);
cohort = repmat(name,n,1);
row = (1:n)';
PT = repmat(power,n,1);
mrt = H./vecnorm(H,2,2);
mrtRFW = PT.*sum((H.*mrt).^2,2);
mrtPeakV = sqrt(2*cfg.Rs*PT).*sum(H.*mrt,2);
sampled = sampled_checks(cfg.alpha*sqrt(power)*H,rf_grid(cfg.k,Q));
R = [table(cohort,row,PT), sampled, ...
    array2table(H,'VariableNames',compose("h%d",1:16)),table(mrtRFW,mrtPeakV)];
end

function grid = rf_grid(k,Q)
% Pair q and Q-q for even RF grids. Both aligned and Nyquist samples
% occur only once. Softmax clipping applies before this multiplicity.
assert(mod(Q,2)==0);
grid.Q = Q;
grid.D = 1-cospi(2*mod((0:Q/2)'*k(:)',Q)/Q);
grid.D2 = grid.D.^2;
grid.count = [1;2*ones(Q/2-1,1);1];
end

function T = sampled_checks(b,grid)
% Rows of b are normalized-variable exponent coefficients. Compute the
% submitted bound and a second bound using an attainable cap, on the SAME
% RF samples. Neither calculation uses the fast envelope sample count.
n = size(b,1);
Q = repmat(grid.Q,n,1);
S = vecnorm(b,2,2);
[strong,idx] = max(b,[],2);
minPhi = nan(n,1); chi = minPhi; Lmrt = minPhi; Ltone = minPhi;
minPhiInc = minPhi; chiInc = minPhi;
batch = min(64,max(1,floor(3e6/grid.Q)));
for first = 1:batch:n
    rows = first:min(first+batch-1,n);
    B = b(rows,:)';
    v = B./S(rows)';
    projection = grid.D*(B.*v);
    len2 = grid.D2*(B.^2);
    perpendicular = sqrt(max(len2-projection.^2,0));
    denom = grid.count'*exp(-sqrt(len2));
    Lmrt(rows) = S(rows)+log((grid.count'*exp(-projection))'/grid.Q);
    shifts = grid.D(:,idx(rows)).*strong(rows)';
    Ltone(rows) = strong(rows)+log((grid.count'*exp(-shifts))'/grid.Q);
    attainable = max(Lmrt(rows),Ltone(rows))./S(rows);
    assert(all(attainable>0 & attainable<1));
    [minPhi(rows),chi(rows)] = cap(.95,B,v,projection,perpendicular,denom,grid);
    [minPhiInc(rows),chiInc(rows)] = cap(attainable',B,v,projection,perpendicular,denom,grid);
end
drivePass = S>=log(Q)/(1-.95);
phiPass = minPhi>0;
curvaturePass = chi<1;
pass95 = drivePass & phiPass & curvaturePass;
thetaInc = max(Lmrt,Ltone)./S;
passInc = minPhiInc>0 & chiInc<1;
T = table(Q,S,minPhi,chi,drivePass,phiPass,curvaturePass,pass95, ...
    Lmrt,Ltone,thetaInc,minPhiInc,chiInc,passInc);
end

function [minimum,trace] = cap(theta,B,v,projection,perpendicular,denom,grid)
% Eqs. (27)-(31). A nonpositive correction bound makes chi undefined.
width = sqrt(1-theta.^2);
m = max(0,theta.*projection-width.*perpendicular);
W = grid.count.*min(1,exp(-m)./denom);
lower = 1-grid.D'*W;
minimum = min(lower,[],1)';
limit = theta.*v+width.*sqrt(max(0,1-v.^2));
limit(v>=theta) = 1;
lower(:,minimum<=0) = NaN;
trace = sum((B.*limit./lower).*(grid.D2'*W),1)';
end

function P = perturbations(ids,b,T,direction,grid)
% Use raw RF cosines, not the Hessian or the envelope, for both signs.
% Weighting the increment by exp(x) avoids subtraction of nearly equal logs.
n = size(b,1);
steps = [1e-3 1e-4];
deltas = zeros(n,numel(steps));
for first = 1:8:n
    rows = first:min(first+7,n);
    i = T.strongest(rows);
    bi = max(b(rows,:),[],2)';
    x = (1-grid.D(:,i)).*bi;
    w = grid.count.*exp(x-bi);
    w = w./sum(w,1);
    y = (b(rows,:).*direction(rows,:))';
    y = sum(y,1)-grid.D*y;
    for j = 1:numel(steps)
        t = steps(j);
        delta = (-t^2/(1+sqrt(1-t^2)))*x+t*y;
        deltas(rows,j) = log1p(sum(w.*expm1(delta),1))';
    end
end
id = repmat(ids,numel(steps),1);
step = repelem(steps',n);
predicted = -.5*repmat(T.margin,numel(steps),1).*step.^2;
observed = deltas(:);
resolved = repmat(T.local~="boundary",numel(steps),1);
agrees = resolved & sign(predicted)==sign(observed);
P = table(id,step,predicted,observed,agrees,resolved);
P = [P,array2table(repmat(direction,numel(steps),1),'VariableNames',compose("d%d",1:16))];
end
