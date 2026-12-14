function C = physical_cases(cfg)
% Build the full diagnostic population. Only flagged rows go to the solvers.
A = load(fullfile(cfg.base,'adversarial_endpoints_corrected.mat'),'h_samples');
A = A.h_samples;
W = readmatrix(fullfile(cfg.base,'H_fulldata_expt.xlsx'));
assert(isequal(size(A),[20,16]) && isequal(size(W),[36,16]));
assert(isreal(W) && all(isfinite([A;W]) & [A;W]>0,'all'));
g = sort(A,2,'descend'); [~,order] = sort(g(:,1)./g(:,2));
dr = max(W,[],2)./min(W,[],2);
[~,lo] = min(dr); [~,hi] = max(dr);
chosen = [order([1 10 20])' 20+[lo hi 19 29] 57:59];
assert(numel(unique(chosen))==10);
% Adjacent central leaders with a near tie and a high-contrast stress test.
controls = [ones(1,16); .35*ones(1,16); .05*ones(1,16)];
controls(2,8:9) = [1 .995]; controls(3,8) = 1;
H = [A;W;controls];
names = [compose("A%02d",(1:20)');compose("W%02d",(1:36)');"flat";"near";"dominant"];
ix = [repmat((1:59)',6,1);repmat((21:56)',4,1)];
level = [repelem(cfg.levels',59);repelem(cfg.mW',36)];
id = (1:numel(ix))'; shape = names(ix); pilot = ismember(ix,chosen);
controlled = id <= 59*numel(cfg.levels);
mode = repmat("fixed",size(ix)); mode(controlled) = "controlled";
PT = level/1000; PT(controlled) = 1;
raw = H(ix,:); scale = ones(size(ix));
scale(controlled) = sqrt(10.^((level(controlled)-30)/10)./PT(controlled))./max(raw(controlled,:),[],2);
h = scale.*raw;
pmax_W = PT.*max(h,[],2).^2;
S = cfg.alpha*sqrt(PT).*vecnorm(h,2,2);
assert(max(S)<46.59 && max(abs(10*log10(pmax_W(controlled)*1e3)-level(controlled)))<1e-10);
C = [table(id,shape,mode,level,pilot,PT,scale,pmax_W,S), ...
    array2table(h,'VariableNames',"h"+(1:16)),array2table(raw,'VariableNames',"raw"+(1:16))];
assert(nnz(C.pilot)==76);
end
