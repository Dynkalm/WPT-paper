% Save outputs only in the independent audit folder.
p=fullfile(pwd,'..','..','..','WPT-paper');
addpath(fullfile(p,'revision','physical-regime'));
f=fullfile(p,'baseline');
a=load(fullfile(f,'expt_basin_results_corrected.mat'),'E1_S','E1_logf','H_expt');
b=load(fullfile(f,'adversarial_endpoints_corrected.mat'),'raw_s','h_samples');
c=load(fullfile(f,'crosssolver_endpoints_corrected.mat'),'S_sqp','S_scp','S_pga','S_reference','h_samples');
w=readmatrix(fullfile(f,'H_fulldata_expt.xlsx'));
assert(norm(w./max(w,[],2)-a.H_expt,'fro') < 1e-12)
s=reshape(a.E1_S,[],16);
h=repmat(w,size(s,1)/36,1);
for G={h,h./max(h,[],2)}
    v=G{1}.*s; peak=10*sum(v,2);db=10*log10(1000*sum(v.^2,2));
    fprintf('Workbook N %d. Peak V %.9f %.9f %.9f, dBm %.9f %.9f %.9f\n',numel(peak),min(peak),median(peak),max(peak),min(db),median(db),max(db));
end
C=cos((1457:1472)'*((0:999)*2*pi/1000));
ex=(10/.027153)*v*C;
L=max(ex,[],2)+log(mean(exp(ex-max(ex,[],2)),2));
fprintf('Workbook maximum sampled log error %.3g\n',max(abs(L-a.E1_logf(:))));
r=readtable(fullfile(f,'adversarial_raw_runs_multisolver_corrected.csv'));
ok=all(b.raw_s>=-1e-8,2)&sum(b.raw_s.^2,2)<=1+1e-8;
v=b.h_samples(r.channel,:).*b.raw_s;
C=cos((1457:1472)'*((0:1999)*2*pi/2000));
ex=(10/.027153)*v*C;
L=max(ex,[],2)+log(mean(exp(ex-max(ex,[],2)),2));
fprintf('Step 2 N %d, max log error %.3g, feasible %d, infeasible %d, min amplitude %.6f\n',height(r),max(abs(L-r.final_obj)),sum(ok),sum(~ok),min(b.raw_s,[],'all'));
disp(unique(r.solver(~ok)));
for ix={ok,ok & (r.same_as_mrt==1)}
    peak=10*sum(v(ix{1},:),2);db=10*log10(1000*sum(v(ix{1},:).^2,2));
    fprintf('Step 2 N %d. Median peak V %.9f, dBm %.9f. Points at or below 0 dBm %d\n',numel(peak),median(peak),median(db),nnz(db<=0));
end
assert(isequal(c.h_samples,b.h_samples))
r=readtable(fullfile(f,'sqp_basin_crosssolver_test_corrected.csv'));
v=c.h_samples(r.channel,:).*c.S_pga;
ex=(10/.027153)*v*C;
L=max(ex,[],2)+log(mean(exp(ex-max(ex,[],2)),2));
fprintf('Step 3 N %d, max log error %.3g. Flagged both %d. PGA stationary %d.\n',height(r),max(abs(L-r.pga_final_obj)),sum(r.scp_converged_to_mrt & r.pga_converged_to_mrt),sum(r.pga_stationarity_pass));

