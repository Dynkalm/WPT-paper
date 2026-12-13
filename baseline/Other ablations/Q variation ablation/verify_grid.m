function verify_grid(outdir)
% VERIFY_GRID MATLAB counterpart of verify_grid.py; no toolboxes required.
% Run: verify_grid('matlab_results')
% Python was executed for the supplied results. This MATLAB port was not run.
if nargin < 1, outdir = 'matlab_results'; end
if ~exist(outdir,'dir'), mkdir(outdir); end
N = 16;
df = 625e3; T = 1/df;
omega = 2*pi*(910e6 + df*(1:N)).';
alpha = sqrt(2*50)/(1.05*0.02586);
cases = {'audit_original_1W','development_10W','development_10W'};
modes = {'fixed_MRT','scp_endpoint','fixed_MRT'};
channels = {linspace(.1,.5,N).',linspace(.1,1,N).',linspace(.1,1,N).'};
powers = [1,10,10];
grids = {[2000 0;10000 0;100000 0;200000 0;400000 0;800000 0;10000 .5;100000 .5;400000 .5], ...
         [100000 0;200000 0;400000 0;800000 0], ...
         [100000 0;100000 .5;400000 0;400000 .5]};
rows = struct([]); allocations = struct([]); corrections = struct([]);
for k = 1:3
    h = channels{k}; P = powers(k); gs = grids{k};
    first = numel(rows)+1;
    for j = 1:size(gs,1)
        Q = gs(j,1); shift = gs(j,2);
        t = ((0:Q-1)+shift)*T/Q;
        tau = mod(t+T/2,T)-T/2;
        C = cos(omega*tau);
        s = sqrt(P)*h/norm(h);
        iterations = 0; step_met = false;
        if strcmp(modes{k},'scp_endpoint')
            for iterations = 1:40
                [~,phi] = eval_point(s,h,C,alpha);
                g = h.*phi;
                assert(all(g>0),'Positive-gradient assumption failed');
                ns = sqrt(P)*g/norm(g);
                if norm(ns-s)<1e-13, s=ns; step_met=true; break; end
                s = ns;
            end
        end
        [L,phi] = eval_point(s,h,C,alpha);
        g = alpha*h.*phi;
        mapped = sqrt(P)*g/norm(g);
        trial = max(s+1e-3*g,0);
        trial = trial*min(1,sqrt(P)/norm(trial));
        a = h.*s; A = sum(a); om = sum(a.*omega)/A;
        delta = omega-om;
        theta = mod(om*tau+pi,2*pi)-pi;
        variance = sum(a.*delta.^2)/A;
        x = alpha*A-alpha*A/2*(theta.^2+variance*tau.^2);
        w = exp(x-max(x)); w = w/sum(w);
        U = sum(w.*theta.^2); V = sum(w.*theta.*tau); Z = sum(w.*tau.^2);
        pred = 1-.5*(U+2*delta*V+delta.^2*Z);
        r = struct('case',cases{k},'allocation',modes{k},'power_W',P, ...
            'Q',Q,'shift_samples',shift,'logF',L,'phi_range',max(phi)-min(phi), ...
            'phi_min',min(phi),'phi_max',max(phi),'phi_max_min_ratio',max(phi)/min(phi), ...
            'cosine_to_MRT',dot(s,h)/(norm(s)*norm(h)), ...
            'angle_to_MRT_deg',angle_deg(s,h), ...
            'fixed_point_residual_relative',norm(mapped-s)/sqrt(P), ...
            'projected_gradient_norm_alpha_0p001',norm(trial-s)/1e-3, ...
            'approximation_max_abs_phi_error',max(abs(phi-pred)), ...
            'approximation_range_relative_error_pct',100*abs((max(pred)-min(pred))/(max(phi)-min(phi))-1), ...
            'scp_iterations',iterations,'scp_step_tolerance_met',step_met, ...
            'reference_Q',0,'logF_minus_reference',0,'F_relative_difference_pct',0, ...
            'phi_range_relative_difference_pct',0,'angle_to_reference_allocation_deg',0);
        rows(end+1) = r; %#ok<AGROW>
        ar = struct('case',cases{k},'allocation',modes{k},'Q',Q,'shift_samples',shift);
        pr = ar;
        for n = 1:N, ar.(sprintf('s%d',n))=s(n); pr.(sprintf('phi%d',n))=phi(n); end
        allocations(end+1)=ar; corrections(end+1)=pr; %#ok<AGROW>
        fprintf('%s %s Q=%d shift=%g logF=%.12f range=%.12g angle_MRT=%.9g deg\n', ...
            cases{k},modes{k},Q,shift,L,r.phi_range,r.angle_to_MRT_deg);
    end
    last = numel(rows);
    indices = first:last;
    aligned = indices([rows(indices).shift_samples]==0);
    [~,pos] = max([rows(aligned).Q]); ri = aligned(pos);
    ref = rows(ri);
    sr = zeros(N,1);
    for n=1:N, sr(n)=allocations(ri).(sprintf('s%d',n)); end
    for j=indices
        sj = zeros(N,1);
        for n=1:N, sj(n)=allocations(j).(sprintf('s%d',n)); end
        rows(j).reference_Q=ref.Q;
        rows(j).logF_minus_reference=rows(j).logF-ref.logF;
        rows(j).F_relative_difference_pct=100*expm1(rows(j).logF-ref.logF);
        rows(j).phi_range_relative_difference_pct=100*(rows(j).phi_range/ref.phi_range-1);
        rows(j).angle_to_reference_allocation_deg=angle_deg(sj,sr);
    end
end
writetable(struct2table(rows),fullfile(outdir,'grid_results.csv'));
writetable(struct2table(allocations),fullfile(outdir,'allocations.csv'));
writetable(struct2table(corrections),fullfile(outdir,'corrections.csv'));
end

function [L,phi] = eval_point(s,h,C,alpha)
x = alpha*(h.*s).'*C;
peak = max(x); w = exp(x-peak); total = sum(w); w = w/total;
L = peak+log(total)-log(numel(x)); phi = C*w.';
end

function deg = angle_deg(a,b)
a=a/norm(a); b=b/norm(b); c=dot(a,b);
deg=atan2(norm(a-c*b),c)*180/pi;
end
