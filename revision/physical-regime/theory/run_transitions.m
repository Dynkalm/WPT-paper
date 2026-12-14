function T = run_transitions(cases,physical,out,cfg)
%RUN_TRANSITIONS Locate loss of singleton stability for each fixed shape.
% x = b_i = alpha*sqrt(p_max). Channel ratios stay fixed as x varies.
% This solves one scalar equation per shape, without sweeping drive or
% searching the objective. See README.md for the reduction and edge cases.
assert(isequal(cases.id,physical.id));
shape = unique(string(cases.shape),'stable');
n = numel(shape);
tied = false(n,1);
strongest = zeros(n,1); probeRows = zeros(n,1); threshold = zeros(n,1);
criticalX = nan(n,1); rootMargin = nan(n,1); criticalPT_W = nan(n,1);
seriesError = nan(n,1);
for j = 1:n
    rows = find(string(cases.shape)==shape(j));
    probeRows(j) = numel(rows);
    H = cases{rows,compose("h%d",1:16)};
    [peak,idx] = max(H,[],2);
    x = cfg.alpha*sqrt(cases.PT(rows)).*peak;
    assert(all(idx==idx(1)) && all(physical.strongest(rows)==idx));
    i = idx(1);
    strongest(j) = i;
    r = H(1,:)/peak(1);
    assert(max(abs(H./peak-r),[],'all')<1e-12);
    keep = [1:i-1 i+1:16];
    tied(j) = any(r(keep)==1);
    seriesError(j) = max(abs(arrayfun(@series_ratio,x)-ratio(x)));

    if tied(j)
        % A second leader supplies a diagonal curvature of x^2/2.
        % It is already unstable at every positive drive. No positive root.
        threshold(j) = .5;
        assert(all(physical.local(rows)=="improve"));
        continue
    end
    % With a=r_k^2, c=r_l^2, a symmetric pair requires
    % f > (a+c-2ac)/(2(1-ac)). This dominates both individual diagonals.
    q = r.^2;
    pair = (keep'+keep==2*i);
    [k,l] = find(triu(pair,1));
    a = q(keep(k)); c = q(keep(l));
    gate = (a.*(1-c)+c.*(1-a))./(2*(1-a.*c));
    threshold(j) = max([q(keep)/2 gate(:)']);
    assert(threshold(j)>0 && threshold(j)<.5);

    % Since I1/I0<1, 1/threshold is a valid right bracket. Use
    % exponentially scaled Bessel functions, even for faraway roots.
    lo = 0; hi = 1/threshold(j);
    for it = 1:70
        mid = (lo+hi)/2;
        if ratio(mid)>threshold(j), lo = mid; else, hi = mid; end
    end
    z = (lo+hi)/2;
    criticalX(j) = z;
    seriesError(j) = max(seriesError(j),abs(series_ratio(z)-threshold(j)));
    % Cross-check the scalar reduction against the FULL matrix using I2
    % directly. Do not replace I2/I0 by the recurrence in this check.
    v = r(keep);
    M = diag(v.^2/2)+(v'.*v/2).*pair*(besseli(2,z,1)/besseli(0,z,1));
    rootMargin(j) = ratio(z)-max(eig(M));
    predicted = repmat("boundary",numel(x),1);
    predicted(x<z) = "strict";
    predicted(x>z) = "improve";
    decisive = physical.local(rows)~="boundary";
    assert(all(predicted(decisive)==physical.local(rows(decisive))));
    if ismember("raw"+i,string(cases.Properties.VariableNames))
        rawPeak = cases{rows(1),"raw"+i};
        criticalPT_W(j) = (z/(cfg.alpha*rawPeak))^2;
    end
end
assert(max(seriesError)<1e-12 && all(abs(rootMargin(~tied))<1e-12));
criticalDbm = 10*log10(1e3*(criticalX/cfg.alpha).^2);
criticalS = nan(n,1);
for j = 1:n
    first = find(string(cases.shape)==shape(j),1);
    h = cases{first,compose("h%d",1:16)};
    criticalS(j) = criticalX(j)*norm(h)/max(h);
end
criticalPeakV = cfg.eta*cfg.VT*criticalX;
T = table(shape,strongest,tied,threshold,criticalX,criticalDbm, ...
    criticalPT_W,criticalS,criticalPeakV,probeRows,seriesError,rootMargin);
writetable(T,fullfile(out,'transitions.csv'));
end

function y = ratio(x)
y = besseli(1,x,1)./(x.*besseli(0,x,1));
end

function y = series_ratio(x)
% Independent power-series ratio. Center log weights to avoid overflow.
% The finite sum checks implementation agreement, not interval arithmetic.
m = 0:ceil(x+40);
logWeight = 2*m*log(x/2)-2*gammaln(m+1);
w = exp(logWeight-max(logWeight));
y = sum(w./(2*(m+1)))/sum(w);
end
