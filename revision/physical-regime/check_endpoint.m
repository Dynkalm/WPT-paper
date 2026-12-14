function d = check_endpoint(u,p,cfg)
% Recompute the delivered vector exactly as returned, independent of solver flags.
[L,g] = physical_eval(u,p); phi = g./p.b; g = g/p.scale;
d.L = L; d.feas = max([0;-u;norm(u)-1]);
d.pg = norm(project_ball(u+g)-u);
lambda = max(0,u'*g/max(u'*u,eps)); mu = max(0,lambda*u-g);
d.kkt = max([norm(g-lambda*u+mu);norm(u.*mu);abs(lambda*(1-norm(u)));d.feas]);
d.stationary = d.feas<=cfg.feasTol && d.pg<=cfg.pgTol;
d.rf_W = p.PT*sum((p.h.*u).^2); d.rf_dBm = 10*log10(1000*d.rf_W);
d.peak_V = sqrt(2*cfg.Rs*p.PT)*(p.h'*u); d.over1V = d.peak_V>=1;
d.exponent = p.b'*u;
d.dc_V = fzero(@(v) v/(cfg.eta*cfg.VT)+log1p(v/(cfg.Is*cfg.RL))-L,[0 cfg.eta*cfg.VT*L]);
d.dc_W = d.dc_V^2/cfg.RL;
d.cosMRT = (p.mrt'*u)/norm(u); d.cosTone = u(p.i)/norm(u);
active = u>0 & u>=cfg.support*max(u); d.active = nnz(active);
d.concentration = max(u.^2)/sum(u.^2);
d.phiCV = NaN; d.phiRange = NaN; d.phiRatio = NaN;
if any(active)
    d.phiCV = std(phi(active),1)/max(abs(mean(phi(active))),eps);
    d.phiRange = max(phi(active))-min(phi(active));
    if min(phi(active))>1e-12, d.phiRatio = max(phi(active))/min(phi(active)); end
end
d.phiCos = p.mrt'*g/norm(g);
d.activeMass = norm(p.mrt(active));
end
