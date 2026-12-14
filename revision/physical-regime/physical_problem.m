function p = physical_problem(c,cfg)
% Freeze the link and normalization before drawing a start or choosing a solver.
p.h = c{1,"h"+(1:16)}'; p.PT = c.PT;
p.b = cfg.alpha*sqrt(c.PT)*p.h;
p.scale = log(besseli(0,max(p.b)));
p.mrt = p.h/norm(p.h); [~,p.i] = max(p.h);
% Complex conjugate nodes have the same real contributions.
M = cfg.M; assert(mod(M,2)==0);
p.E = exp((2i*pi/M)*(0:M/2)'*(cfg.k-cfg.k(1))');
p.w = [1;2*ones(M/2-1,1);1]/M;
end
