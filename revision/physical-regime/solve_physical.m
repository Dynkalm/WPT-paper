function [u,run] = solve_physical(u0,p,solver,cfg)
% All three maximize L / L_single. Only the endpoint checker decides acceptance.
u = u0; nf = 0; ng = 0; it = 0; flag = 0; reason = "iteration_limit";
timer = tic;
if solver=="SQP"
    options = optimoptions('fmincon','Algorithm','sqp','Display','off', ...
        'SpecifyObjectiveGradient',true,'SpecifyConstraintGradient',true, ...
        'ConstraintTolerance',1e-11,'StepTolerance',1e-12, ...
        'OptimalityTolerance',1e-9,'MaxIterations',cfg.maxIter, ...
        'MaxFunctionEvaluations',10000);
    [u,~,flag,info] = fmincon(@cost,u0,[],[],[],[],zeros(size(u0)),[],@budget,options);
    it = info.iterations; reason = "fmincon_"+string(flag);
else
    step = 1;
    for j = 0:cfg.maxIter
        [f,g] = cost(u); f = -f; g = -g;
        if norm(project_ball(u+g)-u)<=cfg.pgTol
            flag = 1; reason = "projected"; break
        end
        if j==cfg.maxIter, break, end
        if solver=="SCP"
            v = max(g,0);
            if norm(v)==0, flag = -1; reason = "zero_gradient"; break, end
            v = v/norm(v);
        elseif solver=="PGA"
            % Accept ascent relative to the actual projected displacement.
            ok = false;
            for bt = 1:50
                v = project_ball(u+step*g); delta = v-u;
                if norm(delta)<=32*eps, break, end
                trial = -cost(v);
                if trial>f && trial>=f+1e-4*(g'*delta)
                    ok = true; step = min(16,step*1.5); break
                end
                step = .5*step;
            end
            if ~ok, flag = -2; reason = "armijo_stalled"; break, end
        else
            error("Unknown method %s",solver);
        end
        assert(all(isfinite(v)) && min(v)>=0 && norm(v)<=1+cfg.feasTol);
        it = it+1; u = v;
    end
end
run.seconds = toc(timer); run.iterations = it;
run.nf = nf; run.ng = ng; run.flag = flag; run.stop = reason;
    function [f,g] = cost(x)
        nf = nf+1;
        if nargout>1
            [f,g] = physical_eval(x,p); ng = ng+1; g = -g/p.scale;
        else
            f = physical_eval(x,p);
        end
        f = -f/p.scale;
    end
end

function [c,ceq,g,geq] = budget(x)
c = x'*x-1; ceq = []; g = 2*x; geq = [];
end
