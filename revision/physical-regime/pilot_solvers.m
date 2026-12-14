function T = pilot_solvers(C,out,cfg)
% One block per frozen link. Replay EVERY feasible primary class from its
% first representative. Parent is the within-case primary run index.
blocks = cell(nnz(C.pilot),1); j = 0;
for ix = find(C.pilot)'
    j = j+1; c = C(ix,:); p = physical_problem(c,cfg);
    [U,names] = physical_starts(p.h,c.shape,cfg);
    runs = cell(24,1); k = 0;
    for a = 1:size(U,2)
        for solver = cfg.solvers
            k = k+1;
            runs{k} = one(c,p,U(:,a),solver,"primary",names(a),k,0,cfg);
        end
    end
    primary = flatten(runs); [~,reps] = endpoint_classes(primary,cfg,1);
    for parent = reps'
        x = primary{parent,"u"+(1:16)}';
        for solver = cfg.solvers
            k = k+1;
            runs{k} = one(c,p,project_ball(x),solver,"replay", ...
                "from_"+primary.solver(parent),k,parent,cfg);
        end
    end
    t = flatten(runs);
    t.class = endpoint_classes(t,cfg,1);
    t.tight = endpoint_classes(t,cfg,.1); t.loose = endpoint_classes(t,cfg,10);
    % Validate the two analytic baselines even if a solver stopped early.
    best = max([t.L(t.stationary);p.scale;physical_eval(p.mrt,p)]);
    t.bestL = repmat(best,k,1); t.gap = best-t.L;
    t.lossF = -expm1(-t.gap); t.matched = t.stationary & abs(t.gap)<=cfg.gapTol*max(1,abs(best));
    assert(any(t.matched),'No validated endpoint matched the references for id %d',ix);
    blocks{j} = t;
    save(fullfile(out,sprintf('checkpoint_%03d.mat',ix)),'t');
    fprintf('%d/%d id=%d %s %g  classes=%d pass=%d time=%.2fs\n', ...
        j,numel(blocks),ix,c.shape,c.level,numel(reps),nnz(t.stationary),sum(t.seconds));
end
T = vertcat(blocks{:});
assert(nnz(T.phase=="primary")==1824);
writetable(T,fullfile(out,'endpoints.csv'));
end

function t = flatten(runs)
t = struct2table(vertcat(runs{:}));
U = t.u; X = t.x; t.u = []; t.x = [];
t = [t,array2table(U,'VariableNames',"u"+(1:16)),array2table(X,'VariableNames',"x"+(1:16))];
end

function row = one(c,p,x,solver,phase,name,index,parent,cfg)
[u,r] = solve_physical(x,p,solver,cfg);
u = full(u(:));
row = check_endpoint(u,p,cfg);
row.id = c.id; row.run = index; row.phase = phase; row.solver = solver;
row.start = name; row.parent = parent; row.u = u'; row.x = x';
for key = string(fieldnames(r))'
    row.(key) = r.(key);
end
end
