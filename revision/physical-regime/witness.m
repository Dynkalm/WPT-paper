function W = witness(C,out,cfg)
% Diagnostic outside the ten-shape pilot. Investigate the strict nonglobal
% maximum flagged by a scan of the workbook, without changing its cohort.
c = C(C.shape=="W13" & C.level==-15 & C.mode=="controlled",:);
p = physical_problem(c,cfg); [U,names] = physical_starts(p.h,c.shape,cfg);
rows = {}; k = 0;
for a = [1 3 4]
    for solver = cfg.solvers
        k = k+1; [u,r] = solve_physical(U(:,a),p,solver,cfg);
        d = check_endpoint(u,p,cfg);
        d.id = c.id; d.run = k; d.solver = solver; d.start = names(a);
        d.u = u'; d.x = U(:,a)';
        for key = string(fieldnames(r))', d.(key) = r.(key); end
        rows{k} = d; %#ok<AGROW>
    end
end
W = struct2table(vertcat(rows{:}));
U = W.u; X = W.x; W.u = []; W.x = [];
W = [W,array2table(U,'VariableNames',"u"+(1:16)),array2table(X,'VariableNames',"x"+(1:16))];
W.bestL = repmat(max(W.L(W.stationary)),height(W),1);
W.gap = W.bestL-W.L;
assert(physical_eval(p.mrt,p)>p.scale && any(W.stationary & W.gap>.08));
writetable(W,fullfile(out,'witness.csv'));
end
