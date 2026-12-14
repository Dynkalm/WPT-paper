function [labels,reps] = endpoint_classes(T,cfg,factor)
% No quality, sparsity or reachability filter. Fixed first-return order.
% Call separately for each physical case. A zero label marks infeasibility.
X = T{:,"u"+(1:16)};
labels = zeros(height(T),1); reps = zeros(0,1);
for k = 1:height(T)
    if T.feas(k)>cfg.feasTol, continue, end
    closeL = abs(T.L(reps)-T.L(k))./max(abs(T.L(reps)),1e-12)<=factor*cfg.clusterL;
    closeU = vecnorm(X(reps,:)-X(k,:),2,2)<=factor*cfg.clusterU;
    j = find(closeL & closeU,1);
    if isempty(j)
        reps(end+1,1) = k; j = numel(reps);
    end
    labels(k) = j;
end
end
