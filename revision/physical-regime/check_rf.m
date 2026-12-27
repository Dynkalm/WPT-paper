function R = check_rf(C,T,out,cfg)
% Reference quadrature for every returned vector. Even and odd samples of
% the 800k grid give the ordinary and half-cell-shifted 400k rules.
Q = cfg.Q; assert(Q==400000);
[casesFound,j] = ismember(T.id,C.id); assert(all(casesFound));
B = C{j,"h"+(1:16)}.*(cfg.alpha*sqrt(C.PT(j)));
U = T{:,"u"+(1:16)}; amplitudes = U.*B;
q = (0:Q)';
D = cospi(mod(q*cfg.k',2*Q)/Q);
weights = [1;2*ones(Q-1,1);1]/(2*Q);
even = weights.*(mod(q,2)==0);
n = height(T); checks = zeros(n,8); G = zeros(n,16);
for i = 1:16:n
    r = i:min(i+15,n);
    x = D*amplitudes(r,:)';
    watts = ((weights'*(x.^2))'*(cfg.eta*cfg.VT)^2/cfg.Rs);
    top = max(x); y = exp(x-top);
    F = weights'*y; L = top+log(F);
    lo = top+log(2*(even'*y)); shift = top+log(2*((weights-even)'*y));
    grad = (D'*(weights.*y)./F)'.*B(r,:);
    G(r,:) = grad;
    v = max(0,U(r,:)+grad./log(besseli(0,max(B(r,:),[],2))));
    pg = vecnorm(v./max(vecnorm(v,2,2),1)-U(r,:),2,2);
    checks(r,:) = [lo',shift',L',watts,pg,abs(lo'-L'),abs(shift'-L'),abs(L'-T.L(r))];
end
envError = zeros(n,1);
for k = unique(T.id)'
    p = physical_problem(C(C.id==k,:),cfg);
    for i = find(T.id==k)'
        [~,g] = physical_eval(U(i,:)',p);
        envError(i) = norm(g-G(i,:)',Inf);
    end
end
R = [T(:,{'id','run'}),array2table(checks,'VariableNames', ...
    {'L400','shift400','L800','energy_W','pg800','refinement','shiftError','valueError'})];
R.gradientError = envError; R.powerError = abs(R.energy_W-T.rf_W);
R.pgError = abs(R.pg800-T.pg);
assert(max(R.valueError)<1e-10 && max(R.refinement)<1e-10 && max(R.shiftError)<1e-10);
assert(max(R.gradientError)<1e-9 && max(R.pgError)<1e-9 && max(R.powerError)<1e-13);
assert(isequal(R.pg800<=cfg.pgTol,T.pg<=cfg.pgTol));
R.gap800 = T.bestL-R.L800;
writetable(R,fullfile(out,'rf_reference.csv'));
end
