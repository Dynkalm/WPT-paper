function [T,direction] = single_tone_checks(b)
%SINGLE_TONE_CHECKS Local and sufficient global tests for continuous time.
% The first strongest tone breaks exact ties only to identify a test point.
% The global tests never label a tied strongest tone as a unique optimum.
n = size(b,1);
[peak,strongest] = max(b,[],2);
lambda = peak.*besseli(1,peak)./besseli(0,peak);
direction = zeros(size(b)); rho = zeros(n,1);
closedRatio = zeros(n,1); intervalRatio = closedRatio;
closedSec = zeros(n,1); intervalSec = closedSec; uniquePeak = false(n,1);
for r = 1:n
    i = strongest(r);
    keep = [1:i-1 i+1:size(b,2)];
    tail = b(r,keep);
    uniquePeak(r) = all(tail<peak(r));
    coupled = (keep'+keep==2*i); % diagonal zero because i is omitted
    diagonal = tail.^2/2;
    pairs = (tail'.*tail/2).*coupled;
    % Raw second moment under the tilted distribution. The omitted tones
    % have zero tilted means; no centering correction survives at e_i.
    a = peak(r);
    J0 = besseli(0,a);
    M = diag(diagonal)+pairs*(besseli(2,a)/J0);
    [V,E] = eig(M,'vector');
    [~,j] = max(E);
    d = abs(V(:,j));
    direction(r,keep) = d';
    rho(r) = d'*M*d;
    assert(abs(rho(r)-max(E))<1e-10*max(1,max(E)));

    % Global tests compare F=exp(L), not L, to F(e_i) for all possible
    % amplitudes t of tone i. Report additional cost after local eigenpair.
    start = tic;
    B = norm(tail);
    closedRatio(r) = remainder(B)*J0*rho(r)/(J0-1);
    closedSec(r) = toc(start);

    start = tic;
    t = (0:256)'/256;
    J = besseli(0,a*t);
    U = moment_radius(J(2:end),besseli(2,a*t(2:end)),diagonal,pairs);
    left = t(1:end-1);
    loss = (J0-J(1:end-1))./(1-left.^2);
    intervalRatio(r) = max(remainder(B*sqrt(1-left.^2)).*U./loss);
    intervalSec(r) = toc(start);
end
margin = lambda-rho;
guard = 1e-10*max([ones(n,1) lambda rho],[],2);
local = repmat("boundary",n,1);
local(margin>guard) = "strict";
local(margin<-guard) = "improve";
closedPass = uniquePeak & closedRatio<1-1e-10;
intervalPass = uniquePeak & intervalRatio<1-1e-10;
T = table(strongest,lambda,rho,margin,local,closedRatio,intervalRatio, ...
    closedPass,intervalPass,closedSec,intervalSec);
end

function value = remainder(z)
% Monotone scalar majorant for (exp(y)-1-y)/y^2 on |y|<=z.
small = z<1e-4;
value = zeros(size(z));
x = z(small);
value(small) = .5+x.*(1/6+x.*(1/24+x.*(1/120+x/720)));
x = z(~small);
value(~small) = (expm1(x)-x)./x.^2;
end

function radius = moment_radius(J0,J2,diagonal,pairs)
% The reflection j -> 2*i-j forms disjoint pairs. Thus the unnormalized
% covariance numerator has only singleton and symmetric 2-by-2 blocks.
radius = max(diagonal)*J0;
[j,k,m] = find(triu(pairs,1));
for p = 1:numel(m)
    u = diagonal(j(p));
    v = diagonal(k(p));
    radius = max(radius,.5*(u+v)*J0+hypot(.5*(u-v)*J0,m(p)*J2));
end
end
