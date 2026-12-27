function [L,g] = physical_eval(u,p)
% Discrete envelope average, using exponentially scaled Bessel values.
% Centering by rmax keeps intermediate terms bounded even at SQP trial points.
z = p.E*(p.b.*u); r = abs(z); rmax = max(r);
weights = p.w.*exp(r-rmax);
Fscaled = weights'*besseli(0,r,1);
L = rmax+log(Fscaled);
if nargout>1
    d = besseli(1,r,1)./max(r,realmin);
    d(r==0) = .5;
    g = p.b.*real(p.E'*(weights.*d.*z))/Fscaled;
end
end
