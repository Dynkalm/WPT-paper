function [U,names] = physical_starts(h,shape,cfg)
% The stream is keyed to shape, so random directions stay paired across levels.
[~,ix] = sort(h,'descend');
e = zeros(size(h)); e(ix(1)) = 1;
pair = e; pair(ix(2)) = 1;
% Use positional weights in a small integer range, even for long names.
key = mod(sum(double(char(shape)).*37.^(0:strlength(shape)-1)),2^31);
s = RandStream('mt19937ar','Seed',cfg.seed + key);
U = [h,ones(size(h)),e,e+.01*(1-e)/sqrt(numel(e)-1),pair,1./h,abs(randn(s,numel(h),2))];
U = U./vecnorm(U);
names = ["MRT","uniform","strongest","perturbed","two","inverse","random1","random2"];
end
