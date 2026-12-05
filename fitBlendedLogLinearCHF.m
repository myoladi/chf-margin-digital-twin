function model = fitBlendedLogLinearCHF(T, anchorFcn, opts)
%FITBLENDEDLOGLINEARCHF  Empirical base inside its support, physics anchored base outside.
%   MODEL = FITBLENDEDLOGLINEARCHF(T, ANCHORFCN) fits both the log linear base
%   (FITLOGLINEARCHF) and the correlation anchored base
%   (FITANCHOREDLOGLINEARCHF) on the uniform data and blends them at
%   prediction in log space,
%       ln q'' = w(x) ln q''_LL(x) + (1 - w(x)) ln q''_A(x),   w = exp(-s(x)/tau),
%   where s is the box exceedance of the log linear training features in
%   training standard deviation units. Inside the sampled envelope (s = 0) the
%   prediction is the empirical fit; outside it relaxes to the correlation
%   anchored model, whose own learned correction is attenuated in the same way.
%   Reached through PREDICTLOGLINEARCHF, which dispatches on the blend field.
%
%   See also FITLOGLINEARCHF, FITANCHOREDLOGLINEARCHF, PREDICTBLENDEDLOGLINEARCHF.
arguments
    T table
    anchorFcn (1,1) function_handle
    opts.FeatureFcn (1,1) function_handle = @chfFeatureMatrix
    opts.GateTau (1,1) double {mustBePositive} = 2
end
ll = fitLogLinearCHF(T, "FeatureFcn", opts.FeatureFcn);
an = fitAnchoredLogLinearCHF(T, anchorFcn, "FeatureFcn", opts.FeatureFcn, "GateTau", opts.GateTau);
X = opts.FeatureFcn(T);
sigma = std(X, 0, 1); sigma(sigma == 0) = 1;
model = struct("blend", true, "ll", ll, "an", an, "featureFcn", opts.FeatureFcn, ...
    "featureNames", ll.featureNames, "boxLo", min(X, [], 1), "boxHi", max(X, [], 1), ...
    "boxSigma", sigma, "gateTau", opts.GateTau);
end
