function model = fitAnchoredLogLinearCHF(T, anchorFcn, opts)
%FITANCHOREDLOGLINEARCHF  Physics anchored base: correlation times a learned correction.
%   MODEL = FITANCHOREDLOGLINEARCHF(T, ANCHORFCN) fits, on the uniform data,
%       ln q''_CHF = ln q''_anchor(x) + c(x),   c(x) = beta_0 + beta' z(x)
%   where q''_anchor is an inlet conditions CHF correlation developed on a wide
%   database (Bowring, Katto and Ohno) supplied as ANCHORFCN(T) [W/m^2], and
%   z(x) are the standardized base features of CHFFEATUREMATRIX. At prediction
%   (PREDICTANCHOREDLOGLINEARCHF, reached through PREDICTLOGLINEARCHF) the
%   learned correction is attenuated outside the trained feature box,
%       ln q'' = ln q''_anchor + w(x) c(x),   w = exp(-s(x) / tau),
%   with s the box exceedance in training standard deviation units, so that in
%   an untrained regime the prediction relaxes to the physics correlation rather
%   than to a polynomial extrapolation of the learned base.
%
%   MODEL fields: beta, mu, sigma, featureNames, featureFcn, anchorFcn, boxLo,
%   boxHi, boxSigma, gateTau, gateCorrection.
%
%   See also PREDICTANCHOREDLOGLINEARCHF, FITLOGLINEARCHF, BOWRINGCHF, KATTOOHNOCHF.
arguments
    T table
    anchorFcn (1,1) function_handle
    opts.FeatureFcn (1,1) function_handle = @chfFeatureMatrix
    opts.GateTau (1,1) double {mustBePositive} = 2
    opts.GateCorrection (1,1) logical = true
end
[X, names] = opts.FeatureFcn(T);
qa = anchorFcn(T);
y = log(double(T.HeatFlux)) - log(qa(:));
mu = mean(X, 1); sigma = std(X, 0, 1); sigma(sigma == 0) = 1;
Xs = (X - mu) ./ sigma;
ok = isfinite(y) & all(isfinite(Xs), 2);   % rows where the anchor correlation is undefined do not enter the fit
beta = [ones(nnz(ok), 1), Xs(ok, :)] \ y(ok);
model = struct("beta", beta, "mu", mu, "sigma", sigma, "featureNames", names, ...
    "featureFcn", opts.FeatureFcn, "anchorFcn", anchorFcn, ...
    "boxLo", min(X, [], 1), "boxHi", max(X, [], 1), "boxSigma", sigma, ...
    "gateTau", opts.GateTau, "gateCorrection", opts.GateCorrection);
end
