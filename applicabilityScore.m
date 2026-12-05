function score = applicabilityScore(Tquery, Ttrain, opts)
%APPLICABILITYSCORE  Out-of-training-range extrapolation score (base features).
%   SCORE = APPLICABILITYSCORE(TQUERY, TTRAIN) returns, per query, the maximum
%   over base features (log10 D, log10 L, log10 P, log10 G, inlet enthalpy; see
%   CHFFEATUREMATRIX) of the standardized distance OUTSIDE the training [min,max]
%   range. SCORE = 0 inside the trained box on every feature; SCORE > 0 (in
%   training-std units) when a query extrapolates beyond the trained range on
%   some feature (e.g. pressure). Thresholding SCORE gives a selective-prediction
%   safeguard: where SCORE is large the conservative bound is untrustworthy and
%   local recalibration is required.
%
%   A support-box (range) score is used rather than Mahalanobis because the
%   failure of interest is range extrapolation in a single feature (pressure),
%   which a covariance-based distance dilutes. Features are the log10-transformed
%   base features, so the 40-fold pressure range is near-uniform in the scored
%   space; the scale is the training standard deviation by default, and
%   opts.Scale = "mad" uses the robust 1.4826 x median absolute deviation.
%
%   See also CHFFEATUREMATRIX, RUNCONFORMALSHIFTAUDIT, CONSERVATIVECHFBOUND.

arguments
    Tquery table
    Ttrain table
    opts.Scale (1,1) string {mustBeMember(opts.Scale, ["std", "mad"])} = "std"
end

Xtr = chfFeatureMatrix(Ttrain);
Xq  = chfFeatureMatrix(Tquery);
lo = min(Xtr, [], 1);
hi = max(Xtr, [], 1);
if opts.Scale == "mad"
    sg = 1.4826 * mad(Xtr, 1, 1);      % robust scale
else
    sg = std(Xtr, 0, 1);
end
sg(sg == 0) = 1;

oob = max(max(0, lo - Xq), max(0, Xq - hi)) ./ sg;   % per-feature exceedance (>= 0)
score = max(oob, [], 2);
end
