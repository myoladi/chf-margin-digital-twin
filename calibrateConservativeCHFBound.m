function cal = calibrateConservativeCHFBound(qhatCal, qexpCal, alpha)
%CALIBRATECONSERVATIVECHFBOUND  Calibrate a conservative CHF lower bound.
%   CAL = CALIBRATECONSERVATIVECHFBOUND(QHATCAL, QEXPCAL, ALPHA) is the
%   calibration step of the conservative lower-bound CHF engine that feeds
%   the transient digital-twin safety-margin monitor. Using held-out
%   calibration data it produces a distribution-free, finite-sample bound
%   q''_CHF,LCB such that, under exchangeability, the unsafe event (true CHF
%   below the bound) occurs with probability at most ALPHA.
%
%   Inputs:
%       qhatCal - point CHF predictions on the calibration set [W/m^2], > 0
%       qexpCal - measured CHF on the calibration set          [W/m^2], > 0
%       alpha   - target unsafe-overprediction level in (0,1), e.g. 0.05
%
%   Output struct CAL:
%       logLowerOffset - log-space offset for the one-sided lower bound
%       logAbsOffset   - log-space half-width for a two-sided interval
%       alpha          - stored target level
%       nCal           - calibration sample count
%
%   Calibration works in log space, consistent with the residual-learning
%   target r = ln(q''_exp / q''_pred):
%       e_i = ln(qexpCal_i) - ln(qhatCal_i)
%   The one-sided lower bound uses the finite-sample conformal ALPHA-quantile
%   of e (order statistic floor(alpha*(n+1))); the two-sided interval uses
%   the (1-ALPHA)-quantile of |e|.
%
%   See also CONSERVATIVECHFBOUND, CHFTHERMALMARGIN, CHFSAFETYMETRICS.

arguments
    qhatCal (:,1) double {mustBePositive}
    qexpCal (:,1) double {mustBePositive}
    alpha   (1,1) double {mustBeInRange(alpha, 0, 1, "exclusive")}
end

if numel(qhatCal) ~= numel(qexpCal)
    error("conservativeCHFBound:sizeMismatch", ...
        "qhatCal and qexpCal must have the same number of elements.");
end

n = numel(qhatCal);
e = log(qexpCal) - log(qhatCal);

% One-sided lower bound: finite-sample conformal alpha-quantile of residuals.
% Rank floor(alpha*(n+1)) guarantees P(true CHF < bound) <= alpha.
kLower = floor(alpha * (n + 1));
kLower = min(max(kLower, 1), n);
eSorted = sort(e, "ascend");
logLowerOffset = eSorted(kLower);

% Two-sided interval half-width: conformal (1-alpha)-quantile of |residuals|.
kAbs = ceil((1 - alpha) * (n + 1));
kAbs = min(max(kAbs, 1), n);
absSorted = sort(abs(e), "ascend");
logAbsOffset = absSorted(kAbs);

cal = struct( ...
    "logLowerOffset", logLowerOffset, ...
    "logAbsOffset",   logAbsOffset, ...
    "alpha",          alpha, ...
    "nCal",           n);
end
