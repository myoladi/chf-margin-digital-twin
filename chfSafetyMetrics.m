function metrics = chfSafetyMetrics(qexp, qLCB, qL, qU)
%CHFSAFETYMETRICS  Safety-oriented evaluation of CHF bounds.
%   METRICS = CHFSAFETYMETRICS(QEXP, QLCB, QL, QU) reports calibration and
%   safety metrics for the conservative lower-bound CHF engine on a test set.
%
%   Inputs (equal-size arrays):
%       qexp - measured CHF                       [W/m^2]
%       qLCB - conservative one-sided lower bound [W/m^2]
%       qL   - lower edge of two-sided interval   [W/m^2]
%       qU   - upper edge of two-sided interval   [W/m^2]
%
%   Output struct METRICS:
%       unsafeOverpredictionRate - fraction with qLCB > qexp (target <= alpha)
%       picp                     - prediction-interval coverage probability
%       mpiw                     - mean prediction-interval width [W/m^2]
%
%   The unsafe-overprediction rate is the key safety metric: it counts cases
%   where the conservative lower bound still sits ABOVE the true CHF, i.e.
%   where the engine would over-state the available margin.
%
%   See also CONSERVATIVECHFBOUND, CHFTHERMALMARGIN.

arguments
    qexp (:,1) double
    qLCB (:,1) double
    qL   (:,1) double
    qU   (:,1) double
end

n = numel(qexp);
if ~isequal(n, numel(qLCB), numel(qL), numel(qU))
    error("conservativeCHFBound:sizeMismatch", ...
        "All inputs must have the same number of elements.");
end

metrics.unsafeOverpredictionRate = mean(qLCB > qexp);
metrics.picp = mean(qexp >= qL & qexp <= qU);
metrics.mpiw = mean(qU - qL);
end
