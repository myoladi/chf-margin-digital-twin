function m = chfErrorMetrics(qPred, qMeas)
%CHFERRORMETRICS  Error metrics for CHF predictions vs measurements.
%   M = CHFERRORMETRICS(QPRED, QMEAS) returns a struct of error metrics used
%   throughout the physics-baseline audit and the hybrid-engine evaluation.
%
%   Inputs (equal-length column vectors):
%       qPred - predicted CHF [W/m^2]
%       qMeas - measured  CHF [W/m^2], > 0
%
%   Output struct M:
%       n         - number of points
%       MARE      - mean absolute relative error [%]
%       RMSE      - root-mean-square error [W/m^2]
%       rRMSE     - relative RMSE [%]
%       ratioMean - mean of predicted/measured
%       ratioStd  - std of predicted/measured (the OECD/NEA benchmark metric)
%
%   See also CHFCOVERAGE, FITLOGLINEARCHF.

arguments
    qPred (:,1) double
    qMeas (:,1) double {mustBePositive}
end

if numel(qPred) ~= numel(qMeas)
    error("chfBaseline:sizeMismatch", ...
        "qPred and qMeas must have the same length.");
end

err = qPred - qMeas;
ratio = qPred ./ qMeas;

m.n         = numel(qMeas);
m.MARE      = mean(abs(err) ./ qMeas) * 100;
m.RMSE      = sqrt(mean(err.^2));
m.rRMSE     = sqrt(mean((err ./ qMeas).^2)) * 100;
m.ratioMean = mean(ratio);
m.ratioStd  = std(ratio);
end
