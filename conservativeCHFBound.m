function bound = conservativeCHFBound(qhat, cal)
%CONSERVATIVECHFBOUND  Apply a calibrated conservative CHF lower bound.
%   BOUND = CONSERVATIVECHFBOUND(QHAT, CAL) maps point CHF predictions QHAT
%   to a conservative lower bound (and a two-sided interval) using CAL from
%   CALIBRATECONSERVATIVECHFBOUND. This is the deployable conservative
%   lower-bound CHF engine consumed by the transient digital-twin
%   safety-margin monitor.
%
%   Inputs:
%       qhat - point CHF predictions [W/m^2], > 0 (scalar or array)
%       cal  - calibration struct from CALIBRATECONSERVATIVECHFBOUND
%
%   Output struct BOUND (fields the size of QHAT):
%       qLCB - conservative one-sided lower bound on CHF [W/m^2]
%       qL   - lower edge of the two-sided interval      [W/m^2]
%       qU   - upper edge of the two-sided interval      [W/m^2]
%
%   See also CALIBRATECONSERVATIVECHFBOUND, CHFTHERMALMARGIN, CHFSAFETYMETRICS.

arguments
    qhat double {mustBePositive}
    cal  (1,1) struct
end

requiredFields = ["logLowerOffset", "logAbsOffset"];
missingFields = requiredFields(~isfield(cal, requiredFields));
if ~isempty(missingFields)
    error("conservativeCHFBound:invalidCalibration", ...
        "cal is missing required field(s): %s", strjoin(missingFields, ", "));
end

bound.qLCB = qhat .* exp(cal.logLowerOffset);
bound.qL   = qhat .* exp(-cal.logAbsOffset);
bound.qU   = qhat .* exp( cal.logAbsOffset);
end
