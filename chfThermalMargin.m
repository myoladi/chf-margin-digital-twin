function margin = chfThermalMargin(qLCB, qwall)
%CHFTHERMALMARGIN  Conservative CHF thermal safety margin.
%   MARGIN = CHFTHERMALMARGIN(QLCB, QWALL) returns the conservative thermal
%   margin M = q''_CHF,LCB ./ q''_wall, the safety signal monitored by the
%   transient digital twin. M > 1 means the conservative CHF bound still
%   exceeds the local wall heat flux (margin remains); M -> 1 signals
%   approach to the boiling crisis.
%
%   This is a research-level margin indicator, not a licensing DNBR
%   acceptance criterion.
%
%   Inputs (scalar or broadcast-compatible arrays):
%       qLCB  - conservative CHF lower bound [W/m^2], > 0
%       qwall - local wall heat flux         [W/m^2], > 0
%
%   See also CONSERVATIVECHFBOUND, CHFSAFETYMETRICS.

arguments
    qLCB  double {mustBePositive}
    qwall double {mustBePositive}
end

margin = qLCB ./ qwall;
end
