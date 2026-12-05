function H = operationalHeadroom(minMargin, Mlimit)
%OPERATIONALHEADROOM  Operational headroom proxy from the conservative margin.
%   H = OPERATIONALHEADROOM(MINMARGIN, MLIMIT) = (MINMARGIN - MLIMIT) / MLIMIT,
%   where MINMARGIN is the time-resolved minimum conservative margin
%   min_z M_LCB(z,t). This is an operational / economic PROXY only -- it is NOT
%   a cost-reduction figure or a licensing metric.
%       H > 0 : headroom above the chosen operating limit
%       H = 0 : at the limit
%       H < 0 : below the limit
%
%   See also TRANSIENTCHFMARGIN, CHFTHERMALMARGIN.

arguments
    minMargin double
    Mlimit (1,1) double {mustBePositive}
end

H = (minMargin - Mlimit) ./ Mlimit;
end
