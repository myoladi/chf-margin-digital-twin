function [xEnd, xCenter, hEnd] = heatBalanceQuality(P, G, D, hIn, qavg, wallPower, wallMesh)
%HEATBALANCEQUALITY  Thermodynamic (heat-balance) equilibrium quality along a tube.
%   [XEND, XCENTER, HEND] = HEATBALANCEQUALITY(P, G, D, HIN, QAVG, WALLPOWER, WALLMESH)
%   integrates the energy balance along a constant-diameter tube with the
%   normalized axial heat-flux shape WALLPOWER (q''/q''_avg, mesh-weighted mean
%   of one) over the node lengths WALLMESH [m]:
%       h(z) = h_in + (4 / (G D)) * int_0^z q''(z') dz',   q'' = QAVG * WALLPOWER
%       x(z) = (h(z) - h_f(P)) / h_fg(P)
%   XEND(i) is the quality at the downstream end of node i, XCENTER(i) at the
%   node centre, HEND(i) the enthalpy at the node end [J/kg]. Saturation
%   properties come from IAPWSSAT. For a uniformly heated tube XEND(end) is the
%   exit equilibrium quality. Units: P [Pa], G [kg/m^2 s], D [m], HIN [J/kg],
%   QAVG [W/m^2].
%
%   See also IAPWSSAT, TONGFFACTOR, TONGFFACTORCHF.
wp = wallPower(:); dz = wallMesh(:);
s = iapwsSat(P);
dh = (4 / (G * D)) * qavg * wp .* dz;      % enthalpy rise per node [J/kg]
hEnd = hIn + cumsum(dh);
hCenter = hEnd - dh / 2;
xEnd = (hEnd - s.h_f) / s.h_fg;
xCenter = (hCenter - s.h_f) / s.h_fg;
end
