function [F, C] = tongFFactor(wallPower, wallMesh, xLocal, G)
%TONGFFACTOR  Tong (1967) non-uniform axial heat-flux shape factor F(z).
%   [F, C] = TONGFFACTOR(WALLPOWER, WALLMESH, XLOCAL, G) returns the Tong
%   memory-effect factor at the downstream end of every axial node,
%       F(z) = C / (q''(z) (1 - exp(-C z))) * int_0^z q''(z') exp(-C (z - z')) dz'
%   with the decay constant C = 0.44 (1 - x)^7.9 / (G_Br / 1e6)^1.72 [1/in] in
%   Tong's original British units, converted to SI here:
%       C [1/m] = 4.236e6 (1 - x)^7.9 / G^1.72,   G in kg/(m^2 s).
%   (Check: G = 1356 kg/(m^2 s) = 1e6 lb/(h ft^2) and x = 0 give 0.44 1/in.)
%   The uniform-heating CHF at the local conditions divided by F is the
%   non-uniform local CHF: F > 1 where a higher upstream flux penalizes the
%   local margin (inlet-peaked shapes), F < 1 for outlet-peaked shapes. The
%   integral is evaluated exactly for the piecewise-constant node fluxes, so a
%   uniform shape gives F = 1 identically. WALLPOWER is the normalized shape
%   (q''/q''_avg), WALLMESH the node lengths [m], XLOCAL the local equilibrium
%   quality at each node end (clamped to at most 0.95 so that (1 - x) > 0).
%
%   See also HEATBALANCEQUALITY, TONGFFACTORCHF.
wp = wallPower(:); dz = wallMesh(:); x = min(xLocal(:), 0.95);
n = numel(wp);
zEnd = cumsum(dz);
C = 4.236e6 * (1 - x).^7.9 ./ G.^1.72;
F = ones(n, 1);
for i = 1:n
    Ci = C(i);
    kernEnd = exp(-Ci * (zEnd(i) - zEnd(1:i)));          % exp(-C (z_i - z_j))
    nodeInt = kernEnd .* (-expm1(-Ci * dz(1:i)));         % exact per-node integral times C
    F(i) = sum(wp(1:i) .* nodeInt) / (wp(i) * (-expm1(-Ci * zEnd(i))));
end
end
