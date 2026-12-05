function out = tongFFactorCHF(caseS, qLocalFcn, opts)
%TONGFFACTORCHF  Non-uniform CHF by the classical local-conditions + Tong F-factor method.
%   OUT = TONGFFACTORCHF(CASES, QLOCALFCN) predicts the average critical heat
%   flux of a non-uniformly heated tube by marching along the channel: at each
%   node the local equilibrium quality follows from the heat balance
%   (HEATBALANCEQUALITY), the uniform-heating CHF at the local conditions is
%   QLOCALFCN(D, P, G, x) [W/m^2], and the Tong shape factor F (TONGFFACTOR)
%   turns it into the non-uniform local CHF q''_CHF,u / F. Boiling crisis is
%   predicted at the average flux q''_avg for which the local wall flux first
%   reaches the local CHF somewhere along the channel,
%       min_z  q''_CHF,u(x(z)) / (F(z) q''_avg f(z)) = 1,
%   found by bisection on ln q''_avg. With opts.UseF = false the classical
%   local-conditions hypothesis (F = 1) is evaluated instead.
%
%   CASES fields: Diameter, Length [m], Pressure [Pa], MassFlux [kg/m^2 s],
%   InletEnthalpy [J/kg], WallPower, WallMesh (as in LOADCHFDATASET); optionally
%   HeatFlux [W/m^2] as a starting point for the bracketing only (the root does
%   not depend on it; 1 MW/m^2 is used when the field is absent).
%   OUT: qCHF (predicted average critical flux [W/m^2]), crisisNode,
%   crisisFraction (z/L), xCrisis, Fcrisis, converged.
%
%   See also HEATBALANCEQUALITY, TONGFFACTOR, BIASICHF, FITLOCALCHF.
arguments
    caseS (1,1) struct
    qLocalFcn (1,1) function_handle
    opts.UseF (1,1) logical = true
    opts.Tol (1,1) double = 1e-4
end
D = caseS.Diameter; P = caseS.Pressure; G = caseS.MassFlux; hIn = caseS.InletEnthalpy;
wp = caseS.WallPower(:); dz = caseS.WallMesh(:); L = sum(dz);
zEnd = cumsum(dz);
useF = opts.UseF;

if isfield(caseS, "HeatFlux"), q0 = caseS.HeatFlux; else, q0 = 1e6; end
lo = q0; hi = q0;
for k = 1:40, if ratioAt(lo) > 1, break; end, lo = lo / 1.5; end   % bracket below
for k = 1:40, if ratioAt(hi) < 1, break; end, hi = hi * 1.5; end   % bracket above
converged = ratioAt(lo) > 1 && ratioAt(hi) < 1;
for k = 1:80
    mid = sqrt(lo * hi);
    if ratioAt(mid) > 1, lo = mid; else, hi = mid; end
    if log(hi / lo) < opts.Tol, break; end
end
q = sqrt(lo * hi);
[~, iMin, xe, Fe] = ratioAt(q);
out = struct("qCHF", q, "crisisNode", iMin, "crisisFraction", zEnd(iMin) / L, ...
    "xCrisis", xe(iMin), "Fcrisis", Fe(iMin), "converged", converged);

    function [r, iMin, xe, Fe] = ratioAt(qavg)
        xe = heatBalanceQuality(P, G, D, hIn, qavg, wp, dz);
        if useF, Fe = tongFFactor(wp, dz, xe, G); else, Fe = ones(size(wp)); end
        qU = qLocalFcn(D, P, G, min(xe, 0.95));
        [r, iMin] = min(qU(:) ./ (Fe .* wp * qavg));
    end
end
