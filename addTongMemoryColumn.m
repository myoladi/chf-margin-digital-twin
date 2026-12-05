function T = addTongMemoryColumn(T, loc, isUniform)
%ADDTONGMEMORYCOLUMN  Append the Tong memory descriptor d_F as table column dF.
%   T = ADDTONGMEMORYCOLUMN(T, LOC, ISUNIFORM) computes, for every case,
%       d_F = ln( q''_CHF(local correlation + Tong F) / q''_CHF(local correlation, F = 1) )
%   from the classical march TONGFFACTORCHF with the local conditions
%   correlation LOC (FITLOCALCHF). It depends on the inputs only. For a
%   uniformly heated table pass ISUNIFORM = true: F is identically one and dF
%   is set to zero without marching. A second column dS = ln(q''(Tong, actual
%   shape) / q''(F = 1, uniform shape at the same conditions)) is the full
%   classical shape correction, the physics prior of the residual model.
%
%   See also TONGFFACTORCHF, FITLOCALCHF, FITPROFILEAWARECHFENGINE.
if nargin < 3, isUniform = false; end
n = height(T); d = zeros(n, 1); ds = zeros(n, 1);
if ~isUniform
    for i = 1:n
        c = struct("Diameter", T.Diameter(i), "Length", T.Length(i), "Pressure", T.Pressure(i), ...
            "MassFlux", T.MassFlux(i), "InletEnthalpy", T.InletEnthalpy(i), ...
            "WallPower", T.WallPower{i}, "WallMesh", T.WallMesh{i});
        qF = tongFFactorCHF(c, loc.predict, "UseF", true);
        q1 = tongFFactorCHF(c, loc.predict, "UseF", false);
        d(i) = log(qF.qCHF / q1.qCHF);
        cu = c; cu.WallPower = ones(size(c.WallPower));            % same conditions, uniform shape
        qU = tongFFactorCHF(cu, loc.predict, "UseF", false);
        ds(i) = log(qF.qCHF / qU.qCHF);                             % full classical shape correction
    end
end
T.dF = d;
T.dS = ds;
T.dM = 0.5 * (d + ds);
end
