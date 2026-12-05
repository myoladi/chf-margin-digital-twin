function [X, names] = chfFeatureMatrixZuber(T, opts)
%CHFFEATUREMATRIXZUBER  Base-feature matrix with a property-based pressure term.
%   [X, NAMES] = CHFFEATUREMATRIXZUBER(T) returns the same features as
%   CHFFEATUREMATRIX except that the empirical (log10 P)^2 curvature term is
%   replaced by log10 of the Zuber-Kutateladze hydrodynamic CHF scale
%       q''_Z(P) = 0.131 h_fg rho_g^0.5 [sigma g (rho_f - rho_g)]^0.25
%   evaluated with the saturation properties of IAPWSSAT. q''_Z carries the
%   physical pressure dependence of CHF (rise from low pressure, maximum near
%   one third of the critical pressure, collapse to zero at the critical
%   point) that a quadratic in log P can only imitate. With
%   opts.KeepQuadratic = true both terms are kept.
%
%   See also CHFFEATUREMATRIX, IAPWSSAT, FITLOGLINEARCHF.
arguments
    T table
    opts.KeepQuadratic (1,1) logical = false
end
P = double(T.Pressure);
s = iapwsSat(P);
qZ = 0.131 * s.h_fg .* sqrt(s.rho_g) .* (s.sigma * 9.80665 .* (s.rho_f - s.rho_g)).^0.25;
logP = log10(P);
X = [log10(double(T.Diameter)), log10(double(T.Length)), logP, log10(qZ), ...
     log10(double(T.MassFlux)), double(T.InletEnthalpy)];
names = ["log10_Diameter", "log10_Length", "log10_Pressure", "log10_qZuber", ...
         "log10_MassFlux", "InletEnthalpy"];
if opts.KeepQuadratic
    X = [X(:, 1:3), logP.^2, X(:, 4:end)];
    names = [names(1:3), "log10_Pressure_sq", names(4:end)];
end
end
