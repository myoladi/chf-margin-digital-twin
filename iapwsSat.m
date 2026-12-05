function s = iapwsSat(P)
%IAPWSSAT  Saturation properties of water along the vapour-liquid line.
%   S = IAPWSSAT(P) returns saturated water and steam properties at the
%   absolute pressure(s) P [Pa]. Self-contained implementation of the IAPWS
%   Revised Supplementary Release on Saturation Properties of Ordinary Water
%   Substance (IAPWS SR1-86, 1992; Wagner and Pruss, J. Phys. Chem. Ref.
%   Data 22, 1993) for ps(T), rho_f(T), rho_g(T) and the auxiliary function
%   alpha(T) that yields h_f and h_g, plus the IAPWS (1994) surface tension
%   equation. Valid over the whole saturation line, 611.657 Pa to 22.064 MPa
%   (273.16 K to 647.096 K); deviations from IAPWS-95 are below about 0.1%
%   for density and enthalpy except within a few kelvin of the critical
%   point.
%
%   S fields (SI): Tsat [K], TsatC [degC], rho_f, rho_g [kg/m^3], h_f, h_g,
%   h_fg [J/kg], sigma [N/m], dpdT [Pa/K]. All fields have the shape of P.
%
%   Purpose: provides local heat-balance quality, the Tong F-factor and
%   property-based (Zuber) pressure scaling without any external steam
%   table toolbox, keeping the pipeline single-environment MATLAB.
%
%   See also TONGFFACTORCHF, CHFDIMENSIONLESSGROUPS.

arguments
    P (:,:) double {mustBePositive}
end
Tc = 647.096; pc = 22.064e6; rhoc = 322;
if any(P(:) < 611.657) || any(P(:) >= pc)
    error("iapwsSat:range", ...
        "P must lie on the saturation line: 611.657 Pa <= P < 22.064 MPa.");
end

% Saturation pressure:  ln(ps/pc) = (Tc/T) * S(tau),  tau = 1 - T/Tc.
a   = [-7.85951783, 1.84408259, -11.7866497, 22.6807411, -15.9618719, 1.80122502];
Sf  = @(tau) a(1)*tau + a(2)*tau.^1.5 + a(3)*tau.^3 + a(4)*tau.^3.5 ...
           + a(5)*tau.^4 + a(6)*tau.^7.5;
dSf = @(tau) a(1) + 1.5*a(2)*tau.^0.5 + 3*a(3)*tau.^2 + 3.5*a(4)*tau.^2.5 ...
           + 4*a(5)*tau.^3 + 7.5*a(6)*tau.^6.5;
lnps = @(T) (Tc./T) .* Sf(1 - T/Tc);

% Invert ps(T) for Tsat(P): safeguarded Newton iteration on ln p (monotone).
Tsat = zeros(size(P));
for k = 1:numel(P)
    target = log(P(k)/pc);
    T = 273.16 + (Tc - 273.16) * log(P(k)/611.657) / log(pc/611.657);
    T = min(max(T, 274), Tc - 0.5);
    for it = 1:100
        f  = lnps(T) - target;
        df = -(lnps(T) + dSf(1 - T/Tc)) / T;      % d(ln ps)/dT  (> 0)
        dT = f / df;
        T  = min(max(T - dT, 273.16), Tc - 1e-6);
        if abs(dT) < 1e-10, break; end
    end
    Tsat(k) = T;
end
tau   = 1 - Tsat/Tc;
theta = Tsat/Tc;
dpdT  = -(P ./ Tsat) .* (lnps(Tsat) + dSf(tau));   % Pa/K

% Saturated liquid and vapour densities.
b = [1.99274064, 1.09965342, -0.510839303, -1.75493479, -45.5170352, -6.74694450e5];
rho_f = rhoc * (1 + b(1)*tau.^(1/3) + b(2)*tau.^(2/3) + b(3)*tau.^(5/3) ...
              + b(4)*tau.^(16/3) + b(5)*tau.^(43/3) + b(6)*tau.^(110/3));
c = [-2.03150240, -2.68302940, -5.38626492, -17.2991605, -44.7586581, -63.9201063];
rho_g = rhoc * exp(c(1)*tau.^(1/3) + c(2)*tau.^(2/3) + c(3)*tau.^(4/3) ...
              + c(4)*tau.^3 + c(5)*tau.^(37/6) + c(6)*tau.^(71/6));

% Auxiliary alpha(T) [J/kg]; enthalpies follow from h = alpha + (T/rho) dp/dT.
d0 = -1135.905627715;
d  = [-5.65134998e-8, 2690.66631, 127.287297, -135.003439, 0.981825814];
alpha = 1000 * (d0 + d(1)*theta.^(-19) + d(2)*theta + d(3)*theta.^4.5 ...
              + d(4)*theta.^5 + d(5)*theta.^54.5);
h_f = alpha + (Tsat ./ rho_f) .* dpdT;
h_g = alpha + (Tsat ./ rho_g) .* dpdT;

% Surface tension, IAPWS 1994.
sigma = 235.8e-3 * tau.^1.256 .* (1 - 0.625*tau);

s = struct("Tsat", Tsat, "TsatC", Tsat - 273.15, "rho_f", rho_f, "rho_g", rho_g, ...
           "h_f", h_f, "h_g", h_g, "h_fg", h_g - h_f, "sigma", sigma, "dpdT", dpdT);
end
