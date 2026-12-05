function q = bowringCHF(D, L, G, P, hIn)
%BOWRINGCHF  Bowring (1972) CHF correlation for uniformly heated round tubes, SI.
%   q = BOWRINGCHF(D, L, G, P, HIN) returns the critical heat flux [W/m^2] for
%   tube inner diameter D [m], heated length L [m], mass flux G [kg/m^2 s],
%   pressure P [Pa] and inlet enthalpy HIN [J/kg] (inlet conditions form):
%       q = (A + 0.25 D G dh_sub) / (C + L)
%       A = 2.317 (h_fg D G / 4) F1 / (1 + 0.0143 F2 D^0.5 G)
%       C = 0.077 F3 D G / (1 + 0.347 F4 (G / 1356)^n),   n = 2.0 - 0.5 pR
%   with pR = 0.145 P[MPa] and the pressure functions F1..F4 given piecewise
%   for pR < 1 and pR > 1. Stated range 0.2 to 19 MPa, D 2 to 45 mm, L 0.15
%   to 3.7 m, G 136 to 18600 kg/m^2 s. Saturation properties from IAPWSSAT.
%   Inputs may be scalars or equally sized arrays.
s = iapwsSat(P);
dhsub = max(s.h_f - hIn, 0);
pR = 0.145 * (P / 1e6);
n = 2.0 - 0.5 * pR;
lo = pR < 1;
F1 = zeros(size(pR)); F2 = F1; F3 = F1; F4 = F1;
p = pR(lo);
F1(lo) = (p.^18.942 .* exp(20.89 * (1 - p)) + 0.917) / 1.917;
F2(lo) = F1(lo) ./ ((p.^1.316 .* exp(2.444 * (1 - p)) + 0.309) / 1.309);
F3(lo) = (p.^17.023 .* exp(16.658 * (1 - p)) + 0.667) / 1.667;
F4(lo) = F3(lo) .* p.^1.649;
p = pR(~lo);
F1(~lo) = p.^(-0.368) .* exp(0.648 * (1 - p));
F2(~lo) = F1(~lo) ./ (p.^(-0.448) .* exp(0.245 * (1 - p)));
F3(~lo) = p.^0.219;
F4(~lo) = F3(~lo) .* p.^1.649;
A = 2.317 * (s.h_fg .* D .* G / 4) .* F1 ./ (1 + 0.0143 * F2 .* sqrt(D) .* G);
C = 0.077 * F3 .* D .* G ./ (1 + 0.347 * F4 .* (G / 1356).^n);
q = (A + 0.25 * D .* G .* dhsub) ./ (C + L);
end
