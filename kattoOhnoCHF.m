function [q, regime] = kattoOhnoCHF(D, L, G, P, hIn)
%KATTOOHNOCHF  Katto and Ohno (1984) generalized CHF correlation, SI, inlet form.
%   [q, REGIME] = KATTOOHNOCHF(D, L, G, P, HIN) returns the critical heat flux
%   [W/m^2] of a uniformly heated tube from the dimensionless groups
%       Z = L/D,  R = rho_g/rho_f,  W = sigma rho_f / (G^2 L)
%   with five basic expressions q_co1..q_co5 selected by the density ratio and
%   their mutual ordering, and the inlet subcooling factor
%       q = q_co (1 + K dh_in / h_fg),  dh_in = h_f - h_in >= 0,
%   K chosen among K1..K3 by the same ordering rules. REGIME returns the index
%   of the selected q_co expression. Saturation properties from IAPWSSAT.
s = iapwsSat(P);
R = s.rho_g ./ s.rho_f;
W = s.sigma .* s.rho_f ./ (G.^2 .* L);
Z = L ./ D;
Ghfg = G .* s.h_fg;
C = 0.25 * ones(size(Z));
m = Z >= 50 & Z <= 150; C(m) = 0.25 + 0.0009 * (Z(m) - 50);
C(Z > 150) = 0.34;
q1 = C .* W.^0.043 .* Ghfg ./ Z;
q2 = 0.10 * R.^0.133 .* W.^(1/3) .* Ghfg ./ (1 + 0.0031 * Z);
q3 = 0.098 * R.^0.133 .* W.^0.433 .* Z.^0.27 .* Ghfg ./ (1 + 0.0031 * Z);
q4 = 0.0384 * R.^0.6 .* W.^0.173 .* Ghfg ./ (1 + 0.28 * W.^0.233 .* Z);
q5 = 0.234 * R.^0.513 .* W.^0.433 .* Z.^0.27 .* Ghfg ./ (1 + 0.0031 * Z);
K1 = 0.261 ./ (C .* W.^0.043);
K2 = 0.833 * (0.0124 + 1 ./ Z) ./ (R.^0.133 .* W.^(1/3));
K3 = 1.12 * (1.52 * W.^0.233 + 1 ./ Z) ./ (R.^0.6 .* W.^0.173);
qco = zeros(size(Z)); K = zeros(size(Z)); regime = zeros(size(Z));
lo = R < 0.15;
a = lo & (q1 < q2);           qco(a) = q1(a);            regime(a) = 1;
b = lo & ~(q1 < q2);          [qco(b), ib] = min([q2(b), q3(b)], [], 2); regime(b) = 1 + ib;
c = ~lo & (q1 < q5);          qco(c) = q1(c);            regime(c) = 1;
d = ~lo & ~(q1 < q5);         [qco(d), id] = min([q5(d), q4(d)], [], 2); regime(d) = 6 - id;   % 5 or 4
ka = K1 > K2;
K(ka) = K1(ka);
kb = lo & ~ka;                K(kb) = K2(kb);
kc = ~lo & ~ka;               K(kc) = min(K2(kc), K3(kc));
dh = max(s.h_f - hIn, 0);
q = qco .* (1 + K .* dh ./ s.h_fg);
end
