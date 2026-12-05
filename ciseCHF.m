function q = ciseCHF(D, L, G, P, hIn)
%CISECHF  CISE-4 critical quality versus boiling length correlation, round tube, SI.
%   q = CISECHF(D, L, G, P, HIN) returns the average CHF [W/m^2] of a uniformly
%   heated tube by solving the boiling length form
%       x_cr = a L_B / (L_B + b),   L_B = L - L_sub(q),
%   with a = 1/(1 + 1.481e-4 (1 - P/Pc)^(-3) G) for G <= G*, a = (1 - P/Pc) /
%   (G/1000)^(1/3) for G > G*, G* = 3375 (1 - P/Pc)^3 [kg/m^2 s], and
%   b = 0.199 (Pc/P - 1)^0.4 G D^1.4 [m], for the heat flux at which the heat
%   balance exit quality equals x_cr (bisection on ln q). L_sub is the length
%   needed to bring a subcooled inlet to saturation. Units: D, L [m], G
%   [kg/m^2 s], P [Pa], HIN [J/kg]. Saturation properties from IAPWSSAT.
Pc = 22.064e6;
D = D(:); L = L(:); G = G(:); P = P(:); hIn = hIn(:);
s = iapwsSat(P);
n = numel(D); q = zeros(n, 1);
for i = 1:n
    pr = P(i) / Pc;
    Gs = 3375 * (1 - pr)^3;
    if G(i) <= Gs, a = 1 / (1 + 1.481e-4 * (1 - pr)^(-3) * G(i)); else, a = (1 - pr) / (G(i) / 1000)^(1/3); end
    b = 0.199 * (1/pr - 1)^0.4 * G(i) * D(i)^1.4;
    dhsub = max(s.h_f(i) - hIn(i), 0);
    LB = @(qq) max(L(i) - dhsub * G(i) * D(i) / (4 * qq), 1e-6);
    xe = @(qq) (hIn(i) - s.h_f(i) + 4 * qq * L(i) / (G(i) * D(i))) / s.h_fg(i);
    f = @(qq) xe(qq) - a * LB(qq) / (LB(qq) + b);
    lo = log(1e4); hi = log(1e8);
    if f(exp(lo)) > 0, q(i) = exp(lo); continue; end
    for k = 1:60
        mid = 0.5 * (lo + hi);
        if f(exp(mid)) < 0, lo = mid; else, hi = mid; end
    end
    q(i) = exp(0.5 * (lo + hi));
end
end
