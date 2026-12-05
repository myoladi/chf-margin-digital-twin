function q = biasiCHF(D, G, P, x)
%BIASICHF  Biasi (1967) critical heat flux correlation, SI units.
%   q = biasiCHF(D,G,P,x) returns CHF (W/m^2) for tube inner diameter D (m),
%   mass flux G (kg/m^2 s), pressure P (Pa), and local equilibrium quality x (-).
%   Standard two-branch form; the governing CHF is the larger of the two branches.
%   Coefficients are the widely used SI form (D in cm, G in kg/m^2 s, P in bar).

Pb  = P ./ 1e5;          % Pa -> bar
dcm = D .* 100;          % m  -> cm
Gc  = G .* 0.1;          % kg/m^2 s -> g/cm^2 s (Biasi coefficient unit convention)
n   = 0.4 * ones(size(D));
n(D < 0.01) = 0.6;

Fp = 0.7249 + 0.099 .* Pb .* exp(-0.032 .* Pb);
Hp = -1.159 + 0.149 .* Pb .* exp(-0.019 .* Pb) + 9 .* Pb ./ (10 + Pb.^2);

qlow  = (1.883e7 ./ (dcm.^n .* Gc.^(1/6))) .* (Fp ./ Gc.^(1/6) - x);
qhigh = (3.78e7  .* Hp ./ (dcm.^n .* Gc.^0.6)) .* (1 - x);

q = max(qlow, qhigh);
end
