% Compare the Biasi (1967) correlation with the transparent log-linear base on the
% uniform subset (which carries exit quality), within Biasi's stated validity range.
dataDir = "C:\Users\Mehmet\Desktop\Nuclear3\data\raw";
Tu = loadCHFDataset(fullfile(dataDir, "uniform.xml"));

vn = Tu.Properties.VariableNames;
qcol = vn(contains(lower(vn), "quality") | contains(lower(vn), "equilibrium"));
assert(~isempty(qcol), "no exit-quality column found in uniform data");
xe = Tu.(qcol{1});

D = Tu.Diameter; G = Tu.MassFlux; P = Tu.Pressure; y = Tu.HeatFlux;

% Biasi validity window (standard): P 2.7-140 bar, G 100-6000 kg/m2 s,
% D 0.3-3.75 cm, quality below unity.
inRange = P >= 2.7e5 & P <= 1.4e7 & G >= 100 & G <= 6000 & ...
          D >= 0.003 & D <= 0.0375 & xe > -1 & xe < 1;

qB = biasiCHF(D, G, P, xe);
ok = inRange & isfinite(qB) & qB > 0;
model = fitLogLinearCHF(Tu);
qLL = predictLogLinearCHF(model, Tu);

fprintf("Uniform cases: %d; Biasi-applicable (in validity window): %d (%.0f%%)\n", numel(D), sum(ok), 100*mean(ok));
fprintf("On the applicable subset:\n");
fprintf("  Biasi correlation : MARE %.1f%%, mean pred/meas %.2f\n", ...
    mean(abs(qB(ok)-y(ok))./y(ok))*100, mean(qB(ok)./y(ok)));
fprintf("  log-linear base   : MARE %.1f%%, mean pred/meas %.2f\n", ...
    mean(abs(qLL(ok)-y(ok))./y(ok))*100, mean(qLL(ok)./y(ok)));
fprintf("Validation q_Biasi(D=0.01 m, G=2000, P=7 MPa, x=0) = %.2f MW/m^2 (expected ~3-5)\n", ...
    biasiCHF(0.01, 2000, 7e6, 0)/1e6);
