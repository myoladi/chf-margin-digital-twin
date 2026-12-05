% run_r2_ffactor_comparison.m
% R2 revision (Reviewer 1 comment 3; Reviewer 2 comments 1 and 5): compare the
% profile-aware engine with the classical non-uniform CHF methods on the
% non-uniform Phase II data.
%   inletBase  : uniform log-linear base driven by inlet conditions (existing)
%   localF1    : local-conditions log-linear correlation, F = 1
%   localTong  : local-conditions correlation + Tong F-factor (classical method)
%   biasiF1    : Biasi correlation at local conditions, F = 1
%   biasiTong  : Biasi + Tong F-factor
%   engine     : profile-aware engine point prediction (this work)
%   engineLCB  : engine + split conformal lower bound (alpha = 0.05)
% Headline 60/20/20 split (rng 0) as in the manuscript; the training-free
% classical methods are also scored on all 888 cases.
dataDir = fullfile(fileparts(mfilename("fullpath")), "..", "data", "raw");
Tu = loadCHFDataset(fullfile(dataDir, "uniform.xml"));
Tn = loadCHFDataset(fullfile(dataDir, "nonuniform.xml"));
rng(0, "twister"); n = height(Tn); idx = randperm(n); ntr = round(0.6*n); nca = round(0.2*n);
Ttr = Tn(idx(1:ntr), :); Tca = Tn(idx(ntr+1:ntr+nca), :); Tte = Tn(idx(ntr+nca+1:end), :);

eng = fitProfileAwareCHFEngine(Tu, Ttr);
cal = calibrateConservativeCHFBound(predictProfileAwareCHFEngine(eng, Tca), Tca.HeatFlux, 0.05);
loc = fitLocalCHF(Tu);
qBiasi = @(D, P, G, x) biasiCHF(D, G, P, x);

mBaseU = chfErrorMetrics(predictLogLinearCHF(eng.baseModel, Tu), Tu.HeatFlux);
mLocU  = chfErrorMetrics(loc.predict(Tu.Diameter, Tu.Pressure, Tu.MassFlux, Tu.EquilibriumQuality), Tu.HeatFlux);
fprintf("Uniform data fit: inlet-conditions base MARE %.1f%% | local-conditions correlation MARE %.1f%%\n", ...
    mBaseU.MARE, mLocU.MARE);

y = Tte.HeatFlux;
P = struct();
P.inletBase = predictLogLinearCHF(eng.baseModel, Tte);
[P.localF1, nc1]   = marchAll(Tte, loc.predict, false);
[P.localTong, nc2] = marchAll(Tte, loc.predict, true);
[P.biasiF1, nc3]   = marchAll(Tte, qBiasi, false);
[P.biasiTong, nc4] = marchAll(Tte, qBiasi, true);
P.engine = predictProfileAwareCHFEngine(eng, Tte);
bnd = conservativeCHFBound(P.engine, cal);
P.engineLCB = bnd.qLCB;
fprintf("non-converged marches on the test split: %d %d %d %d\n", nc1, nc2, nc3, nc4);

names = fieldnames(P);
fprintf("\n=== Held-out test split, n = %d ===\n%-12s %7s %7s %7s\n", height(Tte), "method", "MARE", "ratio", "unsafe");
for k = 1:numel(names), report(names{k}, P.(names{k}), y); end

pk = profileFeatureMatrix(Tte); pk = pk(:, 1);
eK = quantile(pk, [1/3 2/3]); g = discretize(pk, [-inf, eK(1), eK(2), inf]);
lab = ["low", "mid", "high"];
fprintf("\n=== Peaking tertiles: mean ratio / MARE ===\n%-10s", "tertile");
for k = 1:numel(names), fprintf(" %13s", names{k}); end
fprintf("\n");
for t = 1:3
    m = g == t; fprintf("%-10s", lab(t) + " (" + nnz(m) + ")");
    for k = 1:numel(names)
        q = P.(names{k});
        fprintf("   %4.2f/%5.1f%%", mean(q(m) ./ y(m)), mean(abs(q(m) - y(m)) ./ y(m)) * 100);
    end
    fprintf("\n");
end

yAll = Tn.HeatFlux;
fprintf("\n=== All %d non-uniform cases (training-free methods) ===\n", height(Tn));
report("inletBase", predictLogLinearCHF(eng.baseModel, Tn), yAll);
report("localF1",   marchAll(Tn, loc.predict, false), yAll);
report("localTong", marchAll(Tn, loc.predict, true), yAll);
report("biasiF1",   marchAll(Tn, qBiasi, false), yAll);
report("biasiTong", marchAll(Tn, qBiasi, true), yAll);

function [q, nonconv] = marchAll(T, fcn, useF)
q = zeros(height(T), 1); nonconv = 0;
for i = 1:height(T)
    c = struct("Diameter", T.Diameter(i), "Length", T.Length(i), "Pressure", T.Pressure(i), ...
        "MassFlux", T.MassFlux(i), "InletEnthalpy", T.InletEnthalpy(i), ...
        "WallPower", T.WallPower{i}, "WallMesh", T.WallMesh{i});
    o = tongFFactorCHF(c, fcn, "UseF", useF);
    q(i) = o.qCHF; nonconv = nonconv + ~o.converged;
end
end

function report(name, q, y)
m = chfErrorMetrics(q, y);
fprintf("%-12s %6.1f%% %7.2f %7.3f\n", name, m.MARE, m.ratioMean, mean(q > y));
end
