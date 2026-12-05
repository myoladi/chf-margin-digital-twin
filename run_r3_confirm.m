% run_r3_confirm.m  Leakage free confirmation of the adopted R3 configuration and
% regeneration of every number the manuscript tables need. The physics priors
% (dF, dS, dM) are recomputed inside every grouped split from that split's own
% uniform training data (RecomputePriors = true). Set R3_OPTS in the workspace
% to confirm a different configuration.
if ~exist("R3_OPTS", "var")
    R3_OPTS = {};                                            % engine defaults = adopted R3 backbone (E15)
end
root = fullfile(fileparts(mfilename("fullpath")), ".."); dataDir = fullfile(root, "data", "raw");
Tu = loadCHFDataset(fullfile(dataDir, "uniform.xml")); Tn = loadCHFDataset(fullfile(dataDir, "nonuniform.xml"));
loc = fitLocalCHF(Tu);                                    % the random split does not split the uniform data
Tu = addTongMemoryColumn(Tu, loc, true); Tn = addTongMemoryColumn(Tn, loc, false);
out = fopen(fullfile(root, "results", "r3_confirm.md"), "w");
say = @(varargin) sayBoth(out, varargin{:});
say("# R3 confirmation (%s)\nEngineOpts: %s\n\n", string(datetime("now")), strjoin(string(R3_OPTS), " "));

% ---- headline random split (Table 3a)
rng(0, "twister"); n = height(Tn); idx = randperm(n); ntr = round(0.6*n); nca = round(0.2*n);
Ttr = Tn(idx(1:ntr), :); Tca = Tn(idx(ntr+1:ntr+nca), :); Tte = Tn(idx(ntr+nca+1:end), :); y = Tte.HeatFlux;
eng = fitProfileAwareCHFEngine(Tu, Ttr, R3_OPTS{:});
qB = predictLogLinearCHF(eng.baseModel, Tte); qE = predictProfileAwareCHFEngine(eng, Tte);
cal = calibrateConservativeCHFBound(predictProfileAwareCHFEngine(eng, Tca), Tca.HeatFlux, 0.05);
b = conservativeCHFBound(qE, cal); sm = chfSafetyMetrics(y, b.qLCB, b.qL, b.qU);
mB = chfErrorMetrics(qB, y); mE = chfErrorMetrics(qE, y);
say("## Table 3a (random 60/20/20, cal n = %d, test n = %d)\n", height(Tca), height(Tte));
say("| model | MARE | RMSE | ratio mean | ratio std | unsafe | PICP |\n|---|---|---|---|---|---|---|\n");
say("| base (blended, uniform equivalent) | %.1f%% | %.3g | %.2f | %.2f | %.3f | - |\n", mB.MARE, mB.RMSE, mB.ratioMean, mB.ratioStd, mean(qB > y));
say("| profile aware engine | %.1f%% | %.3g | %.2f | %.2f | %.3f | - |\n", mE.MARE, mE.RMSE, mE.ratioMean, mE.ratioStd, mean(qE > y));
say("| engine + conformal LCB | - | - | - | - | %.3f | %.3f |\n", sm.unsafeOverpredictionRate, sm.picp);
lowP = Tte.Pressure < 6.91e6; mlp = chfErrorMetrics(qE(lowP), y(lowP)); mlpB = chfErrorMetrics(qB(lowP), y(lowP));
say("\nIn-domain low pressure (P < 6.91 MPa, n = %d): base %.1f%% (%.2f), engine %.1f%% (%.2f), LCB unsafe %.3f\n", nnz(lowP), mlpB.MARE, mlpB.ratioMean, mlp.MARE, mlp.ratioMean, mean(b.qLCB(lowP) > y(lowP)));

% ---- Table 5 engine rows (peaking tertiles)
pk = profileFeatureMatrix(Tte); pk = pk(:, 1); eK = quantile(pk, [1/3 2/3]); g = discretize(pk, [-inf, eK(1), eK(2), inf]);
say("\n## Table 5 engine rows (mean ratio / MARE by peaking tertile; n = %d, %d, %d)\n", nnz(g==1), nnz(g==2), nnz(g==3));
for nm = ["base", "engine", "engine+LCB"]
    switch nm, case "base", q = qB; case "engine", q = qE; otherwise, q = b.qLCB; end
    m = chfErrorMetrics(q, y);
    say("| %s | %.1f%% | %.2f | %.3f |", nm, m.MARE, m.ratioMean, mean(q > y));
    for t = 1:3, mm = g == t; say(" %.2f / %.1f%% |", mean(q(mm) ./ y(mm)), mean(abs(q(mm) - y(mm)) ./ y(mm)) * 100); end
    say("\n");
end

% ---- Table 6 regime rows
xe = zeros(height(Tte), 1);
for i = 1:height(Tte)
    x = heatBalanceQuality(Tte.Pressure(i), Tte.MassFlux(i), Tte.Diameter(i), Tte.InletEnthalpy(i), Tte.HeatFlux(i), Tte.WallPower{i}, Tte.WallMesh{i}); xe(i) = x(end);
end
r = discretize(xe, [-inf, 0, 0.15, inf]); lab = ["subcooled DNB", "low quality DNB", "high quality dryout"];
say("\n## Table 6 (regime: n, base MARE, engine MARE, engine bias, LCB unsafe)\n");
for k = 1:3, mm = r == k; say("| %s | %d | %.1f%% | %.1f%% | %.2f | %.3f |\n", lab(k), nnz(mm), mean(abs(qB(mm)-y(mm))./y(mm))*100, mean(abs(qE(mm)-y(mm))./y(mm))*100, mean(qE(mm)./y(mm)), mean(b.qLCB(mm) > y(mm))); end

% ---- Table 3b: leakage free grouped audit
R3 = runDomainOutAudit(Tu, Tn, "EngineOpts", R3_OPTS, "RecomputePriors", true);
say("\n## Table 3b (priors recomputed per split)\n| split | n | base MARE | engine MARE | dMARE | engine bias | engine unsafe |\n|---|---|---|---|---|---|---|\n");
for i = 1:height(R3), say("| %s | %d | %.1f%% | %.1f%% | %+.1f | %.2f | %.2f |\n", R3.Split(i), R3.nTest(i), R3.BaseMARE(i), R3.EngineMARE(i), R3.dMARE(i), R3.BiasRatio(i), R3.UnsafeRate(i)); end
gg = ~contains(R3.Split, "random");
say("grouped mean: base %.1f%%, engine %.1f%%, engine better on %d/12\n", mean(R3.BaseMARE(gg)), mean(R3.EngineMARE(gg)), nnz(R3.dMARE(gg) > 0));

% ---- Table 4: conformal shift audit with weighted recalibration
R4 = runConformalShiftAudit(Tu, Tn, 0.05, "EngineOpts", R3_OPTS, "RecomputePriors", true);
say("\n## Table 4\n| split | point unsafe | LCB unsafe | verdict | weighted LCB unsafe | no support | nEff | weighted verdict |\n|---|---|---|---|---|---|---|---|\n");
for i = 1:height(R4), say("| %s | %.2f | %.3f | %s | %.3f | %.2f | %.0f | %s |\n", R4.Split(i), R4.PointUnsafe(i), R4.LCBUnsafe(i), R4.Verdict(i), R4.LCBUnsafeWeighted(i), R4.FracUninformative(i), R4.nEffWeighted(i), R4.VerdictWeighted(i)); end
fclose(out);
save(fullfile(root, "results", "r3_confirm.mat"), "R3", "R4", "mB", "mE", "sm", "R3_OPTS");
fprintf("\nwritten results/r3_confirm.md\n");

function sayBoth(out, varargin)
fprintf(1, varargin{:}); fprintf(out, varargin{:});
end
