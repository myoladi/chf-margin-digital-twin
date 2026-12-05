% run_r2_base_experiments.m
% R2 revision (Reviewer 1 comments 1 and 2).
% (A) Pressure basis: leakage-controlled 5-fold CV on the UNIFORM data (the
%     base is fitted on uniform data only) for four base feature maps, then the
%     downstream effect on the profile-aware engine: the headline test split
%     and the pressure-low-out / pressure-high-out extrapolation splits.
%     Pre-registered rule: a map replaces the current one only if it improves
%     the uniform CV floor by at least 0.5 points AND does not worsen the engine
%     on the test split or on either pressure extrapolation split.
% (B) Boiling regime: errors of the frozen engine on the held-out split broken
%     down by heat-balance exit quality at CHF (subcooled DNB, low-quality DNB,
%     high-quality dryout-like), plus the regime population of both data sets.
dataDir = fullfile(fileparts(mfilename("fullpath")), "..", "data", "raw");
Tu = loadCHFDataset(fullfile(dataDir, "uniform.xml"));
Tn = loadCHFDataset(fullfile(dataDir, "nonuniform.xml"));

maps = {"empirical (log P)^2 [current]", @chfFeatureMatrix; ...
        "Zuber replaces (log P)^2",       @(T) chfFeatureMatrixZuber(T); ...
        "Zuber + (log P)^2",              @(T) chfFeatureMatrixZuber(T, "KeepQuadratic", true); ...
        "x_in replaces h_in",             @featXin};

% (A1) uniform 5-fold CV
K = 5; rng(11, "twister"); fold = mod(randperm(height(Tu)), K) + 1;
fprintf("=== (A1) Uniform data: in-sample and 5-fold CV MARE of the base ===\n");
cvMARE = zeros(size(maps, 1), 1);
for j = 1:size(maps, 1)
    f = maps{j, 2};
    mIn = chfErrorMetrics(predictLogLinearCHF(fitLogLinearCHF(Tu, "FeatureFcn", f), Tu), Tu.HeatFlux);
    qcv = zeros(height(Tu), 1);
    for k = 1:K
        mdl = fitLogLinearCHF(Tu(fold ~= k, :), "FeatureFcn", f);
        qcv(fold == k) = predictLogLinearCHF(mdl, Tu(fold == k, :));
    end
    mCV = chfErrorMetrics(qcv, Tu.HeatFlux); cvMARE(j) = mCV.MARE;
    fprintf("%-32s in-sample %5.1f%%   5-fold CV %5.1f%%\n", maps{j, 1}, mIn.MARE, mCV.MARE);
end

% (A2) downstream: engine on the headline split and the pressure extrapolation splits
rng(0, "twister"); n = height(Tn); idx = randperm(n); ntr = round(0.6*n); nca = round(0.2*n);
Ttr = Tn(idx(1:ntr), :); Tca = Tn(idx(ntr+1:ntr+nca), :); Tte = Tn(idx(ntr+nca+1:end), :);
eP = quantile(Tn.Pressure, [1/3 2/3]);
gPn = discretize(Tn.Pressure, [-inf, eP(1), eP(2), inf]);
gPu = discretize(Tu.Pressure, [-inf, eP(1), eP(2), inf]);
fprintf("\n=== (A2) Engine MARE (base MARE in brackets): test split | P-low-out | P-high-out ===\n");
res = zeros(size(maps, 1), 3);
for j = 1:size(maps, 1)
    f = maps{j, 2};
    e = fitProfileAwareCHFEngine(Tu, Ttr, "FeatureFcn", f);
    mT = chfErrorMetrics(predictProfileAwareCHFEngine(e, Tte), Tte.HeatFlux);
    bT = chfErrorMetrics(predictLogLinearCHF(e.baseModel, Tte), Tte.HeatFlux);
    out = zeros(1, 2); outB = zeros(1, 2); gg = [1 3];
    for s = 1:2
        g = gg(s); te = gPn == g;
        e2 = fitProfileAwareCHFEngine(Tu(gPu ~= g, :), Tn(~te, :), "FeatureFcn", f);
        m2 = chfErrorMetrics(predictProfileAwareCHFEngine(e2, Tn(te, :)), Tn.HeatFlux(te));
        b2 = chfErrorMetrics(predictLogLinearCHF(e2.baseModel, Tn(te, :)), Tn.HeatFlux(te));
        out(s) = m2.MARE; outB(s) = b2.MARE;
    end
    res(j, :) = [mT.MARE, out];
    fprintf("%-32s %5.1f (%5.1f) | %5.1f (%5.1f) | %5.1f (%5.1f)\n", ...
        maps{j, 1}, mT.MARE, bT.MARE, out(1), outB(1), out(2), outB(2));
end
fprintf("\n=== Decision (rule: CV floor better by >= 0.5 pt AND no downstream worsening) ===\n");
for j = 2:size(maps, 1)
    ok = (cvMARE(1) - cvMARE(j) >= 0.5) && all(res(j, :) <= res(1, :) + 0.05);
    if ok, v = "ADOPT candidate"; else, v = "keep current"; end
    fprintf("%-32s -> %s\n", maps{j, 1}, v);
end

% (B) regime breakdown of the frozen engine on the headline held-out split
eng = fitProfileAwareCHFEngine(Tu, Ttr);
cal = calibrateConservativeCHFBound(predictProfileAwareCHFEngine(eng, Tca), Tca.HeatFlux, 0.05);
xExit = exitQuality(Tte); y = Tte.HeatFlux;
qB = predictLogLinearCHF(eng.baseModel, Tte);
qE = predictProfileAwareCHFEngine(eng, Tte);
qL = conservativeCHFBound(qE, cal); qL = qL.qLCB;
edges = [-inf, 0, 0.15, inf];
lab = ["subcooled DNB (x_e < 0)", "low-quality DNB (0 to 0.15)", "high-quality dryout (> 0.15)"];
r = discretize(xExit, edges);
fprintf("\n=== (B) Held-out errors by heat-balance exit-quality regime ===\n%-30s %4s %7s %8s %6s %7s\n", ...
    "regime", "n", "base", "engine", "bias", "LCBuns");
for k = 1:3
    m = r == k; if ~any(m), continue; end
    fprintf("%-30s %4d %6.1f%% %7.1f%% %6.2f %7.3f\n", lab(k), nnz(m), ...
        mean(abs(qB(m) - y(m)) ./ y(m)) * 100, mean(abs(qE(m) - y(m)) ./ y(m)) * 100, ...
        mean(qE(m) ./ y(m)), mean(qL(m) > y(m)));
end
xu = double(Tu.EquilibriumQuality); xn = exitQuality(Tn);
fprintf("\nRegime population (subcooled / low / high): uniform %d / %d / %d ; non-uniform %d / %d / %d\n", ...
    nnz(xu < 0), nnz(xu >= 0 & xu < 0.15), nnz(xu >= 0.15), nnz(xn < 0), nnz(xn >= 0 & xn < 0.15), nnz(xn >= 0.15));

function x = exitQuality(T)
x = zeros(height(T), 1);
for i = 1:height(T)
    xe = heatBalanceQuality(T.Pressure(i), T.MassFlux(i), T.Diameter(i), T.InletEnthalpy(i), ...
        T.HeatFlux(i), T.WallPower{i}, T.WallMesh{i});
    x(i) = xe(end);
end
end

function [X, names] = featXin(T)
[X, names] = chfFeatureMatrix(T);
s = iapwsSat(double(T.Pressure));
X(:, 6) = (double(T.InletEnthalpy) - s.h_f) ./ s.h_fg;
names(6) = "InletQuality";
end
