% run_r2_descriptor_test.m
% R2 revision (Reviewer 2 comment 1; Reviewer 1 comment 3): are the three
% geometric profile descriptors sufficient? A fourth, physics-informed
% descriptor is added, the Tong memory correction of the classical method,
%     d_F = ln( q''_CHF(local correlation + Tong F) / q''_CHF(local correlation, F = 1) ),
% computed from inputs only (uniform-fitted local correlation + heat balance +
% F-factor march; no measurement enters). The residual engine with 3 versus
% 3 + 1 descriptors is compared on the headline split and on the
% peaking-high-out extrapolation split, where upstream memory matters most.
dataDir = fullfile(fileparts(mfilename("fullpath")), "..", "data", "raw");
Tu = loadCHFDataset(fullfile(dataDir, "uniform.xml"));
Tn = loadCHFDataset(fullfile(dataDir, "nonuniform.xml"));
rng(0, "twister"); n = height(Tn); idx = randperm(n); ntr = round(0.6*n); nca = round(0.2*n);
Ttr = Tn(idx(1:ntr), :); Tca = Tn(idx(ntr+1:ntr+nca), :); Tte = Tn(idx(ntr+nca+1:end), :);
loc = fitLocalCHF(Tu);
pf4 = @(T) [profileFeatureMatrix(T), tongMemoryDescriptor(T, loc)];

d = tongMemoryDescriptor(Tte, loc);
fprintf("Tong memory descriptor on the test split: mean %.3f, sd %.3f, range [%.3f, %.3f]\n", ...
    mean(d), std(d), min(d), max(d));
pk = profileFeatureMatrix(Tte);
fprintf("correlation of d_F with peaking / skew / nonuniformity: %.2f / %.2f / %.2f\n", ...
    corr(d, pk(:,1)), corr(d, pk(:,2)), corr(d, pk(:,3)));

fprintf("\n=== Headline split (n test = %d) ===\n", height(Tte));
evalPair(Tu, Ttr, Tca, Tte, pf4);

pkAll = profileFeatureMatrix(Tn); pkAll = pkAll(:, 1);
eK = quantile(pkAll, [1/3 2/3]); te = pkAll > eK(2);
Tin = Tn(~te, :); m = height(Tin); rng(0, "twister"); j = randperm(m); k = round(0.8*m);
fprintf("\n=== Peaking-high-out (n test = %d) ===\n", nnz(te));
evalPair(Tu, Tin(j(1:k), :), Tin(j(k+1:end), :), Tn(te, :), pf4);

% Profile-type-out splits (the hardest grouped validation: an entire profile
% family absent from residual training), same grouping as runDomainOutAudit.
skew = profileFeatureMatrix(Tn); skew = skew(:, 2);
teSets = {skew < 0.45, skew >= 0.55}; namesP = ["inlet-peaked", "outlet-peaked"];
for g = 1:2
    te = teSets{g};
    Tin = Tn(~te, :); m = height(Tin); rng(0, "twister"); j = randperm(m); k = round(0.8*m);
    fprintf("\n=== Profile-%s-out (n test = %d) ===\n", namesP(g), nnz(te));
    evalPair(Tu, Tin(j(1:k), :), Tin(j(k+1:end), :), Tn(te, :), pf4);
end

function evalPair(Tu, Ttr, Tca, Tte, pf4)
y = Tte.HeatFlux;
engines = {fitProfileAwareCHFEngine(Tu, Ttr), "3 geometric descriptors"; ...
           fitProfileAwareCHFEngine(Tu, Ttr, "ProfileFeatureFcn", pf4), "3 + Tong memory descriptor"};
for i = 1:2
    en = engines{i, 1};
    q = predictProfileAwareCHFEngine(en, Tte);
    cal = calibrateConservativeCHFBound(predictProfileAwareCHFEngine(en, Tca), Tca.HeatFlux, 0.05);
    b = conservativeCHFBound(q, cal);
    mm = chfErrorMetrics(q, y);
    fprintf("%-28s MARE %5.1f%%  ratio %.2f  unsafe(point) %.3f  unsafe(LCB) %.3f\n", ...
        engines{i, 2}, mm.MARE, mm.ratioMean, mean(q > y), mean(b.qLCB > y));
end
end

function d = tongMemoryDescriptor(T, loc)
d = zeros(height(T), 1);
for i = 1:height(T)
    c = struct("Diameter", T.Diameter(i), "Length", T.Length(i), "Pressure", T.Pressure(i), ...
        "MassFlux", T.MassFlux(i), "InletEnthalpy", T.InletEnthalpy(i), ...
        "WallPower", T.WallPower{i}, "WallMesh", T.WallMesh{i});
    qF = tongFFactorCHF(c, loc.predict, "UseF", true);
    q1 = tongFFactorCHF(c, loc.predict, "UseF", false);
    d(i) = log(qF.qCHF / q1.qCHF);
end
end
