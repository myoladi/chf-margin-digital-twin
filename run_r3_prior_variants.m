% run_r3_prior_variants.m  (Karpathy loop E11-E13): with the blended Katto base
% kept, compare three ways of combining the two physics priors of the residual
% model, the Tong memory correction dF (fixes the inlet peaked family) and the
% full classical shape correction dS (fixes the outlet peaked family):
%   E11 prior = (dF + dS)/2;  E12 prior dS with dF as a 4th GP input;
%   E13 prior dF with dS as a 4th GP input. Profile space gating on in all.
root = fullfile(fileparts(mfilename("fullpath")), ".."); dataDir = fullfile(root, "data", "raw");
Tu = loadCHFDataset(fullfile(dataDir, "uniform.xml")); Tn = loadCHFDataset(fullfile(dataDir, "nonuniform.xml"));
loc = fitLocalCHF(Tu); Tu = addTongMemoryColumn(Tu, loc, true); Tn = addTongMemoryColumn(Tn, loc, false);
Tu.dM = zeros(height(Tu), 1); Tn.dM = 0.5 * (Tn.dF + Tn.dS);
pfF = @(T) [profileFeatureMatrix(T), double(T.dF)]; pfS = @(T) [profileFeatureMatrix(T), double(T.dS)];
cands = {
 "E11 blend Katto + dM prior (mean dF,dS) + gate", {"Anchor","katto","AnchorMode","blend","PhysicsPrior","dM","GateSpace","both"};
 "E12 blend Katto + dS prior + dF input + gate",   {"Anchor","katto","AnchorMode","blend","PhysicsPrior","dS","GateSpace","both","ProfileFeatureFcn",pfF};
 "E13 blend Katto + dF prior + dS input + gate",   {"Anchor","katto","AnchorMode","blend","PhysicsPrior","dF","GateSpace","both","ProfileFeatureFcn",pfS};
};
rng(0, "twister"); n = height(Tn); idx = randperm(n); ntr = round(0.6*n); nca = round(0.2*n);
Ttr = Tn(idx(1:ntr), :); Tca = Tn(idx(ntr+1:ntr+nca), :); Tte = Tn(idx(ntr+nca+1:end), :); y = Tte.HeatFlux; lowP = Tte.Pressure < 6.91e6;
logf = fopen(fullfile(root, "results", "r3_karpathy_log.md"), "a"); fprintf(logf, "\n### Prior variants E11-E13, run %s\n", string(datetime("now")));
for c = 1:size(cands, 1)
  name = cands{c,1}; eo = cands{c,2};
  eng = fitProfileAwareCHFEngine(Tu, Ttr, eo{:}); q = predictProfileAwareCHFEngine(eng, Tte);
  cal = calibrateConservativeCHFBound(predictProfileAwareCHFEngine(eng, Tca), Tca.HeatFlux, 0.05);
  b = conservativeCHFBound(q, cal); m = chfErrorMetrics(q, y); mlp = chfErrorMetrics(q(lowP), y(lowP));
  R = runDomainOutAudit(Tu, Tn, "EngineOpts", eo); g = ~contains(R.Split, "random");
  E = @(s) R.EngineMARE(R.Split == s); B = @(s) R.BiasRatio(R.Split == s);
  line = sprintf("| %s | %.1f%% (%.2f) | %.3f | %.1f%% (%.2f) | %.1f%% (%.2f) | %.1f%% (%.2f) | %.1f%% (%.2f) | %.1f%% (%.2f) | %.1f%% (%.2f) | %.1f%% | %d/12 |", ...
    name, m.MARE, m.ratioMean, mean(b.qLCB > y), mlp.MARE, mlp.ratioMean, E("pressure-low-out"), B("pressure-low-out"), E("pressure-high-out"), B("pressure-high-out"), ...
    E("massflux-low-out"), B("massflux-low-out"), E("profile-inlet-peaked-out"), B("profile-inlet-peaked-out"), E("profile-outlet-peaked-out"), B("profile-outlet-peaked-out"), mean(R.EngineMARE(g)), nnz(R.dMARE(g) > 0));
  disp(line); fprintf(logf, "%s\n", line);
end
fclose(logf);
