% run_r3_anchor_loop.m  (Karpathy loop, experiments E1..E6: physics anchored base
% and Tong physics prior with profile space gating). Development signal: the
% grouped leave one regime out audit; guard: the random hold out. Appends one
% table row per candidate to results/r3_karpathy_log.md. Set R3_CANDS (indices)
% in the workspace to run a subset.
root = fullfile(fileparts(mfilename("fullpath")), "..");
dataDir = fullfile(root, "data", "raw");
Tu = loadCHFDataset(fullfile(dataDir, "uniform.xml"));
Tn = loadCHFDataset(fullfile(dataDir, "nonuniform.xml"));

% Exploration phase physics descriptor: local correlation on all uniform data.
% (The adopted configuration is confirmed split wise afterwards.)
loc = fitLocalCHF(Tu);
Tu = addTongMemoryColumn(Tu, loc, true);
tic; Tn = addTongMemoryColumn(Tn, loc, false); fprintf("dF precompute: %.0f s\n", toc);

cands = {
    "current: log linear base",                          {};
    "anchor Katto-Ohno (replace)",                       {"Anchor", "katto"};
    "anchor Bowring (replace)",                          {"Anchor", "bowring"};
    "anchor CISE-4 (replace)",                           {"Anchor", "cise"};
    "log linear + dF prior + profile gate",              {"PhysicsPrior", "dF", "GateSpace", "both"};
    "Katto (replace) + dF prior + profile gate",         {"Anchor", "katto", "PhysicsPrior", "dF", "GateSpace", "both"};
    "E7 blend Katto",                                    {"Anchor", "katto", "AnchorMode", "blend"};
    "E8 blend Katto + dF prior + profile gate",          {"Anchor", "katto", "AnchorMode", "blend", "PhysicsPrior", "dF", "GateSpace", "both"};
    "E9 log linear + dS prior + profile gate",           {"PhysicsPrior", "dS", "GateSpace", "both"};
    "E10 blend Katto + dS prior + profile gate",         {"Anchor", "katto", "AnchorMode", "blend", "PhysicsPrior", "dS", "GateSpace", "both"};
};
if ~exist("R3_CANDS", "var"), R3_CANDS = 1:size(cands, 1); end

rng(0, "twister"); n = height(Tn); idx = randperm(n); ntr = round(0.6*n); nca = round(0.2*n);
Ttr = Tn(idx(1:ntr), :); Tca = Tn(idx(ntr+1:ntr+nca), :); Tte = Tn(idx(ntr+nca+1:end), :);
y = Tte.HeatFlux; lowP = Tte.Pressure < 6.91e6;

% transient demonstrator case (same selection as makeIndividualFigures) and its pressure path
Xp = profileFeatureMatrix(Tte); cand = find(Xp(:,2) > 0.55 & Xp(:,1) > 1.6);
if isempty(cand), [~, k] = max(Xp(:,1)); else, [~, j] = min(abs(Xp(cand,1) - 1.8)); k = cand(j); end
fprintf("Transient demo case: P0 = %.2f MPa, G0 = %.0f kg/m2s, D = %.4f m, L = %.2f m | dataset P min %.2f MPa | depressurization end %.2f MPa | low-P edge 6.91 MPa\n", ...
    Tte.Pressure(k)/1e6, Tte.MassFlux(k), Tte.Diameter(k), Tte.Length(k), min(Tn.Pressure)/1e6, 0.7*Tte.Pressure(k)/1e6);

logf = fopen(fullfile(root, "results", "r3_karpathy_log.md"), "a");
fprintf(logf, "\n### Anchor / prior loop, run %s\n", string(datetime("now")));
fprintf(logf, "| candidate | random MARE (bias) | LCB unsafe | low-P in-domain (n=%d) | P-low-out | P-high-out | G-low-out | prof-inlet-out | prof-outlet-out | grouped mean | better |\n|---|---|---|---|---|---|---|---|---|---|---|\n", nnz(lowP));
for c = R3_CANDS
    name = cands{c, 1}; eo = cands{c, 2};
    t0 = tic;
    eng = fitProfileAwareCHFEngine(Tu, Ttr, eo{:});
    q = predictProfileAwareCHFEngine(eng, Tte);
    cal = calibrateConservativeCHFBound(predictProfileAwareCHFEngine(eng, Tca), Tca.HeatFlux, 0.05);
    b = conservativeCHFBound(q, cal); m = chfErrorMetrics(q, y); mlp = chfErrorMetrics(q(lowP), y(lowP));
    R = runDomainOutAudit(Tu, Tn, "EngineOpts", eo);
    g = ~contains(R.Split, "random");
    E = @(s) R.EngineMARE(R.Split == s); B = @(s) R.BiasRatio(R.Split == s);
    line = sprintf("| %s | %.1f%% (%.2f) | %.3f | %.1f%% (%.2f) | %.1f%% (%.2f) | %.1f%% (%.2f) | %.1f%% (%.2f) | %.1f%% (%.2f) | %.1f%% (%.2f) | %.1f%% | %d/12 |", ...
        name, m.MARE, m.ratioMean, mean(b.qLCB > y), mlp.MARE, mlp.ratioMean, ...
        E("pressure-low-out"), B("pressure-low-out"), E("pressure-high-out"), B("pressure-high-out"), ...
        E("massflux-low-out"), B("massflux-low-out"), E("profile-inlet-peaked-out"), B("profile-inlet-peaked-out"), ...
        E("profile-outlet-peaked-out"), B("profile-outlet-peaked-out"), mean(R.EngineMARE(g)), nnz(R.dMARE(g) > 0));
    fprintf("%s   [%.0f s]\n", line, toc(t0)); fprintf(logf, "%s\n", line);
end
fclose(logf);
