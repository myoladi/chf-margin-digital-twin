% run_r3_seed_check.m  Split sensitivity of the adopted backbone against the submitted
% backbone on twenty further random 60/20/20 partitions (seeds 1 to 20; seed 0 was the
% development partition). Writes results/r3_seed_check.md.
root = fullfile(fileparts(mfilename("fullpath")), ".."); dataDir = fullfile(root, "data", "raw");
Tu = loadCHFDataset(fullfile(dataDir, "uniform.xml")); Tn = loadCHFDataset(fullfile(dataDir, "nonuniform.xml"));
cfg = {"submitted backbone", {"Anchor", "", "PhysicsPrior", "", "GateSpace", "base"}; "revised backbone", {}};
seeds = 1:20; R = nan(numel(seeds), 2, 4);
for i = 1:numel(seeds)
    rng(seeds(i), "twister"); n = height(Tn); idx = randperm(n); ntr = round(0.6*n); nca = round(0.2*n);
    Ttr = Tn(idx(1:ntr), :); Tca = Tn(idx(ntr+1:ntr+nca), :); Tte = Tn(idx(ntr+nca+1:end), :); y = Tte.HeatFlux;
    for c = 1:2
        eo = cfg{c, 2}; eng = fitProfileAwareCHFEngine(Tu, Ttr, eo{:});
        q = predictProfileAwareCHFEngine(eng, Tte); cal = calibrateConservativeCHFBound(predictProfileAwareCHFEngine(eng, Tca), Tca.HeatFlux, 0.05);
        b = conservativeCHFBound(q, cal); m = chfErrorMetrics(q, y); sm = chfSafetyMetrics(y, b.qLCB, b.qL, b.qU);
        R(i, c, :) = [m.MARE, m.ratioMean, sm.unsafeOverpredictionRate, sm.picp];
    end
    fprintf("seed %2d | submitted %.1f%% (%.2f) LCB %.3f | revised %.1f%% (%.2f) LCB %.3f\n", seeds(i), R(i,1,1), R(i,1,2), R(i,1,3), R(i,2,1), R(i,2,2), R(i,2,3));
end
out = fopen(fullfile(root, "results", "r3_seed_check.md"), "w");
fprintf(out, "# Split sensitivity, seeds 1 to 20 (development used seed 0 only)\n\n| backbone | MARE mean (std) | bias mean (std) | LCB unsafe mean (std) | PICP mean (std) |\n|---|---|---|---|---|\n");
for c = 1:2, fprintf(out, "| %s | %.1f%% (%.1f) | %.3f (%.3f) | %.3f (%.3f) | %.3f (%.3f) |\n", cfg{c,1}, mean(R(:,c,1)), std(R(:,c,1)), mean(R(:,c,2)), std(R(:,c,2)), mean(R(:,c,3)), std(R(:,c,3)), mean(R(:,c,4)), std(R(:,c,4))); end
fprintf(out, "\nrevised MARE below submitted on %d of %d seeds; mean paired difference %.2f points (std %.2f); LCB unsafe within 0.03..0.08 on %d of %d seeds (revised) and %d of %d (submitted)\n", nnz(R(:,2,1) < R(:,1,1)), numel(seeds), mean(R(:,1,1) - R(:,2,1)), std(R(:,1,1) - R(:,2,1)), nnz(R(:,2,3) >= 0.03 & R(:,2,3) <= 0.08), numel(seeds), nnz(R(:,1,3) >= 0.03 & R(:,1,3) <= 0.08), numel(seeds));
fprintf(out, "\n| seed | submitted MARE | submitted bias | submitted LCB | revised MARE | revised bias | revised LCB |\n|---|---|---|---|---|---|---|\n");
for i = 1:numel(seeds), fprintf(out, "| %d | %.1f%% | %.2f | %.3f | %.1f%% | %.2f | %.3f |\n", seeds(i), R(i,1,1), R(i,1,2), R(i,1,3), R(i,2,1), R(i,2,2), R(i,2,3)); end
fclose(out); save(fullfile(root, "results", "r3_seed_check.mat"), "R", "seeds", "cfg"); fprintf("written results/r3_seed_check.md\n");
