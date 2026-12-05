% run_r2_audits.m
% R2 revision (Reviewer 2 comment 3; Reviewer 1 comment 8): extended grouped
% validation (pressure, peaking, mass-flux and profile-type leave-one-group-out)
% and the conformal-shift audit with the weighted (covariate-shift)
% recalibration columns. The first seven rows of each table reproduce the
% locked R1 numbers (same seeds); the new rows follow.
dataDir = fullfile(fileparts(mfilename("fullpath")), "..", "data", "raw");
Tu = loadCHFDataset(fullfile(dataDir, "uniform.xml"));
Tn = loadCHFDataset(fullfile(dataDir, "nonuniform.xml"));

R3 = runDomainOutAudit(Tu, Tn);
disp(R3(:, {'Split', 'nTest', 'BaseMARE', 'EngineMARE', 'dMARE', 'BiasRatio', 'UnsafeRate'}));
g = ~contains(R3.Split, "random");
fprintf("Leave-one-group-out summary over %d grouped splits: base %.1f%%, engine %.1f%%, engine better on %d/%d\n", ...
    nnz(g), mean(R3.BaseMARE(g)), mean(R3.EngineMARE(g)), nnz(R3.dMARE(g) > 0), nnz(g));

R4 = runConformalShiftAudit(Tu, Tn, 0.05);
disp(R4(:, {'Split', 'PointUnsafe', 'LCBUnsafe', 'Verdict', 'LCBUnsafeWeighted', ...
    'FracUninformative', 'nEffWeighted', 'VerdictWeighted'}));

% (Reviewer 1 comment 4) applicability-score scale sensitivity on pressure-low-out.
cols = {'Diameter','Length','Pressure','MassFlux','InletEnthalpy','HeatFlux','WallPower','WallMesh','axialPosition'};
eP = quantile(Tn.Pressure, [1/3 2/3]); te = Tn.Pressure <= eP(1); gu = Tu.Pressure <= eP(1);
Rin = [Tu(~gu, cols); Tn(~te, cols)];
sStd = applicabilityScore(Tn(te, :), Rin);
sMad = applicabilityScore(Tn(te, :), Rin, "Scale", "mad");
fprintf("\nApplicability score, pressure-low-out test set (n = %d):\n", nnz(te));
fprintf("  std-scaled: mean %.2f, flagged (>1) %.0f%%, mean gate weight exp(-s/2) %.2f\n", mean(sStd), 100*mean(sStd > 1), mean(exp(-sStd/2)));
fprintf("  MAD-scaled: mean %.2f, flagged (>1) %.0f%%, mean gate weight exp(-s/2) %.2f\n", mean(sMad), 100*mean(sMad > 1), mean(exp(-sMad/2)));
fprintf("  Spearman rank correlation between the two scores: %.3f\n", corr(sStd, sMad, "Type", "Spearman"));
