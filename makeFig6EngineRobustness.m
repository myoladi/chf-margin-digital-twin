function makeFig6EngineRobustness(outDir)
%MAKEFIG6ENGINEROBUSTNESS  Fig. 6 -- engine improvement + domain-out robustness.
%   (a) random hold-out parity (base vs engine) with MARE; (b) base vs engine
%   MARE across the 7 domain-out splits. Saves PNG + vector PDF.

arguments
    outDir (1,1) string = "C:\Users\Mehmet\Desktop\Nuclear3\results\figures"
end
if ~isfolder(outDir), mkdir(outDir); end
dataDir = "C:\Users\Mehmet\Desktop\Nuclear3\data\raw";
Tu = loadCHFDataset(fullfile(dataDir, "uniform.xml"));
Tn = loadCHFDataset(fullfile(dataDir, "nonuniform.xml"));
sty = figStyle();

rng(0, "twister"); n = height(Tn); idx = randperm(n); ntr = round(0.8 * n);
Ttr = Tn(idx(1:ntr), :); Tte = Tn(idx(ntr+1:end), :);
eng = fitProfileAwareCHFEngine(Tu, Ttr);
qE = predictProfileAwareCHFEngine(eng, Tte);
qB = predictLogLinearCHF(eng.baseModel, Tte);
y = Tte.HeatFlux;
mE = chfErrorMetrics(qE, y); mB = chfErrorMetrics(qB, y);

R = runDomainOutAudit(Tu, Tn);

fig = figure("Color", "w", "Position", [100 100 980 440]);
tl = tiledlayout(fig, 1, 2, "TileSpacing", "compact", "Padding", "compact");

ax1 = nexttile(tl); hold(ax1, "on");
scatter(ax1, y, qB, 12, sty.colBase, "filled", "MarkerFaceAlpha", 0.30);
scatter(ax1, y, qE, 12, sty.colEngine, "filled", "MarkerFaceAlpha", 0.30);
lims = [min(y)*0.6, max(y)*1.6];
plot(ax1, lims, lims, "k--", "LineWidth", sty.lw);
hold(ax1, "off"); set(ax1, "XScale", "log", "YScale", "log");
axis(ax1, [lims lims]); grid(ax1, "on");
xlabel(ax1, "measured CHF (W/m^2)", "FontSize", sty.font);
ylabel(ax1, "predicted CHF (W/m^2)", "FontSize", sty.font);
title(ax1, sprintf("(a) Random hold-out parity (MARE: base %.0f%%, engine %.0f%%)", mB.MARE, mE.MARE), "FontSize", sty.font);
legend(ax1, ["base", "engine", "y = x"], "Location", "northwest", "FontSize", 9);

ax2 = nexttile(tl);
hb = bar(ax2, 1:height(R), [R.BaseMARE, R.EngineMARE]);
hb(1).FaceColor = sty.colBase; hb(2).FaceColor = sty.colEngine;
labels = strings(height(R), 1);
for i = 1:height(R), labels(i) = shortSplit(R.Split(i)); end
set(ax2, "XTick", 1:height(R), "XTickLabel", labels, "XTickLabelRotation", 30, "FontSize", 9);
ylabel(ax2, "MARE (%)", "FontSize", sty.font);
title(ax2, "(b) Domain-out robustness (base vs engine)", "FontSize", sty.font);
legend(ax2, ["base", "engine"], "Location", "northwest", "FontSize", 9); grid(ax2, "on");

exportgraphics(fig, fullfile(outDir, "fig6_engine_robustness.png"), "Resolution", 200);
exportgraphics(fig, fullfile(outDir, "fig6_engine_robustness.pdf"), "ContentType", "vector");
fprintf("Saved Fig 6 (base MARE %.0f%% -> engine %.0f%%)\n", mB.MARE, mE.MARE);
end

function s = shortSplit(name)
s = replace(name, "pressure-", "P:");
s = replace(s, "peaking-", "pk:");
s = replace(s, "-out", "");
s = replace(s, "random (reference)", "random");
end
