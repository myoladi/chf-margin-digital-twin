function makeFig4BaselineFailure(outDir)
%MAKEFIG4BASELINEFAILURE  Fig. 4 -- uniform-equivalent baseline failure under
%   non-uniform axial power (problem diagnosis; base only, NO engine).
%   (a) measured-vs-predicted parity (uniform-equivalent base); (b) histogram of
%   R = q''_base/q''_measured; (c) unsafe over-prediction fraction (R>1) by
%   peaking tertile. PNG + vector PDF.

arguments
    outDir (1,1) string = "C:\Users\Mehmet\Desktop\Nuclear3\results\figures"
end
if ~isfolder(outDir), mkdir(outDir); end
dataDir = "C:\Users\Mehmet\Desktop\Nuclear3\data\raw";
Tu = loadCHFDataset(fullfile(dataDir, "uniform.xml"));
Tn = loadCHFDataset(fullfile(dataDir, "nonuniform.xml"));
sty = figStyle();

baseModel = fitLogLinearCHF(Tu);                 % uniform-only base
qB = predictLogLinearCHF(baseModel, Tn);
y = Tn.HeatFlux;
R = qB ./ y;
m = chfErrorMetrics(qB, y);
pk = profileFeatureMatrix(Tn); pk = pk(:, 1);

fig = figure("Color", "w", "Position", [100 100 1180 400]);
tl = tiledlayout(fig, 1, 3, "TileSpacing", "compact", "Padding", "compact");

ax1 = nexttile(tl); hold(ax1, "on");
scatter(ax1, y, qB, 12, sty.colBase, "filled", "MarkerFaceAlpha", 0.30);
lims = [min(y)*0.6, max(y)*1.6];
plot(ax1, lims, lims, "k--", "LineWidth", sty.lw);
hold(ax1, "off"); set(ax1, "XScale", "log", "YScale", "log");
axis(ax1, [lims lims]); grid(ax1, "on");
xlabel(ax1, "measured CHF (W/m^2)", "FontSize", sty.font);
ylabel(ax1, "predicted CHF (W/m^2)", "FontSize", sty.font);
title(ax1, sprintf("(a) Uniform-equivalent parity (MARE %.0f%%, mean R %.2f)", m.MARE, m.ratioMean), "FontSize", sty.font);

ax2 = nexttile(tl); hold(ax2, "on");
histogram(ax2, R, 40, "FaceColor", sty.colBase, "EdgeColor", "none");
xline(ax2, 1, "--", "Color", sty.colUnsafe, "LineWidth", sty.lw, "Label", "R = 1");
hold(ax2, "off"); grid(ax2, "on");
xlabel(ax2, "R = q''_{base} / q''_{measured} (-)", "FontSize", sty.font);
ylabel(ax2, "count", "FontSize", sty.font);
title(ax2, "(b) Over-prediction distribution", "FontSize", sty.font);

ax3 = nexttile(tl);
eK = quantile(pk, [1/3 2/3]);
g = discretize(pk, [-inf, eK(1), eK(2), inf]);
fr = arrayfun(@(t) mean(R(g == t) > 1), 1:3);
bar(ax3, fr, "FaceColor", sty.colUnsafe);
set(ax3, "XTickLabel", ["low"; "mid"; "high"], "FontSize", 9);
ylim(ax3, [0 1]); grid(ax3, "on");
xlabel(ax3, "axial-peaking tertile", "FontSize", sty.font);
ylabel(ax3, "unsafe over-prediction fraction, R > 1 (-)", "FontSize", sty.font);
title(ax3, "(c) Unsafe over-prediction vs peaking", "FontSize", sty.font);

exportgraphics(fig, fullfile(outDir, "fig4_baseline_failure.png"), "Resolution", 200);
exportgraphics(fig, fullfile(outDir, "fig4_baseline_failure.pdf"), "ContentType", "vector");
fprintf("Saved Fig 4 (base on non-uniform: MARE %.0f%%, mean R %.2f, R>1 frac %.2f)\n", m.MARE, m.ratioMean, mean(R > 1));
end
