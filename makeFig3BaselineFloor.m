function makeFig3BaselineFloor(outDir)
%MAKEFIG3BASELINEFLOOR  Fig. 3 -- uniform baseline floor.
%   (a) MARE of mean / median / linear / log-linear baselines on the uniform
%   held-out test; (b) log-linear parity. Shows the error floor any model must
%   beat. PNG + vector PDF.

arguments
    outDir (1,1) string = "C:\Users\Mehmet\Desktop\Nuclear3\results\figures"
end
if ~isfolder(outDir), mkdir(outDir); end
dataDir = "C:\Users\Mehmet\Desktop\Nuclear3\data\raw";
Tu = loadCHFDataset(fullfile(dataDir, "uniform.xml"));
sty = figStyle();

rng(0, "twister"); n = height(Tu); idx = randperm(n); ntr = round(0.8 * n);
Ttr = Tu(idx(1:ntr), :); Tte = Tu(idx(ntr+1:end), :); y = Tte.HeatFlux;

qMean = repmat(mean(Ttr.HeatFlux), height(Tte), 1);
qMed  = repmat(median(Ttr.HeatFlux), height(Tte), 1);
rawcols = @(T) [ones(height(T),1), T.Diameter, T.Length, T.Pressure, T.MassFlux, T.InletEnthalpy];
bLin = rawcols(Ttr) \ Ttr.HeatFlux;
qLin = rawcols(Tte) * bLin;
model = fitLogLinearCHF(Ttr);
qLL = predictLogLinearCHF(model, Tte);

M = [chfErrorMetrics(qMean, y).MARE, chfErrorMetrics(qMed, y).MARE, ...
     chfErrorMetrics(qLin, y).MARE, chfErrorMetrics(qLL, y).MARE];

fig = figure("Color", "w", "Position", [100 100 980 420]);
tl = tiledlayout(fig, 1, 2, "TileSpacing", "compact", "Padding", "compact");

ax1 = nexttile(tl);
hb = bar(ax1, M, "FaceColor", "flat");
hb.CData = [sty.colBase; sty.colBase; sty.colBase; sty.colEngine];
set(ax1, "XTickLabel", ["mean"; "median"; "linear"; "log-linear"], "FontSize", 9);
ylabel(ax1, "MARE (%)", "FontSize", sty.font);
title(ax1, "(a) Uniform baseline floor (held-out)", "FontSize", sty.font);
grid(ax1, "on");

ax2 = nexttile(tl); hold(ax2, "on");
scatter(ax2, y, qLL, 12, sty.colEngine, "filled", "MarkerFaceAlpha", 0.30);
lims = [min(y)*0.6, max(y)*1.6];
plot(ax2, lims, lims, "k--", "LineWidth", sty.lw);
hold(ax2, "off"); set(ax2, "XScale", "log", "YScale", "log");
axis(ax2, [lims lims]); grid(ax2, "on");
xlabel(ax2, "measured CHF (W/m^2)", "FontSize", sty.font);
ylabel(ax2, "predicted CHF (W/m^2)", "FontSize", sty.font);
title(ax2, sprintf("(b) Log-linear parity (MARE %.0f%%)", M(4)), "FontSize", sty.font);

exportgraphics(fig, fullfile(outDir, "fig3_baseline_floor.png"), "Resolution", 200);
exportgraphics(fig, fullfile(outDir, "fig3_baseline_floor.pdf"), "ContentType", "vector");
fprintf("Saved Fig 3 (MARE mean/med/lin/loglin = %.0f/%.0f/%.0f/%.0f%%)\n", M(1), M(2), M(3), M(4));
end
