function makeFig5PenaltyEnvelope(outDir)
%MAKEFIG5PENALTYENVELOPE  Fig. 5 -- the non-uniform penalty envelope (thesis figure).
%   Shows R = q''_base / q''_measured vs axial peaking factor for the
%   uniform-equivalent baseline (faint points + binned median + 10-90% band)
%   against R = 1 (the CHF threshold, where R>1 = unsafe over-prediction), with
%   the profile-aware engine's out-of-fold R median overlaid. A lower panel
%   shows the mean-R correction by peaking tertile. Saves PNG + vector PDF.
%
%   Engine R uses 5-fold out-of-fold predictions (no point is used to train its
%   own prediction); the base is uniform-only (never trained on non-uniform).

arguments
    outDir (1,1) string = "C:\Users\Mehmet\Desktop\Nuclear3\results\figures"
end
if ~isfolder(outDir)
    mkdir(outDir);
end
dataDir = "C:\Users\Mehmet\Desktop\Nuclear3\data\raw";

Tu = loadCHFDataset(fullfile(dataDir, "uniform.xml"));
Tn = loadCHFDataset(fullfile(dataDir, "nonuniform.xml"));
sty = figStyle();

% Base R: uniform-only baseline applied to all non-uniform cases (no leakage).
baseModel = fitLogLinearCHF(Tu);
Rbase = predictLogLinearCHF(baseModel, Tn) ./ Tn.HeatFlux;

% Engine R: 5-fold out-of-fold predictions.
n = height(Tn); K = 5;
rng(0, "twister");
fold = mod(randperm(n)', K) + 1;
qEng = zeros(n, 1);
for k = 1:K
    tr = fold ~= k; te = fold == k;
    eng = fitProfileAwareCHFEngine(Tu, Tn(tr, :));
    qEng(te) = predictProfileAwareCHFEngine(eng, Tn(te, :));
end
Reng = qEng ./ Tn.HeatFlux;

pk = profileFeatureMatrix(Tn);
pk = pk(:, 1);

% Binned median + 10-90% band vs peaking.
nb = 10;
edges = linspace(min(pk), max(pk), nb + 1);
ctr = ((edges(1:end-1) + edges(2:end)) / 2).';
[medB, loB, hiB, medE] = deal(nan(nb, 1));
for b = 1:nb
    if b < nb
        m = pk >= edges(b) & pk < edges(b+1);
    else
        m = pk >= edges(b) & pk <= edges(b+1);
    end
    if any(m)
        medB(b) = median(Rbase(m));
        loB(b)  = quantile(Rbase(m), 0.10);
        hiB(b)  = quantile(Rbase(m), 0.90);
        medE(b) = median(Reng(m));
    end
end
vv = ~isnan(medB);

fig = figure("Color", "w", "Position", [100 100 720 640]);
tl = tiledlayout(fig, 3, 1, "TileSpacing", "compact", "Padding", "compact");

% Main panel.
ax1 = nexttile(tl, [2 1]);
hold(ax1, "on");
scatter(ax1, pk, Rbase, 8, sty.band, "filled", "MarkerFaceAlpha", 0.30);
fill(ax1, [ctr(vv); flipud(ctr(vv))], [loB(vv); flipud(hiB(vv))], ...
    sty.colBase, "FaceAlpha", 0.18, "EdgeColor", "none");
hMedB = plot(ax1, ctr(vv), medB(vv), "-", "Color", sty.colBase, "LineWidth", sty.lw + 0.4);
hMedE = plot(ax1, ctr(vv), medE(vv), "-", "Color", sty.colEngine, "LineWidth", sty.lw + 0.4);
hThr = yline(ax1, 1, "--", "Color", sty.colUnsafe, "LineWidth", sty.lw);
hold(ax1, "off");
grid(ax1, "on");
ylabel(ax1, "R = q''_{base} / q''_{measured}  (-)", "FontSize", sty.font);
title(ax1, "Non-uniform penalty envelope (Phase II; engine via out-of-fold)", "FontSize", sty.font);
xlabel(ax1, "axial peaking factor (-)", "FontSize", sty.font);
legend(ax1, [hMedB, hMedE, hThr], ...
    ["base median (10-90% band)", "profile-aware engine median (OOF)", "R = 1 (CHF threshold)"], ...
    "Location", "northwest", "FontSize", 9);

% Lower panel: mean R by peaking tertile, base vs engine.
ax2 = nexttile(tl);
eK = quantile(pk, [1/3 2/3]);
g = discretize(pk, [-inf, eK(1), eK(2), inf]);
mb = arrayfun(@(t) mean(Rbase(g == t)), 1:3);
me = arrayfun(@(t) mean(Reng(g == t)), 1:3);
hb = bar(ax2, [mb; me].');
hb(1).FaceColor = sty.colBase;
hb(2).FaceColor = sty.colEngine;
yline(ax2, 1, "--", "Color", sty.colUnsafe, "LineWidth", sty.lw);
set(ax2, "XTickLabel", ["low", "mid", "high"]);
xlabel(ax2, "axial-peaking tertile", "FontSize", sty.font);
ylabel(ax2, "mean R (-)", "FontSize", sty.font);
legend(ax2, ["base", "engine"], "Location", "northwest", "FontSize", 9);
grid(ax2, "on");

exportgraphics(fig, fullfile(outDir, "fig5_penalty_envelope.png"), "Resolution", 200);
exportgraphics(fig, fullfile(outDir, "fig5_penalty_envelope.pdf"), "ContentType", "vector");
fprintf("Saved Fig 5 (base median R: %.2f-%.2f; engine collapses toward 1) to %s\n", ...
    min(medB(vv)), max(medB(vv)), outDir);
end
