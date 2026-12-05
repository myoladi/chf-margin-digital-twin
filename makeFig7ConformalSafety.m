function makeFig7ConformalSafety(outDir)
%MAKEFIG7CONFORMALSAFETY  Fig. 7 -- conformal calibration + domain-shift audit.
%   (a) in-domain calibration curve (empirical unsafe rate vs target alpha);
%   (b) unsafe-overprediction reduction base -> engine -> engine+LCB at alpha=0.05;
%   (c) domain-shift LCB unsafe rate per split, coloured by verdict. PNG + PDF.

arguments
    outDir (1,1) string = "C:\Users\Mehmet\Desktop\Nuclear3\results\figures"
end
if ~isfolder(outDir), mkdir(outDir); end
dataDir = "C:\Users\Mehmet\Desktop\Nuclear3\data\raw";
Tu = loadCHFDataset(fullfile(dataDir, "uniform.xml"));
Tn = loadCHFDataset(fullfile(dataDir, "nonuniform.xml"));
sty = figStyle();

rng(0, "twister"); n = height(Tn); idx = randperm(n);
ntr = round(0.6*n); nca = round(0.2*n);
Ttr = Tn(idx(1:ntr), :); Tca = Tn(idx(ntr+1:ntr+nca), :); Tte = Tn(idx(ntr+nca+1:end), :);
eng = fitProfileAwareCHFEngine(Tu, Ttr);
qCal = predictProfileAwareCHFEngine(eng, Tca); yc = Tca.HeatFlux;
qTe = predictProfileAwareCHFEngine(eng, Tte); y = Tte.HeatFlux;
qB = predictLogLinearCHF(eng.baseModel, Tte);

alphas = (0.02:0.02:0.30)';
emp = zeros(numel(alphas), 1);
for i = 1:numel(alphas)
    c = calibrateConservativeCHFBound(qCal, yc, alphas(i));
    bnd = conservativeCHFBound(qTe, c);
    emp(i) = mean(bnd.qLCB > y);
end
c05 = calibrateConservativeCHFBound(qCal, yc, 0.05);
b05 = conservativeCHFBound(qTe, c05);
ubase = mean(qB > y); ueng = mean(qTe > y); ulcb = mean(b05.qLCB > y);

S = runConformalShiftAudit(Tu, Tn, 0.05);

fig = figure("Color", "w", "Position", [100 100 1180 400]);
tl = tiledlayout(fig, 1, 3, "TileSpacing", "compact", "Padding", "compact");

ax1 = nexttile(tl); hold(ax1, "on");
plot(ax1, alphas, emp, "-o", "Color", sty.colLCB, "LineWidth", sty.lw, ...
    "MarkerFaceColor", sty.colLCB, "MarkerSize", 4);
plot(ax1, [0 0.30], [0 0.30], "k--", "LineWidth", sty.lw);
hold(ax1, "off"); grid(ax1, "on"); axis(ax1, [0 0.30 0 0.30]);
xlabel(ax1, "target \alpha (-)", "FontSize", sty.font);
ylabel(ax1, "empirical unsafe rate (-)", "FontSize", sty.font);
title(ax1, "(a) In-domain empirical unsafe calibration", "FontSize", sty.font);
legend(ax1, ["LCB", "ideal"], "Location", "northwest", "FontSize", 9);

ax2 = nexttile(tl);
hb = bar(ax2, [ubase ueng ulcb], "FaceColor", "flat");
hb.CData = [sty.colBase; sty.colEngine; sty.colLCB];
yline(ax2, 0.05, "--", "Color", sty.colUnsafe, "LineWidth", sty.lw, "Label", "\alpha=0.05");
set(ax2, "XTickLabel", ["base pt"; "engine pt"; "engine+LCB"], "FontSize", 9);
ylabel(ax2, "unsafe overprediction (-)", "FontSize", sty.font);
title(ax2, "(b) Unsafe reduction (held-out)", "FontSize", sty.font); grid(ax2, "on");

ax3 = nexttile(tl);
hb3 = bar(ax3, S.LCBUnsafe, "FaceColor", "flat");
cmap = [0.0 0.6 0.3; 0.9 0.7 0.0; 0.8 0.1 0.1];
for i = 1:height(S)
    switch S.Verdict(i)
        case "calibrated", hb3.CData(i, :) = cmap(1, :);
        case "marginal",   hb3.CData(i, :) = cmap(2, :);
        otherwise,         hb3.CData(i, :) = cmap(3, :);
    end
end
yline(ax3, 0.05, "--", "Color", sty.colUnsafe, "LineWidth", sty.lw);
labels = strings(height(S), 1);
for i = 1:height(S), labels(i) = shortSplit(S.Split(i)); end
set(ax3, "XTick", 1:height(S), "XTickLabel", labels, "XTickLabelRotation", 30, "FontSize", 9);
ylabel(ax3, "LCB unsafe rate (-)", "FontSize", sty.font);
title(ax3, "(c) Domain-shift audit (green=cal, amber=marg, red=recal)", "FontSize", sty.font);
grid(ax3, "on");

exportgraphics(fig, fullfile(outDir, "fig7_conformal_safety.png"), "Resolution", 200);
exportgraphics(fig, fullfile(outDir, "fig7_conformal_safety.pdf"), "ContentType", "vector");
fprintf("Saved Fig 7 (unsafe base %.2f -> engine %.2f -> LCB %.2f)\n", ubase, ueng, ulcb);
end

function s = shortSplit(name)
s = replace(name, "pressure-", "P:");
s = replace(s, "peaking-", "pk:");
s = replace(s, "-out", "");
s = replace(s, "random (reference)", "random");
end
