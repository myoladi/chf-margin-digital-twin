function makeFig2DataCoverage(outDir)
%MAKEFIG2DATACOVERAGE  Fig. 2 -- Phase II data coverage + example axial profiles.
%   (a) P-G coverage (P in MPa); (b) D-L coverage (D in mm); (c) example
%   normalized axial power profiles (uniform, inlet/middle/outlet-peaked, spike),
%   given the larger lower panel. PNG + vector PDF.

arguments
    outDir (1,1) string = "C:\Users\Mehmet\Desktop\Nuclear3\results\figures"
end
if ~isfolder(outDir), mkdir(outDir); end
dataDir = "C:\Users\Mehmet\Desktop\Nuclear3\data\raw";
Tu = loadCHFDataset(fullfile(dataDir, "uniform.xml"));
Tn = loadCHFDataset(fullfile(dataDir, "nonuniform.xml"));
sty = figStyle();

fig = figure("Color", "w", "Position", [100 100 1000 820]);
tl = tiledlayout(fig, 3, 2, "TileSpacing", "compact", "Padding", "compact");

ax1 = nexttile(tl); hold(ax1, "on");
scatter(ax1, Tu.Pressure/1e6, Tu.MassFlux, 10, sty.colBase, "filled", "MarkerFaceAlpha", 0.30);
scatter(ax1, Tn.Pressure/1e6, Tn.MassFlux, 10, sty.colEngine, "filled", "MarkerFaceAlpha", 0.30);
hold(ax1, "off"); set(ax1, "XScale", "log", "YScale", "log"); grid(ax1, "on");
xlabel(ax1, "pressure (MPa)", "FontSize", sty.font);
ylabel(ax1, "mass flux (kg/m^2 s)", "FontSize", sty.font);
title(ax1, "(a) P-G coverage", "FontSize", sty.font);
legend(ax1, ["uniform"; "non-uniform"], "Location", "southeast", "FontSize", 8);

ax2 = nexttile(tl); hold(ax2, "on");
scatter(ax2, Tu.Diameter*1000, Tu.Length, 10, sty.colBase, "filled", "MarkerFaceAlpha", 0.30);
scatter(ax2, Tn.Diameter*1000, Tn.Length, 10, sty.colEngine, "filled", "MarkerFaceAlpha", 0.30);
hold(ax2, "off"); grid(ax2, "on");
xlabel(ax2, "diameter (mm)", "FontSize", sty.font);
ylabel(ax2, "heated length (m)", "FontSize", sty.font);
title(ax2, "(b) D-L coverage", "FontSize", sty.font);

ax3 = nexttile(tl, [2 2]); hold(ax3, "on");
pk = profileFeatureMatrix(Tn); peaking = pk(:, 1); skew = pk(:, 2);
h = gobjects(0); L = strings(0, 1);
h(end+1) = plot(ax3, [0 1], [1 1], "-", "LineWidth", sty.lw, "Color", [0.2 0.2 0.2]);
L(end+1) = "uniform";
examples = {find(skew < 0.42 & peaking > 1.5, 1), "inlet-peaked"; ...
            find(skew > 0.46 & skew < 0.54 & peaking > 1.5, 1), "middle-peaked"; ...
            find(skew > 0.58 & peaking > 1.5, 1), "outlet-peaked"};
[~, iSpike] = max(peaking);
examples(end+1, :) = {iSpike, "spike"};
for e = 1:size(examples, 1)
    ii = examples{e, 1};
    if ~isempty(ii)
        z = Tn.axialPosition{ii} / Tn.Length(ii);
        h(end+1) = plot(ax3, z, Tn.WallPower{ii}, "-", "LineWidth", sty.lw); %#ok<AGROW>
        L(end+1) = examples{e, 2}; %#ok<AGROW>
    end
end
hold(ax3, "off"); grid(ax3, "on");
xlabel(ax3, "z / L (-)", "FontSize", sty.font);
ylabel(ax3, "q''(z) / q''_{avg} (-)", "FontSize", sty.font);
title(ax3, "(c) Example axial power profiles", "FontSize", sty.font);
legend(ax3, h, L, "Location", "best", "FontSize", 9);

exportgraphics(fig, fullfile(outDir, "fig2_data_coverage.png"), "Resolution", 200);
exportgraphics(fig, fullfile(outDir, "fig2_data_coverage.pdf"), "ContentType", "vector");
fprintf("Saved Fig 2 (coverage + %d example profiles)\n", numel(h));
end
