function makeFig8TransientMargin(outDir)
%MAKEFIG8TRANSIENTMARGIN  Fig. 8 -- transient margin tracking + headroom proxy.
%   (a) min_z M_LCB(t) for four transients; (b) M_LCB(z,t) heatmap for the power
%   ramp with the M=1 contour; (c) operational-headroom proxy H(t); (d) axial
%   margin profile at ramp start vs end. Flux-based demonstrator. PNG + PDF.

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
cal = calibrateConservativeCHFBound(predictProfileAwareCHFEngine(eng, Tca), Tca.HeatFlux, 0.05);

Xp = profileFeatureMatrix(Tte);
cand = find(Xp(:,2) > 0.55 & Xp(:,1) > 1.6);
if isempty(cand), [~, k] = max(Xp(:,1)); else, [~, j] = min(abs(Xp(cand,1)-1.8)); k = cand(j); end
cs = Tte(k, :);
caseS = struct('Diameter', cs.Diameter, 'Length', cs.Length, 'WallPower', cs.WallPower{1}, ...
    'WallMesh', cs.WallMesh{1}, 'axialPosition', cs.axialPosition{1}, ...
    'P0', cs.Pressure, 'G0', cs.MassFlux, 'hin0', cs.InletEnthalpy);
vn5 = {'Diameter','Length','Pressure','MassFlux','InletEnthalpy','WallPower','WallMesh','axialPosition'};
Tb = table(caseS.Diameter, caseS.Length, caseS.P0, caseS.G0, caseS.hin0, ...
    {caseS.WallPower}, {caseS.WallMesh}, {caseS.axialPosition}, 'VariableNames', vn5);
bb = conservativeCHFBound(predictProfileAwareCHFEngine(eng, Tb), cal);
caseS.qavg0 = bb.qLCB / (1.4 * max(caseS.WallPower));

nt = 50; t = linspace(0, 1, nt); o = ones(1, nt);
scen = {};
scen{1} = struct('name', "power ramp", 't', t, 'Pressure', caseS.P0*o, 'MassFlux', caseS.G0*o, 'InletEnthalpy', caseS.hin0*o, 'qavg', caseS.qavg0*(1+0.5*t));
scen{2} = struct('name', "flow reduction", 't', t, 'Pressure', caseS.P0*o, 'MassFlux', caseS.G0*(1-0.5*t), 'InletEnthalpy', caseS.hin0*o, 'qavg', caseS.qavg0*o);
scen{3} = struct('name', "depressurization", 't', t, 'Pressure', caseS.P0*(1-0.3*t), 'MassFlux', caseS.G0*o, 'InletEnthalpy', caseS.hin0*o, 'qavg', caseS.qavg0*o);
scen{4} = struct('name', "inlet enthalpy", 't', t, 'Pressure', caseS.P0*o, 'MassFlux', caseS.G0*o, 'InletEnthalpy', caseS.hin0*(1+0.3*t), 'qavg', caseS.qavg0*o);
outs = cell(4, 1);
for s = 1:4, outs{s} = transientCHFMargin(eng, cal, caseS, scen{s}); end
zL = caseS.axialPosition / caseS.Length;
cols = lines(4);

fig = figure("Color", "w", "Position", [100 100 1000 760]);
tl = tiledlayout(fig, 2, 2, "TileSpacing", "compact", "Padding", "compact");

ax1 = nexttile(tl); hold(ax1, "on");
for s = 1:4, plot(ax1, outs{s}.t, outs{s}.minM, "LineWidth", sty.lw, "Color", cols(s,:)); end
yline(ax1, 1, "--", "Color", sty.colUnsafe, "LineWidth", sty.lw, "Label", "M=1");
hold(ax1, "off"); grid(ax1, "on");
xlabel(ax1, "normalized time (-)", "FontSize", sty.font);
ylabel(ax1, "min_z M_{LCB} (-)", "FontSize", sty.font);
title(ax1, "(a) Transient conservative margin", "FontSize", sty.font);
legend(ax1, [scen{1}.name, scen{2}.name, scen{3}.name, scen{4}.name], "Location", "southwest", "FontSize", 9);

ax2 = nexttile(tl);
imagesc(ax2, outs{1}.t, zL, outs{1}.M); set(ax2, "YDir", "normal"); colorbar(ax2);
hold(ax2, "on");
contour(ax2, outs{1}.t, zL, outs{1}.M, [1 1], "Color", sty.colUnsafe, "LineWidth", sty.lw);
hold(ax2, "off");
xlabel(ax2, "normalized time (-)", "FontSize", sty.font);
ylabel(ax2, "z / L (-)", "FontSize", sty.font);
title(ax2, "(b) M_{LCB}(z,t): power ramp (red = M=1)", "FontSize", sty.font);

ax3 = nexttile(tl); hold(ax3, "on");
plot(ax3, outs{1}.t, operationalHeadroom(outs{1}.minM, 1.0), "LineWidth", sty.lw, "Color", sty.colLCB);
plot(ax3, outs{1}.t, operationalHeadroom(outs{1}.minM, 1.3), "LineWidth", sty.lw, "Color", sty.colEngine);
yline(ax3, 0, "--", "Color", sty.colUnsafe, "LineWidth", sty.lw);
hold(ax3, "off"); grid(ax3, "on");
xlabel(ax3, "normalized time (-)", "FontSize", sty.font);
ylabel(ax3, "headroom proxy H (-)", "FontSize", sty.font);
title(ax3, "(c) Operational headroom (power ramp)", "FontSize", sty.font);
legend(ax3, ["M_{limit}=1.0", "M_{limit}=1.3"], "Location", "southwest", "FontSize", 9);

ax4 = nexttile(tl); hold(ax4, "on");
plot(ax4, zL, outs{1}.M(:,1), "LineWidth", sty.lw, "Color", sty.colLCB);
plot(ax4, zL, outs{1}.M(:,end), "LineWidth", sty.lw, "Color", sty.colEngine);
yline(ax4, 1, "--", "Color", sty.colUnsafe, "LineWidth", sty.lw);
hold(ax4, "off"); grid(ax4, "on");
xlabel(ax4, "z / L (-)", "FontSize", sty.font);
ylabel(ax4, "M_{LCB}(z) (-)", "FontSize", sty.font);
title(ax4, "(d) Axial margin: ramp start vs end", "FontSize", sty.font);
legend(ax4, ["t = 0", "t = end"], "Location", "best", "FontSize", 9);

annotation(fig, "textbox", [0 0 1 0.035], "String", ...
    "Flux-based demonstrator; not a full local-quality subchannel validation.", ...
    "HorizontalAlignment", "center", "EdgeColor", "none", "FontAngle", "italic", "FontSize", 8);
exportgraphics(fig, fullfile(outDir, "fig8_transient_margin.png"), "Resolution", 200);
exportgraphics(fig, fullfile(outDir, "fig8_transient_margin.pdf"), "ContentType", "vector");
fprintf("Saved Fig 8 (case peaking %.2f; ramp minM %.2f -> %.2f)\n", Xp(k,1), outs{1}.minM(1), outs{1}.minM(end));
end
