function makeFig1Workflow(outDir)
%MAKEFIG1WORKFLOW  Fig. 1 -- clean vector block diagram of the workflow.
%   Phase II XML data -> feature/profile audit -> uniform baseline -> residual
%   engine -> conformal LCB -> transient DT margin -> headroom proxy. Plain
%   academic block diagram (no AI/decoration). PNG + vector PDF.

arguments
    outDir (1,1) string = "C:\Users\Mehmet\Desktop\Nuclear3\results\figures"
end
if ~isfolder(outDir), mkdir(outDir); end

fig = figure("Color", "w", "Position", [100 100 1100 460]);
axes(fig, "Position", [0 0 1 1]); axis off;

boxes = ["Phase II" + newline + "XML data", "feature /" + newline + "profile audit", ...
    "uniform" + newline + "baseline", "residual" + newline + "engine", ...
    "conformal" + newline + "LCB", "transient DT" + newline + "margin", ...
    "headroom" + newline + "proxy"];
w = 0.20; h = 0.20;
cx1 = [0.12 0.37 0.62 0.87]; y1 = 0.60;
cx2 = [0.87 0.55 0.23];      y2 = 0.18;
cx = [cx1 cx2]; cy = [y1 y1 y1 y1 y2 y2 y2];
faces = [repmat([0.93 0.95 0.99], 4, 1); 1.00 0.93 0.85; 0.90 0.96 0.90; 0.97 0.92 0.97];

for i = 1:7
    annotation(fig, "textbox", [cx(i)-w/2, cy(i)-h/2, w, h], "String", boxes(i), ...
        "HorizontalAlignment", "center", "VerticalAlignment", "middle", "FontSize", 10, ...
        "EdgeColor", [0.2 0.2 0.2], "LineWidth", 1.1, "BackgroundColor", faces(i, :), ...
        "FitBoxToText", "off");
end
for i = 1:3
    annotation(fig, "arrow", [cx1(i)+w/2, cx1(i+1)-w/2], [y1 y1], "LineWidth", 1.4);
end
annotation(fig, "arrow", [cx1(4), cx2(1)], [y1-h/2, y2+h/2], "LineWidth", 1.4);
for i = 1:2
    annotation(fig, "arrow", [cx2(i)-w/2, cx2(i+1)+w/2], [y2 y2], "LineWidth", 1.4);
end

annotation(fig, "textbox", [0 0.90 1 0.08], "String", ...
    "Profile-aware conservative CHF digital-twin workflow", ...
    "FontSize", 13, "FontWeight", "bold", "EdgeColor", "none", "HorizontalAlignment", "center");
annotation(fig, "textbox", [0.55 0.01 0.44 0.06], "String", ...
    "Python: optional external cross-check (not on the main path)", ...
    "FontSize", 8, "FontAngle", "italic", "EdgeColor", "none", "HorizontalAlignment", "right");

exportgraphics(fig, fullfile(outDir, "fig1_workflow.png"), "Resolution", 200);
exportgraphics(fig, fullfile(outDir, "fig1_workflow.pdf"), "ContentType", "vector");
fprintf("Saved Fig 1 workflow schematic\n");
end
