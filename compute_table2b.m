% Recompute all Table 2b entries from the canonical base model so the table, the
% text, and Figure 11 use identical, code-reproducible values.
dataDir = "C:\Users\Mehmet\Desktop\Nuclear3\data\raw";
Tu = loadCHFDataset(fullfile(dataDir,"uniform.xml"));
Tn = loadCHFDataset(fullfile(dataDir,"nonuniform.xml"));
base = fitLogLinearCHF(Tu);
qB = predictLogLinearCHF(base, Tn); y = Tn.HeatFlux; R = qB ./ y;
pk = profileFeatureMatrix(Tn); pk = pk(:,1);
eK = quantile(pk,[1/3 2/3]); g = discretize(pk,[-inf,eK(1),eK(2),inf]);
lab = ["low","mid","high"];
for t = 1:3
    m = g==t;
    fprintf("%-4s: median peaking %.2f, over-pred ratio %.2f, MARE %.1f%%\n", ...
        lab(t), median(pk(m)), mean(R(m)), mean(abs(qB(m)-y(m))./y(m))*100);
end
fprintf("corr(peaking, ratio) = %.2f\n", corr(pk, R));
