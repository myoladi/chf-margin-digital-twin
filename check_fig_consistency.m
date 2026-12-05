% Check whether numbers embedded in Figures 11 and 15 match the locked text/tables.
dataDir = "C:\Users\Mehmet\Desktop\Nuclear3\data\raw";
Tu = loadCHFDataset(fullfile(dataDir,"uniform.xml"));
Tn = loadCHFDataset(fullfile(dataDir,"nonuniform.xml"));

% Figure 11: base mean prediction/measurement ratio by peaking tertile
baseModel = fitLogLinearCHF(Tu);
Rb = predictLogLinearCHF(baseModel, Tn) ./ Tn.HeatFlux;
pk = profileFeatureMatrix(Tn); pk = pk(:,1);
eK = quantile(pk,[1/3 2/3]); g = discretize(pk,[-inf,eK(1),eK(2),inf]);
mb = arrayfun(@(t) mean(Rb(g==t)), 1:3);
fprintf("Fig11 base tertile mean ratio: %.2f %.2f %.2f  (Table 2b: 1.06 1.13 1.29)\n", mb(1),mb(2),mb(3));

% Figure 15: unsafe overprediction base pt / engine pt / engine+LCB on 60/20/20
rng(0,"twister"); n=height(Tn); idx=randperm(n); ntr=round(0.6*n); nca=round(0.2*n);
Ttr=Tn(idx(1:ntr),:); Tca=Tn(idx(ntr+1:ntr+nca),:); Tte=Tn(idx(ntr+nca+1:end),:);
eng=fitProfileAwareCHFEngine(Tu,Ttr);
qB=predictLogLinearCHF(eng.baseModel,Tte); qTe=predictProfileAwareCHFEngine(eng,Tte); y=Tte.HeatFlux;
cal=calibrateConservativeCHFBound(predictProfileAwareCHFEngine(eng,Tca),Tca.HeatFlux,0.05);
b=conservativeCHFBound(qTe,cal);
fprintf("Fig15 unsafe base/eng/LCB: %.3f %.3f %.3f  (text: 0.689 0.554 0.045)\n", mean(qB>y),mean(qTe>y),mean(b.qLCB>y));
