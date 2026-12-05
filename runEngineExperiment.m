function res = runEngineExperiment(Tu, Tn, cfg)
%RUNENGINEEXPERIMENT  Configurable engine evaluation for the optimization loop.
%   RES = RUNENGINEEXPERIMENT(TU, TN, CFG) fits the profile-aware engine with a
%   configurable residual learner and evaluates it on the random hold-out plus
%   the 6 domain-out splits (3 pressure + 3 peaking tertiles).
%
%   CFG fields (all optional):
%       residual     - "gp" (default) | "linear" | "rf"
%       anchorUniform- include uniform data (peaking=1, residual~0) in the
%                      residual training set to anchor r(peaking->1)->0 (default false)
%       seed         - RNG seed (default 0)
%
%   RES: table (per split: Base/Engine MARE, dMARE, Bias) + summary scalars
%   randomMARE, nBeats (of 7), meanDomainMARE (6 splits), dMARE_pkLow.

arguments
    Tu table
    Tn table
    cfg struct = struct()
end
if ~isfield(cfg, "residual"), cfg.residual = "gp"; end
if ~isfield(cfg, "anchorUniform"), cfg.anchorUniform = false; end
if ~isfield(cfg, "seed"), cfg.seed = 0; end
if ~isfield(cfg, "basis"), cfg.basis = "constant"; end

cols = {'Diameter','Length','Pressure','MassFlux','InletEnthalpy','HeatFlux', ...
        'WallPower','WallMesh','axialPosition'};
Tuc = Tu(:, cols);
Tnc = Tn(:, cols);

peaking = profileFeatureMatrix(Tnc); peaking = peaking(:, 1);
Pn = Tnc.Pressure; Pu = Tuc.Pressure;

rng(cfg.seed, "twister");
rows = {};
n = height(Tnc); idx = randperm(n); ntr = round(0.8 * n);
rows{end+1} = lab(evalSplit(Tuc, Tnc(idx(1:ntr),:), Tnc(idx(ntr+1:end),:), cfg), "random");

eP = quantile(Pn, [1/3 2/3]);
gPn = discretize(Pn, [-inf, eP(1), eP(2), inf]);
gPu = discretize(Pu, [-inf, eP(1), eP(2), inf]);
lp = ["P-low", "P-mid", "P-high"];
for g = 1:3
    te = gPn == g;
    rows{end+1} = lab(evalSplit(Tuc(gPu ~= g, :), Tnc(~te, :), Tnc(te, :), cfg), lp(g)); %#ok<AGROW>
end

eK = quantile(peaking, [1/3 2/3]);
gK = discretize(peaking, [-inf, eK(1), eK(2), inf]);
lk = ["pk-low", "pk-mid", "pk-high"];
for g = 1:3
    te = gK == g;
    rows{end+1} = lab(evalSplit(Tuc, Tnc(~te, :), Tnc(te, :), cfg), lk(g)); %#ok<AGROW>
end

S = [rows{:}];
res.table = table([S.split].', [S.bMARE].', [S.eMARE].', [S.d].', [S.bias].', ...
    'VariableNames', {'Split', 'BaseMARE', 'EngineMARE', 'dMARE', 'Bias'});
res.randomMARE = S(1).eMARE;
res.nBeats = sum([S.d] > 0);
res.meanDomainMARE = mean([S(2:end).eMARE]);
res.dMARE_pkLow = S(5).d;
res.cfg = cfg;
end

function s = evalSplit(Tu_tr, Tn_tr, Tn_te, cfg)
base = fitLogLinearCHF(Tu_tr);
if cfg.anchorUniform
    Rtr = [Tu_tr; Tn_tr];
else
    Rtr = Tn_tr;
end
r = log(Rtr.HeatFlux) - log(predictLogLinearCHF(base, Rtr));
Xp = profileFeatureMatrix(Rtr);
switch cfg.residual
    case "gp"
        mdl = fitrgp(Xp, r, "BasisFunction", cfg.basis, ...
            "KernelFunction", "squaredexponential", "Standardize", true);
        rfun = @(X) predict(mdl, X);
    case "linear"
        mu = mean(Xp, 1); sg = std(Xp, 0, 1); sg(sg == 0) = 1;
        b = [ones(size(Xp,1),1), (Xp - mu) ./ sg] \ r;
        rfun = @(X) [ones(size(X,1),1), (X - mu) ./ sg] * b;
    case "rf"
        mdl = TreeBagger(100, Xp, r, "Method", "regression");
        rfun = @(X) predict(mdl, X);
end
qbTe = predictLogLinearCHF(base, Tn_te);
qE = exp(log(qbTe) + rfun(profileFeatureMatrix(Tn_te)));
y = Tn_te.HeatFlux;
mE = chfErrorMetrics(qE, y); mB = chfErrorMetrics(qbTe, y);
s.bMARE = mB.MARE; s.eMARE = mE.MARE; s.d = mB.MARE - mE.MARE; s.bias = mE.ratioMean;
end

function s = lab(s, name)
s.split = name;
end
