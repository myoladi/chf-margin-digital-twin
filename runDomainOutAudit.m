function results = runDomainOutAudit(Tuniform, Tnonuniform, opts)
%RUNDOMAINOUTAUDIT  Domain-out robustness audit of the profile-aware engine.
%   RESULTS = RUNDOMAINOUTAUDIT(TUNIFORM, TNONUNIFORM) evaluates the engine's
%   extrapolation robustness with leave-domain-out splits, NOT a random split:
%     - random (reference): 80/20 random hold-out of the non-uniform data;
%     - pressure-{low,mid,high}-out: hold out a pressure tertile from BOTH the
%       uniform base-training and the non-uniform residual-training, test on it;
%     - peaking-{low,mid,high}-out: hold out a non-uniform axial-peaking tertile
%       from residual-training (the uniform base has no peaking variation), test.
%     - massflux-{low,mid,high}-out: hold out a mass-flux tertile from BOTH sets.
%     - profile-{inlet-peaked,mid,outlet-peaked}-out: hold out a profile type
%       (axial power centroid z_c/L < 0.45, 0.45..0.55, > 0.55) from residual
%       training only (grouped, leave-one-profile-type-out validation).
%
%   For each split the engine is retrained on the in-domain data only. RESULTS
%   is a table: Split, nTest, BaseMARE, EngineMARE, dMARE (= Base - Engine),
%   BiasRatio (engine Pred/Meas mean), UnsafeRate (engine point q>meas fraction),
%   BaseRMSE, EngineRMSE.
%
%   Claim wording is decided AFTER inspecting RESULTS (improves-across-holdouts
%   vs reveals-extrapolation-limits); never assume generalization.
%
%   See also FITPROFILEAWARECHFENGINE, CHFERRORMETRICS, PROFILEFEATUREMATRIX.

arguments
    Tuniform    table
    Tnonuniform table
    opts.Seed (1,1) double = 0
    opts.EngineOpts (1,:) cell = {}
    opts.RecomputePriors (1,1) logical = false
end

peaking = profileFeatureMatrix(Tnonuniform);
peaking = peaking(:, 1);
Pn = Tnonuniform.Pressure;
Pu = Tuniform.Pressure;

rows = {};
engineOptsStore(opts.EngineOpts);
recomputePriorsStore(opts.RecomputePriors);

% Random reference (80/20).
rng(opts.Seed, "twister");
n = height(Tnonuniform); idx = randperm(n); ntr = round(0.8 * n);
rows{end+1} = labelRow(evalSplit(Tuniform, ...
    Tnonuniform(idx(1:ntr), :), Tnonuniform(idx(ntr+1:end), :)), "random (reference)");

% Pressure tertiles (held out of uniform base AND non-uniform residual training).
eP = quantile(Pn, [1/3 2/3]);
gPn = discretize(Pn, [-inf, eP(1), eP(2), inf]);
gPu = discretize(Pu, [-inf, eP(1), eP(2), inf]);
labP = ["pressure-low-out", "pressure-mid-out", "pressure-high-out"];
for g = 1:3
    te = gPn == g;
    rows{end+1} = labelRow(evalSplit(Tuniform(gPu ~= g, :), ...
        Tnonuniform(~te, :), Tnonuniform(te, :)), labP(g)); %#ok<AGROW>
end

% Peaking tertiles (held out of non-uniform residual training only).
eK = quantile(peaking, [1/3 2/3]);
gK = discretize(peaking, [-inf, eK(1), eK(2), inf]);
labK = ["peaking-low-out", "peaking-mid-out", "peaking-high-out"];
for g = 1:3
    te = gK == g;
    rows{end+1} = labelRow(evalSplit(Tuniform, ...
        Tnonuniform(~te, :), Tnonuniform(te, :)), labK(g)); %#ok<AGROW>
end

% Mass-flux tertiles (held out of uniform base AND non-uniform residual training).
Gn = Tnonuniform.MassFlux; Gu = Tuniform.MassFlux;
eG = quantile(Gn, [1/3 2/3]);
gGn = discretize(Gn, [-inf, eG(1), eG(2), inf]);
gGu = discretize(Gu, [-inf, eG(1), eG(2), inf]);
labG = ["massflux-low-out", "massflux-mid-out", "massflux-high-out"];
for g = 1:3
    te = gGn == g;
    rows{end+1} = labelRow(evalSplit(Tuniform(gGu ~= g, :), ...
        Tnonuniform(~te, :), Tnonuniform(te, :)), labG(g)); %#ok<AGROW>
end

% Profile-type groups by axial power centroid (held out of residual training only).
skew = profileFeatureMatrix(Tnonuniform); skew = skew(:, 2);
gS = discretize(skew, [-inf, 0.45, 0.55, inf]);
labS = ["profile-inlet-peaked-out", "profile-mid-out", "profile-outlet-peaked-out"];
for g = 1:3
    te = gS == g;
    if nnz(te) < 20, continue; end
    rows{end+1} = labelRow(evalSplit(Tuniform, ...
        Tnonuniform(~te, :), Tnonuniform(te, :)), labS(g)); %#ok<AGROW>
end

S = [rows{:}];
results = table([S.split].', [S.n].', [S.bMARE].', [S.eMARE].', [S.d].', ...
    [S.bias].', [S.unsafe].', [S.bRMSE].', [S.eRMSE].', ...
    'VariableNames', {'Split', 'nTest', 'BaseMARE', 'EngineMARE', 'dMARE', ...
    'BiasRatio', 'UnsafeRate', 'BaseRMSE', 'EngineRMSE'});
end

function s = evalSplit(Tuni, TnonTrain, TnonTest)
if recomputePriorsStore()
    locS = fitLocalCHF(Tuni);
    Tuni = addTongMemoryColumn(Tuni, locS, true);
    TnonTrain = addTongMemoryColumn(TnonTrain, locS, false);
    TnonTest = addTongMemoryColumn(TnonTest, locS, false);
end
eo = engineOptsStore(); engine = fitProfileAwareCHFEngine(Tuni, TnonTrain, eo{:});
qE = predictProfileAwareCHFEngine(engine, TnonTest);
qB = predictLogLinearCHF(engine.baseModel, TnonTest);
y = TnonTest.HeatFlux;
mE = chfErrorMetrics(qE, y);
mB = chfErrorMetrics(qB, y);
s.n = height(TnonTest);
s.bMARE = mB.MARE;  s.eMARE = mE.MARE;  s.d = mB.MARE - mE.MARE;
s.bias = mE.ratioMean;  s.unsafe = mean(qE > y);
s.bRMSE = mB.RMSE;  s.eRMSE = mE.RMSE;
end

function s = labelRow(s, name)
s.split = name;
end

function out = engineOptsStore(in)
persistent eo
if nargin > 0, eo = in; end
if isempty(eo), eo = {}; end
out = eo;
end

function out = recomputePriorsStore(in)
persistent v
if nargin > 0, v = in; end
if isempty(v), v = false; end
out = v;
end
