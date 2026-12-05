function results = runConformalShiftAudit(Tuniform, Tnonuniform, alpha, opts)
%RUNCONFORMALSHIFTAUDIT  Does the conformal bound hold under domain shift?
%   RESULTS = RUNCONFORMALSHIFTAUDIT(TUNIFORM, TNONUNIFORM, ALPHA) calibrates
%   the conservative lower bound on IN-DOMAIN held-out data and tests it on
%   OUT-OF-DOMAIN data, for the same splits as the domain-out audit. It answers:
%   does the unsafe-overprediction rate of the bound stay at/below ALPHA when
%   the test data is shifted out of the calibration domain?
%
%   Framing: in-domain conformal calibration controls unsafe overprediction near
%   the target level; the domain-shift audit identifies where local
%   recalibration is required. The safety claim is a CALIBRATED MONITORING
%   framework, not licensing.
%
%   For each split: engine trained on in-domain residual data; bound calibrated
%   on a disjoint in-domain calibration subset; both applied to the
%   out-of-domain test set.
%
%   RESULTS columns: Split, PointUnsafe, LCBUnsafe, Alpha, PICP,
%   MeanLCBpenalty (mean 1 - q''_LCB/q''_engine, the conservatism), Verdict
%   (calibrated | marginal | requires local recalibration).
%
%   See also RUNDOMAINOUTAUDIT, CALIBRATECONSERVATIVECHFBOUND, CHFSAFETYMETRICS.

arguments
    Tuniform    table
    Tnonuniform table
    alpha (1,1) double {mustBeInRange(alpha, 0, 1, "exclusive")} = 0.05
    opts.Seed (1,1) double = 0
    opts.EngineOpts (1,:) cell = {}
    opts.RecomputePriors (1,1) logical = false
end

peaking = profileFeatureMatrix(Tnonuniform);
peaking = peaking(:, 1);
Pn = Tnonuniform.Pressure;
Pu = Tuniform.Pressure;

rng(opts.Seed, "twister");
rows = {};
engineOptsStore(opts.EngineOpts);
recomputePriorsStore(opts.RecomputePriors);

n = height(Tnonuniform); idx = randperm(n); ntr = round(0.8 * n);
rows{end+1} = labelRow(evalConformalSplit(Tuniform, ...
    Tnonuniform(idx(1:ntr), :), Tnonuniform(idx(ntr+1:end), :), alpha), "random (reference)");

eP = quantile(Pn, [1/3 2/3]);
gPn = discretize(Pn, [-inf, eP(1), eP(2), inf]);
gPu = discretize(Pu, [-inf, eP(1), eP(2), inf]);
labP = ["pressure-low-out", "pressure-mid-out", "pressure-high-out"];
for g = 1:3
    te = gPn == g;
    rows{end+1} = labelRow(evalConformalSplit(Tuniform(gPu ~= g, :), ...
        Tnonuniform(~te, :), Tnonuniform(te, :), alpha), labP(g)); %#ok<AGROW>
end

eK = quantile(peaking, [1/3 2/3]);
gK = discretize(peaking, [-inf, eK(1), eK(2), inf]);
labK = ["peaking-low-out", "peaking-mid-out", "peaking-high-out"];
for g = 1:3
    te = gK == g;
    rows{end+1} = labelRow(evalConformalSplit(Tuniform, ...
        Tnonuniform(~te, :), Tnonuniform(te, :), alpha), labK(g)); %#ok<AGROW>
end

% Mass-flux tertiles (held out of uniform base AND non-uniform residual training).
Gn = Tnonuniform.MassFlux; Gu = Tuniform.MassFlux;
eG = quantile(Gn, [1/3 2/3]);
gGn = discretize(Gn, [-inf, eG(1), eG(2), inf]);
gGu = discretize(Gu, [-inf, eG(1), eG(2), inf]);
labG = ["massflux-low-out", "massflux-mid-out", "massflux-high-out"];
for g = 1:3
    te = gGn == g;
    rows{end+1} = labelRow(evalConformalSplit(Tuniform(gGu ~= g, :), ...
        Tnonuniform(~te, :), Tnonuniform(te, :), alpha), labG(g)); %#ok<AGROW>
end

% Profile-type groups by axial power centroid (held out of residual training only).
skew = profileFeatureMatrix(Tnonuniform); skew = skew(:, 2);
gS = discretize(skew, [-inf, 0.45, 0.55, inf]);
labS = ["profile-inlet-peaked-out", "profile-mid-out", "profile-outlet-peaked-out"];
for g = 1:3
    te = gS == g;
    if nnz(te) < 20, continue; end
    rows{end+1} = labelRow(evalConformalSplit(Tuniform, ...
        Tnonuniform(~te, :), Tnonuniform(te, :), alpha), labS(g)); %#ok<AGROW>
end

S = [rows{:}];
verdict = strings(numel(S), 1);
verdictW = strings(numel(S), 1);
for i = 1:numel(S)
    verdict(i) = verdictOf(S(i).lcbUnsafe, S(i).alpha);
    if isnan(S(i).lcbUnsafeW)
        verdictW(i) = "no calibration support";
    else
        verdictW(i) = verdictOf(S(i).lcbUnsafeW, S(i).alpha);
    end
end
results = table([S.split].', [S.pointUnsafe].', [S.lcbUnsafe].', [S.alpha].', ...
    [S.picp].', [S.penalty].', verdict, ...
    [S.lcbUnsafeW].', [S.fracUninformative].', [S.penaltyW].', [S.nEff].', verdictW, ...
    'VariableNames', {'Split', 'PointUnsafe', 'LCBUnsafe', 'Alpha', 'PICP', ...
    'MeanLCBpenalty', 'Verdict', 'LCBUnsafeWeighted', 'FracUninformative', ...
    'MeanLCBpenaltyWeighted', 'nEffWeighted', 'VerdictWeighted'});
end

function s = evalConformalSplit(Tuni, TnonIn, TnonTest, alpha)
n = height(TnonIn); idx = randperm(n); ntr = round(0.8 * n);
if recomputePriorsStore()
    locS = fitLocalCHF(Tuni);
    Tuni = addTongMemoryColumn(Tuni, locS, true);
    TnonIn = addTongMemoryColumn(TnonIn, locS, false);
    TnonTest = addTongMemoryColumn(TnonTest, locS, false);
end
eo = engineOptsStore(); engine = fitProfileAwareCHFEngine(Tuni, TnonIn(idx(1:ntr), :), eo{:});
TnonCal = TnonIn(idx(ntr+1:end), :);
cal = calibrateConservativeCHFBound( ...
    predictProfileAwareCHFEngine(engine, TnonCal), TnonCal.HeatFlux, alpha);
qE = predictProfileAwareCHFEngine(engine, TnonTest);
bnd = conservativeCHFBound(qE, cal);
y = TnonTest.HeatFlux;
m = chfSafetyMetrics(y, bnd.qLCB, bnd.qL, bnd.qU);
s.pointUnsafe = mean(qE > y);
s.lcbUnsafe = m.unsafeOverpredictionRate;
s.picp = m.picp;
s.penalty = mean(1 - bnd.qLCB ./ qE);
s.alpha = alpha;
% Weighted (covariate-shift) conformal recalibration: the in-domain calibration
% residuals are reweighted by the estimated likelihood ratio of the test
% conditions (WEIGHTEDCONSERVATIVECHFBOUND). Points without calibration
% support are flagged uninformative and excluded from the unsafe rate.
qCal = predictProfileAwareCHFEngine(engine, TnonCal);
wcb = weightedConservativeCHFBound(qCal, TnonCal.HeatFlux, chfFeatureMatrix(TnonCal), ...
    qE, chfFeatureMatrix(TnonTest), alpha);
ok = ~wcb.uninformative;
s.fracUninformative = mean(~ok);
if any(ok)
    s.lcbUnsafeW = mean(wcb.qLCB(ok) > y(ok));
    s.penaltyW = mean(1 - wcb.qLCB(ok) ./ qE(ok));
else
    s.lcbUnsafeW = NaN; s.penaltyW = NaN;
end
s.nEff = wcb.nEff;
end

function s = labelRow(s, name)
s.split = name;
end

function v = verdictOf(lcbUnsafe, alpha)
if lcbUnsafe <= alpha
    v = "calibrated";
elseif lcbUnsafe <= 2 * alpha
    v = "marginal";
else
    v = "requires local recalibration";
end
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
