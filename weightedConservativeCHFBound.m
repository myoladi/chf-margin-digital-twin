function out = weightedConservativeCHFBound(qhatCal, qexpCal, Xcal, qhatTest, Xtest, alpha, opts)
%WEIGHTEDCONSERVATIVECHFBOUND  Conservative CHF lower bound under covariate shift.
%   OUT = WEIGHTEDCONSERVATIVECHFBOUND(QHATCAL, QEXPCAL, XCAL, QHATTEST, XTEST, ALPHA)
%   extends the split conformal lower bound of CALIBRATECONSERVATIVECHFBOUND to
%   a test population whose operating-condition distribution differs from the
%   calibration population (covariate shift). Calibration residuals are
%   reweighted by the likelihood ratio w(x) = p_test(x) / p_cal(x), so the
%   bound is recalibrated for the conditions actually being monitored instead
%   of reverting to the base model. The physical premise is that the CHF
%   response to the operating conditions, p(q''_CHF | x), is unchanged and only
%   the conditions x are redistributed (weighted conformal prediction).
%
%   The likelihood ratio is estimated by a logistic classifier separating
%   calibration from test covariates (both passed through the same feature
%   map, e.g. CHFFEATUREMATRIX), corrected for the class prior and clipped to
%   opts.WeightClip for stability; the classifier uses a Jeffreys-prior (Firth)
%   penalty so that complete separation (no calibration support) yields finite,
%   shrunk log-odds. Precomputed weights can be supplied through
%   opts.WCal / opts.WTest instead.
%
%   For test point j the one-sided lower offset is the ALPHA-quantile of the
%   weighted residual distribution sum_i p_i delta(e_i) + p_(n+1) delta(-Inf),
%   with p_i = w(x_i) / (sum_k w(x_k) + w(x_j)). When p_(n+1) >= ALPHA no
%   finite bound can be certified: the point is flagged uninformative and
%   qLCB = 0, which is the reweighted counterpart of the applicability gate.
%   With unit weights the bound reduces exactly to the split conformal bound.
%
%   OUT fields: qLCB, logLowerOffset (per test point), uninformative (logical),
%   wCal, wTest, nEff (effective calibration size on the test distribution),
%   alpha.
%
%   See also CALIBRATECONSERVATIVECHFBOUND, CONSERVATIVECHFBOUND, APPLICABILITYSCORE.

arguments
    qhatCal  (:,1) double {mustBePositive}
    qexpCal  (:,1) double {mustBePositive}
    Xcal     (:,:) double
    qhatTest (:,1) double {mustBePositive}
    Xtest    (:,:) double
    alpha    (1,1) double {mustBeInRange(alpha, 0, 1, "exclusive")}
    opts.WeightClip (1,2) double = [1e-2, 1e2]
    opts.WCal  (:,1) double = zeros(0,1)
    opts.WTest (:,1) double = zeros(0,1)
end
n = numel(qhatCal);
m = numel(qhatTest);
if numel(qexpCal) ~= n || size(Xcal,1) ~= n || size(Xtest,1) ~= m
    error("weightedConservativeCHFBound:sizeMismatch", ...
        "Inconsistent calibration/test sizes.");
end
e = log(qexpCal) - log(qhatCal);

% Likelihood-ratio weights p_test(x)/p_cal(x).
if isempty(opts.WCal) || isempty(opts.WTest)
    X  = [Xcal; Xtest];
    mu = mean(X, 1); sd = std(X, 0, 1); sd(sd == 0) = 1;
    Z  = (X - mu) ./ sd;
    y  = [zeros(n,1); ones(m,1)];
    ws1 = warning("off", "stats:glmfit:PerfectSeparation");
    ws2 = warning("off", "stats:glmfit:IterationLimit");
    mdl = fitglm(Z, y, "Distribution", "binomial", "Link", "logit", ...
        "LikelihoodPenalty", "jeffreys-prior");   % finite log-odds under complete separation
    warning(ws1); warning(ws2);
    pr  = predict(mdl, Z);
    pr  = min(max(pr, 1e-6), 1 - 1e-6);
    w   = (pr ./ (1 - pr)) * (n / m);                 % prior-corrected odds
    w   = min(max(w, opts.WeightClip(1)), opts.WeightClip(2));
    wCal = w(1:n); wTest = w(n+1:end);
else
    wCal = opts.WCal; wTest = opts.WTest;
end

% Weighted alpha-quantile with the test point's own mass placed at -Inf.
[eS, ord] = sort(e, "ascend");
C = cumsum(wCal(ord));
S = C(end);
logLowerOffset = -inf(m, 1);
uninformative  = false(m, 1);
for j = 1:m
    thr = alpha * (S + wTest(j)) - wTest(j);          % need C_k >= thr
    if thr <= 0
        uninformative(j) = true;                      % p_(n+1) >= alpha
        continue
    end
    k = find(C >= thr, 1, "first");
    if isempty(k), k = n; end
    logLowerOffset(j) = eS(k);
end
qLCB = qhatTest .* exp(logLowerOffset);               % 0 where uninformative
nEff = sum(wCal)^2 / sum(wCal.^2);

out = struct("qLCB", qLCB, "logLowerOffset", logLowerOffset, ...
    "uninformative", uninformative, "wCal", wCal, "wTest", wTest, ...
    "nEff", nEff, "alpha", alpha);
end
