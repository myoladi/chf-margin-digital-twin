function cal = calibrateConservativeCHFBoundGrouped(qhat, qexp, groups, alpha, K, opts)
%CALIBRATECONSERVATIVECHFBOUNDGROUPED  Group-conditional (Mondrian) conformal calibration.
%   CAL = CALIBRATECONSERVATIVECHFBOUNDGROUPED(QHAT, QEXP, GROUPS, ALPHA, K)
%   calibrates a separate conservative lower bound for each of K groups
%   (e.g. pressure bands), so the unsafe-overprediction rate is controlled at
%   ALPHA WITHIN each group rather than only marginally. Groups with fewer than
%   OPTS.MINPERGROUP calibration points fall back to the pooled (global) offset.
%
%   This operationalizes the "local recalibration" that the domain-shift audit
%   shows is required: when band-local calibration data are available, the bound
%   is recalibrated per band.
%
%   See also CONSERVATIVECHFBOUNDGROUPED, CALIBRATECONSERVATIVECHFBOUND.

arguments
    qhat   (:,1) double {mustBePositive}
    qexp   (:,1) double {mustBePositive}
    groups (:,1) double
    alpha  (1,1) double {mustBeInRange(alpha, 0, 1, "exclusive")}
    K      (1,1) double {mustBePositive}
    opts.MinPerGroup (1,1) double = 20
end

cg = calibrateConservativeCHFBound(qhat, qexp, alpha);   % pooled fallback
logLower = repmat(cg.logLowerOffset, 1, K);
logAbs   = repmat(cg.logAbsOffset, 1, K);

for g = 1:K
    m = groups == g;
    if nnz(m) >= opts.MinPerGroup
        c = calibrateConservativeCHFBound(qhat(m), qexp(m), alpha);
        logLower(g) = c.logLowerOffset;
        logAbs(g)   = c.logAbsOffset;
    end
end

cal.logLowerOffset = logLower;
cal.logAbsOffset   = logAbs;
cal.alpha = alpha;
cal.K = K;
cal.globalLowerOffset = cg.logLowerOffset;
end
