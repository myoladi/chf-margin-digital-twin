function bound = conservativeCHFBoundGrouped(qhat, groups, cal)
%CONSERVATIVECHFBOUNDGROUPED  Apply a group-conditional conservative CHF bound.
%   BOUND = CONSERVATIVECHFBOUNDGROUPED(QHAT, GROUPS, CAL) applies the per-group
%   offsets from CALIBRATECONSERVATIVECHFBOUNDGROUPED: each query uses the lower
%   bound calibrated for its own group (e.g. pressure band).
%
%   See also CALIBRATECONSERVATIVECHFBOUNDGROUPED, CONSERVATIVECHFBOUND.

arguments
    qhat   double {mustBePositive}
    groups (:,1) double
    cal    (1,1) struct
end

g = groups(:);
qh = qhat(:);
offL = cal.logLowerOffset(g);
offA = cal.logAbsOffset(g);

bound.qLCB = qh .* exp(offL(:));
bound.qL   = qh .* exp(-offA(:));
bound.qU   = qh .* exp( offA(:));
end
