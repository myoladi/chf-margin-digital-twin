function [qhat, w] = predictBlendedLogLinearCHF(model, T)
%PREDICTBLENDEDLOGLINEARCHF  Predict CHF from a FITBLENDEDLOGLINEARCHF model.
%   [QHAT, W] = PREDICTBLENDEDLOGLINEARCHF(MODEL, T) returns the log space
%   blend of the empirical and the correlation anchored bases with the
%   support weight W (1 inside the trained envelope, decaying outside).
%
%   See also FITBLENDEDLOGLINEARCHF, PREDICTLOGLINEARCHF.
X = model.featureFcn(T);
oob = max(max(0, model.boxLo - X), max(0, X - model.boxHi)) ./ model.boxSigma;
w = exp(-max(oob, [], 2) / model.gateTau);
qLL = predictLogLinearCHF(model.ll, T);
qA  = predictAnchoredLogLinearCHF(model.an, T);
lA = log(qA(:)); lL = log(qLL(:));
bad = ~isfinite(lA);                       % anchor undefined (e.g. two phase inlet): empirical base only
lA(bad) = lL(bad);
qhat = exp(w .* lL + (1 - w) .* lA);
end
