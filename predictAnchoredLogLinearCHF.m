function [qhat, w] = predictAnchoredLogLinearCHF(model, T)
%PREDICTANCHOREDLOGLINEARCHF  Predict CHF from a FITANCHOREDLOGLINEARCHF model.
%   [QHAT, W] = PREDICTANCHOREDLOGLINEARCHF(MODEL, T) returns
%       q'' = q''_anchor(x) exp( w(x) c(x) )
%   with the learned correction c(x) attenuated by the applicability weight
%   w(x) = exp(-s(x)/tau) outside the trained feature box (w = 1 inside).
%
%   See also FITANCHOREDLOGLINEARCHF, PREDICTLOGLINEARCHF.
X = model.featureFcn(T);
Xs = (X - model.mu) ./ model.sigma;
c = [ones(size(Xs, 1), 1), Xs] * model.beta;
if model.gateCorrection
    oob = max(max(0, model.boxLo - X), max(0, X - model.boxHi)) ./ model.boxSigma;
    w = exp(-max(oob, [], 2) / model.gateTau);
else
    w = ones(size(c));
end
qa = model.anchorFcn(T);
qhat = qa(:) .* exp(w .* c);
end
