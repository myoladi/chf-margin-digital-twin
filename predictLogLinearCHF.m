function qhat = predictLogLinearCHF(model, T)
%PREDICTLOGLINEARCHF  Predict CHF [W/m^2] from a FITLOGLINEARCHF model.
%   QHAT = PREDICTLOGLINEARCHF(MODEL, T) applies the standardization and
%   coefficients in MODEL to the features of T. Because the features are
%   common to both Phase II files, the same uniform-fit model can be applied
%   to non-uniform cases (the "uniform-equivalent" baseline).
%
%   See also FITLOGLINEARCHF, CHFFEATUREMATRIX.

arguments
    model (1,1) struct
    T     table
end

if isfield(model, "blend"), qhat = predictBlendedLogLinearCHF(model, T); return; end
if isfield(model, "anchorFcn"), qhat = predictAnchoredLogLinearCHF(model, T); return; end
if isfield(model, "featureFcn"), X = model.featureFcn(T); else, X = chfFeatureMatrix(T); end
Xs = (X - model.mu) ./ model.sigma;
qhat = exp([ones(size(Xs, 1), 1), Xs] * model.beta);
end
