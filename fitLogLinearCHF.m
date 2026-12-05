function model = fitLogLinearCHF(T, opts)
%FITLOGLINEARCHF  Fit a transparent log-linear empirical CHF baseline.
%   MODEL = FITLOGLINEARCHF(T) fits ln(CHF) as an ordinary least-squares
%   linear function of standardized features (see CHFFEATUREMATRIX). This is
%   the "simple regression / uniform-only empirical" reference baseline: it
%   shows the error floor that any physics-informed or ML model must beat.
%
%   MODEL is a struct with fields beta, mu, sigma, featureNames.
%
%   See also PREDICTLOGLINEARCHF, CHFFEATUREMATRIX, CHFERRORMETRICS.

arguments
    T table
    opts.FeatureFcn (1,1) function_handle = @chfFeatureMatrix
end

[X, names] = opts.FeatureFcn(T);
y = log(double(T.HeatFlux));

mu = mean(X, 1);
sigma = std(X, 0, 1);
sigma(sigma == 0) = 1;
Xs = (X - mu) ./ sigma;

A = [ones(size(Xs, 1), 1), Xs];
beta = A \ y;

model = struct("beta", beta, "mu", mu, "sigma", sigma, "featureNames", names, ...
               "featureFcn", opts.FeatureFcn);
end
