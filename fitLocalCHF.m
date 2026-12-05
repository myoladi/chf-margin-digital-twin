function model = fitLocalCHF(Tuniform, opts)
%FITLOCALCHF  Local-conditions log-linear CHF correlation fitted on uniform data.
%   MODEL = FITLOCALCHF(TUNIFORM) fits ln(q''_CHF) as an ordinary least-squares
%   function of the LOCAL conditions at the crisis location of uniformly heated
%   tubes: log10 D, log10 P, (log10 P)^2, log10 G, x_e and x_e^2, where x_e is
%   the exit equilibrium quality (EquilibriumQuality column). It is the
%   local-conditions counterpart of FITLOGLINEARCHF (which uses the inlet
%   enthalpy) and is the uniform-heating predictor required by the classical
%   F-factor method (TONGFFACTORCHF): the same regression family as the base
%   model, but driven by the local quality that the F-factor march supplies.
%
%   MODEL fields: beta, mu, sigma, featureNames, and predict, a function
%   handle q = MODEL.predict(D, P, G, x) [W/m^2] accepting scalar or vector
%   inputs (scalars are expanded to the common length).
%
%   See also FITLOGLINEARCHF, TONGFFACTORCHF, BIASICHF.
arguments
    Tuniform table
    opts.QualityClip (1,2) double = [-0.5, 0.95]
end
D = double(Tuniform.Diameter); P = double(Tuniform.Pressure);
G = double(Tuniform.MassFlux);
if ismember("EquilibriumQuality", string(Tuniform.Properties.VariableNames))
    x = double(Tuniform.EquilibriumQuality);
else                                                      % exit equilibrium quality from the heat balance of the uniform tube
    s = iapwsSat(P);
    hOut = double(Tuniform.InletEnthalpy) + 4 * double(Tuniform.HeatFlux) .* double(Tuniform.Length) ./ (G .* D);
    x = (hOut - s.h_f) ./ s.h_fg;
end
clip = opts.QualityClip;
x = min(max(x, clip(1)), clip(2));
X = localFeatures(D, P, G, x);
y = log(double(Tuniform.HeatFlux));
mu = mean(X, 1); sigma = std(X, 0, 1); sigma(sigma == 0) = 1;
A = [ones(size(X, 1), 1), (X - mu) ./ sigma];
beta = A \ y;
names = ["log10_Diameter", "log10_Pressure", "log10_Pressure_sq", ...
         "log10_MassFlux", "quality", "quality_sq"];
model = struct("beta", beta, "mu", mu, "sigma", sigma, "featureNames", names);
model.predict = @predictLocal;

    function q = predictLocal(Dq, Pq, Gq, xq)
        [Dq, Pq, Gq, xq] = expandInputs(Dq, Pq, Gq, xq);
        xq = min(max(xq, clip(1)), clip(2));
        Xq = localFeatures(Dq, Pq, Gq, xq);
        q = exp([ones(size(Xq, 1), 1), (Xq - mu) ./ sigma] * beta);
    end
end

function X = localFeatures(D, P, G, x)
lp = log10(P);
X = [log10(D), lp, lp.^2, log10(G), x, x.^2];
end

function varargout = expandInputs(varargin)
n = max(cellfun(@numel, varargin));
varargout = cell(size(varargin));
for i = 1:nargin
    v = varargin{i}(:);
    if numel(v) == 1, v = repmat(v, n, 1); end
    varargout{i} = v;
end
end
