function [qCHF, logCHF] = predictProfileAwareCHFEngine(engine, T)
%PREDICTPROFILEAWARECHFENGINE  Predict CHF with the profile-aware residual engine.
%   [QCHF, LOGCHF] = PREDICTPROFILEAWARECHFENGINE(ENGINE, T) evaluates
%       logCHF = ln(q''_base) + r_theta(profile features)
%       qCHF   = exp(logCHF)
%   using the engine from FITPROFILEAWARECHFENGINE. The point prediction QCHF
%   is the input to the conservative lower bound (CALIBRATECONSERVATIVECHFBOUND
%   / CONSERVATIVECHFBOUND) that produces the safety-margin signal.
%
%   See also FITPROFILEAWARECHFENGINE, CONSERVATIVECHFBOUND, CHFTHERMALMARGIN.

arguments
    engine (1,1) struct
    T      table
end

qBase = predictLogLinearCHF(engine.baseModel, T);
if isfield(engine, "profileFeatureFcn"), Xp = engine.profileFeatureFcn(T); else, Xp = profileFeatureMatrix(T); end
rHat = predict(engine.residualModel, Xp);

% Reliability gating: w(x) = exp(-applicabilityScore/gateTau) in [0,1].
% w ~ 1 inside the trained base-feature range; w -> 0 under base-feature
% extrapolation (e.g. low-pressure), so the engine gracefully falls back to
% the validated base. Profile (peaking) extrapolation is NOT gated, since the
% applicability score is computed in the base-feature space only.
if isfield(engine, "residualTrain") && isfield(engine, "gateTau")
    w = exp(-applicabilityScore(T, engine.residualTrain) / engine.gateTau);
    if isfield(engine, "gateSpace") && engine.gateSpace == "both"
        tp = engine.gateTau; if isfield(engine, "profileGateTau"), tp = engine.profileGateTau; end
        w = w .* exp(-profileApplicabilityScore(T, engine.residualTrain) / tp);   % separable profile space gate
    end
else
    w = ones(height(T), 1);
end

prior = zeros(height(T), 1);
if isfield(engine, "physicsPrior") && strlength(string(engine.physicsPrior)) > 0
    col = char(engine.physicsPrior);
    if ~ismember(col, T.Properties.VariableNames)          % physics prior of the query, from the stored local correlation
        if ~isfield(engine, "localModel") || isempty(engine.localModel)
            error("chfEngine:missingPrior", "Query table lacks column %s and the engine has no local model to compute it.", col);
        end
        T = addTongMemoryColumn(T, engine.localModel, false);
    end
    prior = double(T.(col));
end
logCHF = log(qBase) + prior + w .* rHat;
qCHF = exp(logCHF);
end
