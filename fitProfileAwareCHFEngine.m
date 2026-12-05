function engine = fitProfileAwareCHFEngine(Tuniform, Tnonuniform, opts)
%FITPROFILEAWARECHFENGINE  Fit the profile-aware residual CHF engine.
%   ENGINE = FITPROFILEAWARECHFENGINE(TUNIFORM, TNONUNIFORM) trains the main
%   contribution model:
%
%       ln(q''_CHF) = ln(q''_base(D,L,P,G,h_in)) + r_theta(profile)
%
%   The base q''_base is, by default, the blended base of FITBLENDEDLOGLINEARCHF:
%   the uniform empirical log-linear fit inside its training support and the
%   Katto and Ohno anchored correlation outside it (opts.Anchor = "katto",
%   opts.AnchorMode = "blend"; opts.Anchor = "" restores the plain log-linear
%   base of FITLOGLINEARCHF). The residual r_theta is a Gaussian-process
%   regression (fitrgp) of the log-space residual ln(q''_meas/q''_base) minus a
%   physics prior on the axial profile features [peakingFactor, axialSkew,
%   nonUniformity], learned from the non-uniform training data (where the
%   profile actually varies). The default prior dM (opts.PhysicsPrior) is the
%   mean of the Tong memory correction dF and the full classical shape
%   correction dS of ADDTONGMEMORYCOLUMN, computed here from the uniform data
%   when the tables do not carry the columns (the engine stores the local
%   correlation, so PREDICTPROFILEAWARECHFENGINE can compute them for queries).
%   The residual is gated in the base feature space and, with opts.GateSpace =
%   "both" (default), separately in the profile space (opts.ProfileGateTau).
%
%   ENGINE is a struct with fields baseModel, residualModel, profileFeatureNames,
%   residualTrain, localModel and the gating / prior settings.
%
%   See also PREDICTPROFILEAWARECHFENGINE, FITLOGLINEARCHF, PROFILEFEATUREMATRIX,
%   CALIBRATECONSERVATIVECHFBOUND.

arguments
    Tuniform    table
    Tnonuniform table
    opts.GateTau (1,1) double {mustBePositive} = 2
    opts.FeatureFcn (1,1) function_handle = @chfFeatureMatrix
    opts.ProfileFeatureFcn (1,1) function_handle = @profileFeatureMatrix
    opts.Anchor (1,1) string = "katto"
    opts.PhysicsPrior (1,1) string = "dM"
    opts.AnchorMode (1,1) string {mustBeMember(opts.AnchorMode, ["replace", "blend"])} = "blend"
    opts.GateSpace (1,1) string {mustBeMember(opts.GateSpace, ["base", "both"])} = "both"
    opts.ProfileGateTau (1,1) double {mustBePositive} = 0.5
end

% Physics prior columns (dF, dS, dM): computed from the uniform data of THIS fit
% when absent, so that grouped audits stay leakage free without extra bookkeeping.
localModel = [];
if strlength(opts.PhysicsPrior) > 0
    localModel = fitLocalCHF(Tuniform);
    priorCols = ["dF", "dS", "dM"];
    if ~all(ismember(priorCols, Tnonuniform.Properties.VariableNames))
        Tnonuniform = addTongMemoryColumn(Tnonuniform, localModel, false);
    end
    if ~all(ismember(priorCols, Tuniform.Properties.VariableNames))
        Tuniform = addTongMemoryColumn(Tuniform, localModel, true);
    end
end

if strlength(opts.Anchor) > 0
    if opts.AnchorMode == "blend"
        baseModel = fitBlendedLogLinearCHF(Tuniform, anchorHandle(opts.Anchor), "FeatureFcn", opts.FeatureFcn);
    else
        baseModel = fitAnchoredLogLinearCHF(Tuniform, anchorHandle(opts.Anchor), "FeatureFcn", opts.FeatureFcn);
    end
else
    baseModel = fitLogLinearCHF(Tuniform, "FeatureFcn", opts.FeatureFcn);
end

% Anchor the residual with the uniform data (peaking = 1, residual ~ 0): the base
% IS the uniform fit, so r -> 0 as peaking -> 1. Anchoring fixes the low-peaking
% extrapolation that otherwise over-corrects (engine worse than base).
cols = {'Diameter','Length','Pressure','MassFlux','InletEnthalpy','HeatFlux', ...
        'WallPower','WallMesh','axialPosition'};
extra = intersect({'dF', 'dS', 'dM'}, intersect(Tuniform.Properties.VariableNames, Tnonuniform.Properties.VariableNames));
cols = [cols, extra(:)'];                                  % physics prior / descriptor columns
Rtr = [Tuniform(:, cols); Tnonuniform(:, cols)];
qBase = predictLogLinearCHF(baseModel, Rtr);
r = log(double(Rtr.HeatFlux)) - log(qBase);
if strlength(opts.PhysicsPrior) > 0, r = r - double(Rtr.(char(opts.PhysicsPrior))); end   % learn the remainder after the physics prior
Xp = opts.ProfileFeatureFcn(Rtr);

% Linear basis: the GP mean extrapolates a linear trend (not a constant) outside
% the training peaking range instead of reverting to the prior mean.
residualModel = fitrgp(Xp, r, ...
    "BasisFunction", "linear", ...
    "KernelFunction", "squaredexponential", ...
    "Standardize", true);

% Store the residual training set + gating scale for reliability gating
% (down-weight the residual where a query extrapolates beyond the trained
% base-feature range; see PREDICTPROFILEAWARECHFENGINE).
engine = struct( ...
    "baseModel", baseModel, ...
    "residualModel", residualModel, ...
    "profileFeatureNames", ["peakingFactor", "axialSkew", "nonUniformity"], ...
    "residualTrain", Rtr, ...
    "gateTau", opts.GateTau, ...
    "profileFeatureFcn", opts.ProfileFeatureFcn, ...
    "physicsPrior", opts.PhysicsPrior, "gateSpace", opts.GateSpace, "profileGateTau", opts.ProfileGateTau, ...
    "localModel", localModel);
end

function h = anchorHandle(name)
switch lower(name)
    case "katto",   h = @(T) kattoOhnoCHF(T.Diameter, T.Length, T.MassFlux, T.Pressure, T.InletEnthalpy);
    case "bowring", h = @(T) bowringCHF(T.Diameter, T.Length, T.MassFlux, T.Pressure, T.InletEnthalpy);
    case "cise",    h = @(T) ciseCHF(T.Diameter, T.Length, T.MassFlux, T.Pressure, T.InletEnthalpy);
    otherwise, error("fitProfileAwareCHFEngine:anchor", "Unknown anchor %s", name);
end
end
