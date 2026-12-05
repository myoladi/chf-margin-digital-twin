function [X, names] = chfFeatureMatrix(T)
%CHFFEATUREMATRIX  Baseline feature matrix common to uniform and nonuniform data.
%   [X, NAMES] = CHFFEATUREMATRIX(T) builds the feature matrix for the
%   empirical CHF baseline. Only fields present in BOTH the uniform and the
%   non-uniform Phase II files are used (the non-uniform file has no single
%   EquilibriumQuality), so the same model can be applied to both — which is
%   what makes the uniform -> non-uniform degradation comparison meaningful.
%
%   Features: log10(Diameter), log10(Length), log10(Pressure),
%   log10(MassFlux), InletEnthalpy.
%
%   See also FITLOGLINEARCHF, PREDICTLOGLINEARCHF.

arguments
    T table
end

need = ["Diameter", "Length", "Pressure", "MassFlux", "InletEnthalpy"];
missing = need(~ismember(need, string(T.Properties.VariableNames)));
if ~isempty(missing)
    error("chfBaseline:missingVariable", ...
        "Table is missing variable(s): %s", strjoin(missing, ", "));
end

logP = log10(double(T.Pressure));
X = [log10(double(T.Diameter)), log10(double(T.Length)), ...
     logP, logP.^2, log10(double(T.MassFlux)), ...
     double(T.InletEnthalpy)];
names = ["log10_Diameter", "log10_Length", "log10_Pressure", ...
    "log10_Pressure_sq", "log10_MassFlux", "InletEnthalpy"];
end
