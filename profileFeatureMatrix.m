function X = profileFeatureMatrix(T)
%PROFILEFEATUREMATRIX  Axial-profile feature matrix for the residual learner.
%   X = PROFILEFEATUREMATRIX(T) returns an n-by-3 matrix of axial power-shape
%   features [peakingFactor, axialSkew, nonUniformity] (see
%   CHFAXIALPROFILEFEATURES), one row per CHF case. These are the inputs to
%   the residual term r_theta of the profile-aware conservative CHF engine.
%
%   T must carry the cell columns WallPower, WallMesh and axialPosition
%   (as produced by LOADCHFDATASET).
%
%   See also CHFAXIALPROFILEFEATURES, FITPROFILEAWARECHFENGINE.

arguments
    T table
end

need = ["WallPower", "WallMesh", "axialPosition"];
missing = need(~ismember(need, string(T.Properties.VariableNames)));
if ~isempty(missing)
    error("chfEngine:missingProfile", ...
        "Table is missing profile column(s): %s", strjoin(missing, ", "));
end

n = height(T);
X = zeros(n, 3);
for i = 1:n
    f = chfAxialProfileFeatures(T.WallPower{i}, T.WallMesh{i}, T.axialPosition{i});
    X(i, :) = [f.peakingFactor, f.axialSkew, f.nonUniformity];
end
end
