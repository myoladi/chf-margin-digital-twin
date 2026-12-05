function feat = chfAxialProfileFeatures(wallPower, wallMesh, zCenter)
%CHFAXIALPROFILEFEATURES  Descriptors of a non-uniform axial power profile.
%   FEAT = CHFAXIALPROFILEFEATURES(WALLPOWER, WALLMESH, ZCENTER) summarises an
%   axial power shape q''(z)/q''_avg for the profile-aware baseline audit:
%   how peaked it is, how non-uniform, and where the power is concentrated.
%
%   Inputs (equal-length rows):
%       wallPower - normalized local power q''(z)/q''_avg
%       wallMesh  - axial node lengths dz [m], > 0
%       zCenter   - node-centre positions z [m]
%
%   FEAT fields:
%       peakingFactor - max(wallPower)/meanPower (local-to-average peak)
%       nonUniformity - mesh-weighted coefficient of variation of wallPower
%       axialSkew     - power centroid / heated length
%                       (0 inlet .. 1 outlet; 0.5 symmetric)
%       meanPower     - mesh-weighted mean of wallPower (~1 if normalized)
%
%   See also LOADCHFDATASET, RUNREDUCEDSUBCHANNELDT.

arguments
    wallPower (1,:) double
    wallMesh  (1,:) double {mustBePositive}
    zCenter   (1,:) double
end

if ~isequal(numel(wallPower), numel(wallMesh), numel(zCenter))
    error("chfProfile:sizeMismatch", ...
        "wallPower, wallMesh and zCenter must have the same length.");
end

L = sum(wallMesh);
w = wallMesh / L;                         % length weights
meanPower = sum(wallPower .* w);
powerWeight = wallPower .* wallMesh;

feat.peakingFactor = max(wallPower) / meanPower;
feat.nonUniformity = sqrt(sum(w .* (wallPower - meanPower).^2)) / meanPower;
feat.axialSkew     = sum(zCenter .* powerWeight) / sum(powerWeight) / L;
feat.meanPower     = meanPower;
end
