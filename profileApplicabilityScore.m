function score = profileApplicabilityScore(Tquery, Ttrain)
%PROFILEAPPLICABILITYSCORE  Box exceedance score in the axial profile descriptor space.
%   SCORE = PROFILEAPPLICABILITYSCORE(TQUERY, TTRAIN) mirrors APPLICABILITYSCORE
%   over the three profile descriptors [peakingFactor, axialSkew, nonUniformity]
%   of PROFILEFEATUREMATRIX: zero inside the trained descriptor box, positive (in
%   training standard deviation units) when a query profile lies outside the
%   sampled profile families. Used to gate the residual so that an unseen
%   profile family falls back to the base (times the physics prior) instead of
%   an extrapolated residual.
%
%   See also APPLICABILITYSCORE, PREDICTPROFILEAWARECHFENGINE.
Xtr = profileFeatureMatrix(Ttrain);
Xq  = profileFeatureMatrix(Tquery);
lo = min(Xtr, [], 1); hi = max(Xtr, [], 1);
sg = std(Xtr, 0, 1); sg(sg == 0) = 1;
oob = max(max(0, lo - Xq), max(0, Xq - hi)) ./ sg;
score = max(oob, [], 2);
end
