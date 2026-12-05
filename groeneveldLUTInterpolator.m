function chf = groeneveldLUTInterpolator(P, G, x, lut, opts)
%GROENEVELDLUTINTERPOLATOR  Trilinear interpolation over a CHF look-up table.
%   CHF = GROENEVELDLUTINTERPOLATOR(P, G, x, LUT) interpolates a CHF look-up
%   table (e.g. the 2006 Groeneveld LUT) at pressure P, mass flux G and
%   equilibrium quality x. This is the plug-and-play interpolation machine;
%   the actual normalized LUT array is supplied later as data.
%
%   LUT struct:
%       P   - pressure breakpoints   (ascending vector)
%       G   - mass-flux breakpoints  (ascending vector)
%       x   - quality breakpoints    (ascending vector)
%       CHF - values, size [numel(P) numel(G) numel(x)]
%
%   Name-value:
%       Extrapolation - "nearest" (default) or "none" (NaN outside the grid)
%
%   NOTE: diameter and bundle correction factors (K1..K8) are intentionally
%   NOT applied here. Their coefficients must be verified against the primary
%   source before use and will be added as a separate, audited step.
%
%   See also GRIDDEDINTERPOLANT.

arguments
    P   double
    G   double
    x   double
    lut (1,1) struct
    opts.Extrapolation (1,1) string ...
        {mustBeMember(opts.Extrapolation, ["nearest", "none"])} = "nearest"
end

req = ["P", "G", "x", "CHF"];
missing = req(~isfield(lut, req));
if ~isempty(missing)
    error("chfLUT:invalidTable", "lut is missing field(s): %s", strjoin(missing, ", "));
end
expectedSize = [numel(lut.P), numel(lut.G), numel(lut.x)];
if ~isequal(size(lut.CHF), expectedSize)
    error("chfLUT:sizeMismatch", ...
        "lut.CHF must be size [%d %d %d].", expectedSize(1), expectedSize(2), expectedSize(3));
end

F = griddedInterpolant({lut.P, lut.G, lut.x}, lut.CHF, "linear", char(opts.Extrapolation));
chf = F(P, G, x);
end
