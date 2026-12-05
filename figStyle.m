function s = figStyle()
%FIGSTYLE  Shared colors and line settings for the manuscript figures.
%   Consistent encoding across all figures:
%       base     - uniform-equivalent baseline (gray)
%       engine   - profile-aware engine (orange)
%       LCB      - conservative lower bound (blue)
%       unsafe   - unsafe region / CHF threshold (dark red)
s.colBase   = [0.45 0.45 0.45];
s.colEngine = [0.85 0.33 0.10];
s.colLCB    = [0.00 0.45 0.74];
s.colUnsafe = [0.64 0.08 0.18];
s.band      = [0.75 0.75 0.75];
s.font      = 11;
s.lw        = 1.8;
end
