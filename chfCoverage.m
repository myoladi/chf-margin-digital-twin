function cov = chfCoverage(T, box)
%CHFCOVERAGE  Fraction of a CHF dataset inside a validity box.
%   COV = CHFCOVERAGE(T, BOX) reports how much of table T falls within the
%   applicability ranges of a correlation. This is the key gate for choosing
%   a base model: a correlation with low error but low coverage cannot serve
%   as the main engine.
%
%   BOX is a struct mapping variable name -> [lo hi] (same units as T).
%
%   Output struct COV:
%       fractionAll - coverage_corr = N_valid / N_total (all constraints met)
%       nValid      - number of in-range cases
%       nTotal      - total cases
%       perVariable - struct of per-variable in-range fractions (which bites)
%       inMask      - logical column, true where all constraints are met
%
%   See also CHFERRORMETRICS.

arguments
    T   table
    box (1,1) struct
end

vars = string(fieldnames(box));
inAll = true(height(T), 1);
perVariable = struct();

for i = 1:numel(vars)
    v = char(vars(i));
    if ~ismember(v, T.Properties.VariableNames)
        error("chfCoverage:missingVariable", "Table has no variable '%s'.", v);
    end
    r = box.(v);
    if numel(r) ~= 2
        error("chfCoverage:badRange", "box.%s must be a [lo hi] pair.", v);
    end
    x = double(T.(v));
    inV = x >= r(1) & x <= r(2);
    perVariable.(v) = mean(inV);
    inAll = inAll & inV;
end

cov.fractionAll = mean(inAll);
cov.nValid      = sum(inAll);
cov.nTotal      = height(T);
cov.perVariable = perVariable;
cov.inMask      = inAll;
end
