function card = chfDatasetCard(T, vars)
%CHFDATASETCARD  Min/median/max summary for a loaded CHF dataset table.
%   CARD = CHFDATASETCARD(T) returns a table of min/median/max for the key
%   numeric variables plus the case count (in CARD.Properties.Description),
%   for verifying a loaded CHF dataset against published ranges.
%
%   CARD = CHFDATASETCARD(T, VARS) summarises the named variables instead.
%
%   See also LOADCHFDATASET.

arguments
    T table
    vars (1,:) string = ["Diameter","Length","Pressure","MassFlux", ...
        "EquilibriumQuality","InletEnthalpy","HeatFlux","nNodes"]
end

vars = vars(ismember(vars, string(T.Properties.VariableNames)));
n = numel(vars);
[mn, md, mx] = deal(zeros(n, 1));
for i = 1:n
    x = double(T.(char(vars(i))));
    mn(i) = min(x);
    md(i) = median(x);
    mx(i) = max(x);
end

card = table(vars(:), mn, md, mx, ...
    'VariableNames', {'Variable', 'Min', 'Median', 'Max'});
card.Properties.Description = sprintf("%d cases", height(T));
end
