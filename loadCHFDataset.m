function T = loadCHFDataset(xmlPath)
%LOADCHFDATASET  Load an OECD/NEA (Zenodo) CHF benchmark XML file into a table.
%   T = LOADCHFDATASET(XMLPATH) reads a Phase II CHF dataset file
%   (uniform.xml or nonuniform.xml, doi:10.5281/zenodo.15691382) into a
%   MATLAB table with one row per CHF test case.
%
%   Each <dataset> element becomes a row. Scalar fields become table
%   variables; the variable-length axial arrays are stored as cell columns:
%       WallPower - normalized local power q''(z)/q''_avg at each node
%       WallMesh  - axial node length dz [m] at each node
%   Derived columns:
%       nNodes        - number of axial nodes (3..40 in the source data)
%       axialPosition - cell of node-centre positions z [m] from cumsum(WallMesh)
%
%   Units (as stored in the source files): Diameter, Length [m]; Pressure
%   [Pa]; MassFlux [kg/(m^2 s)]; MassFlow [kg/s]; Power [W]; InletEnthalpy
%   [J/kg]; HeatFlux [W/m^2] (the average critical heat flux of the test;
%   the local critical flux field is HeatFlux .* WallPower).
%
%   See also READSTRUCT, CHFDATASETCARD, RUNREDUCEDSUBCHANNELDT.

arguments
    xmlPath (1,1) string {mustBeFile}
end

s = readstruct(xmlPath);
if ~isfield(s, "dataset")
    error("loadCHFDataset:noDatasets", ...
        "%s does not contain any <dataset> elements.", xmlPath);
end
ds = s.dataset;
ds = ds(:);   % force column so all table variables line up

scalarVars = ["TestID","Diameter","Perimeter","Area","Length","Pressure", ...
    "Power","MassFlux","MassFlow","EquilibriumQuality","InletTemperature", ...
    "InletEnthalpy","HeatFlux"];
stringVars = ["Fluid","Source"];

% Uniform and non-uniform files differ slightly in which fields they carry,
% so only extract fields that are present and scalar in every case.
candidateVars = [scalarVars, stringVars];
candidateVars = candidateVars(isfield(ds, candidateVars));

T = table();
for v = candidateVars
    if all(arrayfun(@(d) isscalar(d.(char(v))), ds))
        T.(char(v)) = [ds.(char(v))].';
    end
end

% Variable-length axial arrays stored as one row vector per case.
T.WallPower = arrayfun(@(d) double(d.WallPower(:).'), ds, "UniformOutput", false);
T.WallMesh  = arrayfun(@(d) double(d.WallMesh(:).'),  ds, "UniformOutput", false);
T.nNodes    = cellfun(@numel, T.WallPower);
T.axialPosition = cellfun(@meshToCenters, T.WallMesh, "UniformOutput", false);
end

function zc = meshToCenters(dz)
%MESHTOCENTERS  Node-centre positions [m] from per-node axial lengths dz.
zFace = [0, cumsum(dz)];
zc = zFace(1:end-1) + dz / 2;
end
