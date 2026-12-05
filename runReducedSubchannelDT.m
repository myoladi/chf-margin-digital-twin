function out = runReducedSubchannelDT(geom, bc)
%RUNREDUCEDSUBCHANNELDT  Reduced-order transient subchannel thermal-hydraulics.
%   OUT = RUNREDUCEDSUBCHANNELDT(GEOM, BC) marches the coolant enthalpy and
%   equilibrium quality along a single heated channel for every time step,
%   using a quasi-steady axial energy balance. It is the reduced-order core
%   of the transient digital twin: fast enough for online margin tracking,
%   and it accepts a fully time- and space-varying heat-flux field so that
%   non-uniform axial power (OECD/NEA Phase II) transients can be driven.
%
%   Axial energy balance (no axial conduction or storage, quasi-steady in z):
%       dh/dz = qpp(z,t) * Ph / mdot(t)
%   integrated from the inlet enthalpy hin(t); equilibrium quality:
%       xe(z,t) = (h(z,t) - hf(t)) / hfg(t)
%
%   GEOM struct:
%       z  - axial node positions, ascending column vector [m] (>= 2 nodes)
%       Ph - heated perimeter [m], > 0
%
%   BC struct (time series; t has nt elements, others are scalar or nt-length):
%       t    - time vector [s]
%       mdot - channel mass flow rate [kg/s], > 0
%       hin  - inlet enthalpy [J/kg]
%       qpp  - wall heat-flux field [W/m^2], nz-by-nt
%       hf   - saturated-liquid enthalpy at P(t) [J/kg]
%       hfg  - latent heat at P(t) [J/kg], > 0
%
%   OUT struct:
%       z, t - passthrough grids (column z, row t)
%       h    - enthalpy field      [J/kg], nz-by-nt
%       xe   - equilibrium quality [-],    nz-by-nt
%
%   See also CONSERVATIVECHFBOUND, CHFTHERMALMARGIN, CHFSAFETYMETRICS.

arguments
    geom (1,1) struct
    bc   (1,1) struct
end

mustHaveFields(geom, ["z", "Ph"], "geom");
mustHaveFields(bc, ["t", "mdot", "hin", "qpp", "hf", "hfg"], "bc");

z = geom.z(:);
nz = numel(z);
nt = numel(bc.t);

if nz < 2 || ~issorted(z)
    error("reducedSubchannelDT:badGrid", ...
        "geom.z must be an ascending vector with at least two nodes.");
end
if ~isequal(size(bc.qpp), [nz nt])
    error("reducedSubchannelDT:sizeMismatch", ...
        "bc.qpp must be nz-by-nt = %d-by-%d.", nz, nt);
end

% Row vectors broadcast across the nz axial nodes.
mdot = toRow(bc.mdot, nt, "mdot");
hin  = toRow(bc.hin,  nt, "hin");
hf   = toRow(bc.hf,   nt, "hf");
hfg  = toRow(bc.hfg,  nt, "hfg");

if any(mdot <= 0)
    error("reducedSubchannelDT:badInput", "bc.mdot must be positive.");
end
if any(hfg <= 0)
    error("reducedSubchannelDT:badInput", "bc.hfg must be positive.");
end

% Quasi-steady axial integration of the energy balance, per time step.
dhdz = bc.qpp .* (geom.Ph ./ mdot);   % nz-by-nt
h  = hin + cumtrapz(z, dhdz, 1);
xe = (h - hf) ./ hfg;

out = struct("z", z, "t", bc.t(:).', "h", h, "xe", xe);
end

function r = toRow(x, nt, name)
%TOROW  Expand a scalar or nt-length vector to a 1-by-nt row.
if isscalar(x)
    r = repmat(x, 1, nt);
elseif numel(x) == nt
    r = reshape(x, 1, nt);
else
    error("reducedSubchannelDT:sizeMismatch", ...
        "bc.%s must be scalar or have nt = %d elements.", name, nt);
end
end

function mustHaveFields(s, requiredFields, name)
%MUSTHAVEFIELDS  Error if struct S is missing any of REQUIREDFIELDS.
missingFields = requiredFields(~isfield(s, requiredFields));
if ~isempty(missingFields)
    error("reducedSubchannelDT:missingField", ...
        "%s is missing required field(s): %s", name, strjoin(missingFields, ", "));
end
end
