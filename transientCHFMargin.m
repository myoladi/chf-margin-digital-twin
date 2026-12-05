function out = transientCHFMargin(engine, cal, caseS, scenario)
%TRANSIENTCHFMARGIN  Flux-based transient CHF safety-margin tracking.
%   OUT = TRANSIENTCHFMARGIN(ENGINE, CAL, CASES, SCENARIO) tracks the online
%   conservative thermal margin along a heated channel through a transient,
%   using the profile-aware conservative CHF engine.
%
%   Locked margin definition (q''_CHF over q''_wall):
%       M_LCB(z,t) = q''_CHF,LCB(t) / q''_wall(z,t)
%       M_LCB > 1  safe margin
%       M_LCB = 1  CHF threshold
%       M_LCB < 1  unsafe (boiling-crisis condition)
%   where q''_wall(z,t) = q''_avg(t) * f_z(z), f_z = CASES.WallPower (the
%   normalized axial shape), and q''_CHF,LCB(t) is the conservative lower
%   bound from the engine at the instantaneous (P,G,h_in).
%
%   IMPORTANT SCOPE: this is a FLUX-BASED transient demonstrator. It is NOT a
%   full local-quality subchannel validation: the CHF bound uses bulk + axial
%   profile features, not a steam-property-resolved local x_e(z,t). The
%   quality-coupled margin is a planned extension (needs validated saturated-
%   water properties).
%
%   CASES struct: Diameter, Length [m]; WallPower, WallMesh, axialPosition
%       (row vectors, as in LOADCHFDATASET).
%   SCENARIO struct (each a 1-by-nt time series): t, Pressure [Pa],
%       MassFlux [kg/m^2 s], InletEnthalpy [J/kg], qavg [W/m^2]; plus name.
%       Optional ThermalTimeConstant tau [s] (default 0): the surface heat flux
%       then lags the power-driven flux by a first-order fuel/clad response,
%       tau dq''_s/dt = q''_gen - q''_s, and t must be in seconds.
%
%   OUT: name, t, qLCB(1xnt), qavg(1xnt), M(nz x nt), minM(1xnt),
%        minLocationFraction(1xnt) = z/L of the minimum-margin node.
%
%   See also FITPROFILEAWARECHFENGINE, CONSERVATIVECHFBOUND, CHFTHERMALMARGIN.

arguments
    engine   (1,1) struct
    cal      (1,1) struct
    caseS    (1,1) struct
    scenario (1,1) struct
end

reqCase = ["Diameter", "Length", "WallPower", "WallMesh", "axialPosition"];
reqScn  = ["t", "Pressure", "MassFlux", "InletEnthalpy", "qavg"];
mustHaveFields(caseS, reqCase, "caseS");
mustHaveFields(scenario, reqScn, "scenario");

nt = numel(scenario.t);
wp = caseS.WallPower(:);                          % nz-by-1 axial shape f_z

% Feature table: fixed geometry/profile, time-varying operating conditions.
T = table();
T.Diameter      = repmat(caseS.Diameter, nt, 1);
T.Length        = repmat(caseS.Length, nt, 1);
T.Pressure      = scenario.Pressure(:);
T.MassFlux      = scenario.MassFlux(:);
T.InletEnthalpy = scenario.InletEnthalpy(:);
T.WallPower     = repmat({caseS.WallPower}, nt, 1);
T.WallMesh      = repmat({caseS.WallMesh}, nt, 1);
T.axialPosition = repmat({caseS.axialPosition}, nt, 1);

qCHF = predictProfileAwareCHFEngine(engine, T);   % nt-by-1 (avg critical flux)
bnd = conservativeCHFBound(qCHF, cal);
qLCB = bnd.qLCB(:).';                             % 1-by-nt

% Optional fuel/clad thermal inertia: first-order lag between the generated
% (power-driven) flux and the surface flux, integrated exactly for a
% piecewise-linear q''_gen on the scenario time grid. tau = 0 reproduces the
% instantaneous flux-based demonstrator.
tau = 0;
if isfield(scenario, "ThermalTimeConstant"), tau = scenario.ThermalTimeConstant; end
qGen = scenario.qavg(:).';
qSurf = qGen;
if tau > 0
    tt = scenario.t(:).';
    for k = 2:nt
        dt = tt(k) - tt(k-1);
        slope = (qGen(k) - qGen(k-1)) / dt;
        qSurf(k) = qGen(k) - slope*tau + (qSurf(k-1) - qGen(k-1) + slope*tau) * exp(-dt/tau);
    end
end
qWall = wp * qSurf;                               % nz-by-nt = f_z(z) * q''_s(t)
M = chfThermalMargin(qLCB, qWall);                % locked definition, nz-by-nt

[minM, zIdx] = min(M, [], 1);

out.name = scenario.name;
out.t = scenario.t(:).';
out.qLCB = qLCB;
out.qavg = scenario.qavg(:).';
out.qSurface = qSurf;
out.ThermalTimeConstant = tau;
out.M = M;
out.minM = minM;
out.minLocationFraction = caseS.axialPosition(zIdx) / caseS.Length;
end

function mustHaveFields(s, fields, name)
missing = fields(~isfield(s, fields));
if ~isempty(missing)
    error("transientCHFMargin:missingField", ...
        "%s is missing field(s): %s", name, strjoin(missing, ", "));
end
end
