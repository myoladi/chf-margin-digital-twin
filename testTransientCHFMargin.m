classdef testTransientCHFMargin < matlab.unittest.TestCase
    %TESTTRANSIENTCHFMARGIN  Tests for the flux-based transient margin tracker.
    %   A power ramp at fixed P, G, h_in keeps q''_CHF,LCB constant, so the
    %   minimum margin must fall monotonically and localise at the peak-power
    %   node, and the baseline margin must match the constructed value.

    methods (Test)

        function powerRampDropsMarginAtPeak(tc)
            [engine, cal, caseS] = makeTinyEngineAndCase();
            nt = 20; t = linspace(0, 1, nt); o = ones(1, nt);
            sc = struct('name', "power ramp", 't', t, ...
                'Pressure', caseS.P0*o, 'MassFlux', caseS.G0*o, ...
                'InletEnthalpy', caseS.hin0*o, 'qavg', caseS.qavg0*(1 + 0.6*t));

            out = transientCHFMargin(engine, cal, caseS, sc);

            tc.verifySize(out.M, [numel(caseS.WallPower), nt]);
            tc.verifyEqual(out.minM(1), 1.4, "RelTol", 1e-6);     % constructed baseline
            tc.verifyTrue(issorted(out.minM, 'descend'));         % falls as power rises
            tc.verifyTrue(all(out.minM > 0));

            [~, pk] = max(caseS.WallPower);
            tc.verifyEqual(out.minLocationFraction(1), ...
                caseS.axialPosition(pk) / caseS.Length, "RelTol", 1e-9);
        end

        function missingScenarioFieldErrors(tc)
            [engine, cal, caseS] = makeTinyEngineAndCase();
            badScn = struct('name', "x", 't', 0, 'Pressure', caseS.P0, ...
                'MassFlux', caseS.G0, 'InletEnthalpy', caseS.hin0);   % no qavg
            tc.verifyError(@() transientCHFMargin(engine, cal, caseS, badScn), ...
                "transientCHFMargin:missingField");
        end

    end
end

function [engine, cal, caseS] = makeTinyEngineAndCase()
rng(0, "twister");
baseLn = @(D, L, P, G, IH) 13 + 0.5*log10(D) - 0.3*log10(L) ...
    + 0.8*log10(P) + 0.4*log10(G) + 1e-7*IH;
vn = {'Diameter','Length','Pressure','MassFlux','InletEnthalpy','HeatFlux', ...
      'WallPower','WallMesh','axialPosition'};

nu = 40;
Du = 0.005+0.02*rand(nu,1); Lu = 0.5+3*rand(nu,1); Pu = (2+15*rand(nu,1))*1e6;
Gu = 300+8000*rand(nu,1); IHu = 1e6+4e5*rand(nu,1);
Tu = table(Du, Lu, Pu, Gu, IHu, exp(baseLn(Du,Lu,Pu,Gu,IHu)), ...
    repmat({[1 1]}, nu, 1), arrayfun(@(L)[L/2 L/2], Lu, "UniformOutput", false), ...
    arrayfun(@(L)[L/4 3*L/4], Lu, "UniformOutput", false), 'VariableNames', vn);

nn = 40;
Dn = 0.005+0.02*rand(nn,1); Ln = 0.5+3*rand(nn,1); Pn = (2+15*rand(nn,1))*1e6;
Gn = 300+8000*rand(nn,1); IHn = 1e6+4e5*rand(nn,1); d = 0.9*rand(nn,1);
Tn = table(Dn, Ln, Pn, Gn, IHn, exp(baseLn(Dn,Ln,Pn,Gn,IHn) - 0.3*d), ...
    arrayfun(@(dd)[1-dd 1+dd], d, "UniformOutput", false), ...
    arrayfun(@(L)[L/2 L/2], Ln, "UniformOutput", false), ...
    arrayfun(@(L)[L/4 3*L/4], Ln, "UniformOutput", false), 'VariableNames', vn);

% Plain configuration (no correlation anchor, no physics prior): the synthetic
% world has no physical CHF scale, and this test exercises the marcher only.
engine = fitProfileAwareCHFEngine(Tu, Tn(1:30, :), "Anchor", "", "PhysicsPrior", "");
qCal = predictProfileAwareCHFEngine(engine, Tn(31:end, :));
cal = calibrateConservativeCHFBound(qCal, Tn(31:end, :).HeatFlux, 0.1);

L = 2.0; wp = [0.7 1.0 1.3]; wm = [L/3 L/3 L/3]; ap = cumsum(wm) - wm/2;
caseS = struct('Diameter', 0.01, 'Length', L, 'WallPower', wp, ...
    'WallMesh', wm, 'axialPosition', ap, 'P0', 1e7, 'G0', 3000, 'hin0', 1.2e6);

Tb = table(caseS.Diameter, caseS.Length, caseS.P0, caseS.G0, caseS.hin0, ...
    {wp}, {wm}, {ap}, 'VariableNames', vn([1:5 7:9]));
qb = predictProfileAwareCHFEngine(engine, Tb);
bb = conservativeCHFBound(qb, cal);
caseS.qavg0 = bb.qLCB / (1.4 * max(wp));            % baseline min margin = 1.4
end
