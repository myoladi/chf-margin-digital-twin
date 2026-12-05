classdef testDomainOutAudit < matlab.unittest.TestCase
    %TESTDOMAINOUTAUDIT  Structure/sanity tests for the domain-out audit.
    %   Uses synthetic data with a learnable peaking-dependent residual. We
    %   assert the audit's structure (7 splits, finite metrics) and that the
    %   engine beats the base on the in-distribution random reference. We do
    %   NOT assert improvement on every domain-out split (extrapolation may
    %   legitimately degrade -- that is the finding the audit exists to reveal).

    methods (Test)

        function auditStructureAndRandomImprovement(tc)
            [Tu, Tn] = makeData();
            results = runDomainOutAudit(Tu, Tn);

            tc.verifyGreaterThanOrEqual(height(results), 10); tc.verifyEqual(results.Split(1:7), ["random (reference)"; "pressure-low-out"; "pressure-mid-out"; "pressure-high-out"; "peaking-low-out"; "peaking-mid-out"; "peaking-high-out"]);
            tc.verifyTrue(all(ismember(["Split","nTest","BaseMARE","EngineMARE", ...
                "dMARE","BiasRatio","UnsafeRate","BaseRMSE","EngineRMSE"], ...
                string(results.Properties.VariableNames))));
            tc.verifyTrue(all(isfinite(results.EngineMARE)));
            tc.verifyTrue(all(results.nTest > 0));

            ref = results(results.Split == "random (reference)", :);
            tc.verifyGreaterThan(ref.dMARE, 0);   % engine beats base in-distribution
        end

    end
end

function [Tu, Tn] = makeData()
rng(0, "twister");
baseLn = @(D, L, P, G, IH) 13 + 0.5*log10(D) - 0.3*log10(L) ...
    + 0.8*log10(P) + 0.4*log10(G) + 1e-7*IH;
vn = {'Diameter','Length','Pressure','MassFlux','InletEnthalpy','HeatFlux', ...
      'WallPower','WallMesh','axialPosition'};

nu = 120;
Du = 0.005+0.02*rand(nu,1); Lu = 0.5+3*rand(nu,1); Pu = (2+15*rand(nu,1))*1e6;
Gu = 300+8000*rand(nu,1); IHu = 1e6+4e5*rand(nu,1);
Tu = table(Du, Lu, Pu, Gu, IHu, exp(baseLn(Du,Lu,Pu,Gu,IHu)), ...
    repmat({[1 1]}, nu, 1), arrayfun(@(L)[L/2 L/2], Lu, "UniformOutput", false), ...
    arrayfun(@(L)[L/4 3*L/4], Lu, "UniformOutput", false), 'VariableNames', vn);

nn = 150;
Dn = 0.005+0.02*rand(nn,1); Ln = 0.5+3*rand(nn,1); Pn = (2+15*rand(nn,1))*1e6;
Gn = 300+8000*rand(nn,1); IHn = 1e6+4e5*rand(nn,1); d = 0.9*rand(nn,1);
Tn = table(Dn, Ln, Pn, Gn, IHn, exp(baseLn(Dn,Ln,Pn,Gn,IHn) - 0.3*d), ...
    arrayfun(@(dd)[1-dd 1+dd], d, "UniformOutput", false), ...
    arrayfun(@(L)[L/2 L/2], Ln, "UniformOutput", false), ...
    arrayfun(@(L)[L/4 3*L/4], Ln, "UniformOutput", false), 'VariableNames', vn);
end
