classdef testHeadroomAndShift < matlab.unittest.TestCase
    %TESTHEADROOMANDSHIFT  Tests for the headroom proxy and conformal-shift audit.

    methods (Test)

        function headroomArithmetic(tc)
            tc.verifyEqual(operationalHeadroom(1.4, 1.0), 0.4, "RelTol", 1e-12);
            tc.verifyEqual(operationalHeadroom(1.0, 1.0), 0, "AbsTol", 1e-12);
            tc.verifyEqual(operationalHeadroom([1.4; 1.0; 0.8], 1.0), ...
                [0.4; 0; -0.2], "RelTol", 1e-12);
            tc.verifyError(@() operationalHeadroom(1.0, 0), ...
                "MATLAB:validators:mustBePositive");
        end

        function conformalShiftStructure(tc)
            [Tu, Tn] = makeData();
            R = runConformalShiftAudit(Tu, Tn, 0.1);

            tc.verifyGreaterThanOrEqual(height(R), 10); tc.verifyEqual(R.Split(1:7), ["random (reference)"; "pressure-low-out"; "pressure-mid-out"; "pressure-high-out"; "peaking-low-out"; "peaking-mid-out"; "peaking-high-out"]);
            tc.verifyTrue(all(ismember(["Split","PointUnsafe","LCBUnsafe","Alpha", ...
                "PICP","MeanLCBpenalty","Verdict"], string(R.Properties.VariableNames))));
            tc.verifyTrue(all(R.LCBUnsafe >= 0 & R.LCBUnsafe <= 1));
            % The LCB sits below the point prediction, so it can only reduce the
            % unsafe-overprediction rate relative to the point engine.
            tc.verifyTrue(all(R.LCBUnsafe <= R.PointUnsafe + 1e-9));
            tc.verifyTrue(all(ismember(R.Verdict, ...
                ["calibrated"; "marginal"; "requires local recalibration"])));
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
