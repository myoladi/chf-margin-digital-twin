classdef testTongFFactor < matlab.unittest.TestCase
    %TESTTONGFFACTOR  Heat-balance quality, Tong F-factor and the F-factor CHF march.

    methods (Test)

        function uniformShapeGivesUnitF(tc)
            wp = ones(20,1); dz = 0.1*ones(20,1);
            x = linspace(-0.2, 0.3, 20).';
            F = tongFFactor(wp, dz, x, 2000);
            tc.verifyEqual(F, ones(20,1), "AbsTol", 1e-10);
        end

        function shapeSignsAreRight(tc)
            z = linspace(0.05, 1.95, 20).'; dz = 0.1*ones(20,1);
            inlet  = 1 + 0.6*cos(pi*z/2);  inlet = inlet / mean(inlet);   % inlet-peaked
            outlet = flipud(inlet);                                        % outlet-peaked
            x = linspace(0, 0.2, 20).';
            Fi = tongFFactor(inlet,  dz, x, 2000);
            Fo = tongFFactor(outlet, dz, x, 2000);
            tc.verifyGreaterThan(Fi(end), 1);   % higher upstream flux: penalty at the outlet
            tc.verifyLessThan(Fo(end), 1);      % lower upstream flux: relief at the outlet
        end

        function decayConstantMatchesTong(tc)
            % G = 1e6 lb/(h ft^2) = 1356.2 kg/(m^2 s), x = 0  ->  C = 0.44 1/in
            [~, C] = tongFFactor(ones(3,1), 0.1*ones(3,1), zeros(3,1), 1356.2);
            tc.verifyEqual(C(1), 0.44 * 39.3701, "RelTol", 1e-2);
        end

        function heatBalanceMatchesUniformExitQuality(tc)
            Tu = loadUniform();
            n = height(Tu); xhb = zeros(n,1);
            for i = 1:n
                xe = heatBalanceQuality(Tu.Pressure(i), Tu.MassFlux(i), Tu.Diameter(i), ...
                    Tu.InletEnthalpy(i), Tu.HeatFlux(i), Tu.WallPower{i}, Tu.WallMesh{i});
                xhb(i) = xe(end);
            end
            d = xhb - double(Tu.EquilibriumQuality);
            tc.verifyLessThan(median(abs(d)), 0.01);   % heat balance reproduces the reported exit quality
            tc.verifyLessThan(mean(abs(d)), 0.02);
        end

        function marchIsSelfConsistentForUniformTube(tc)
            Tu = loadUniform();
            c = struct("Diameter", Tu.Diameter(1), "Length", Tu.Length(1), ...
                "Pressure", Tu.Pressure(1), "MassFlux", Tu.MassFlux(1), ...
                "InletEnthalpy", Tu.InletEnthalpy(1), "HeatFlux", Tu.HeatFlux(1), ...
                "WallPower", Tu.WallPower{1}, "WallMesh", Tu.WallMesh{1});
            qB = @(D,P,G,x) biasiCHF(D, G, P, x);
            out = tongFFactorCHF(c, qB, "UseF", false);
            xe = heatBalanceQuality(c.Pressure, c.MassFlux, c.Diameter, c.InletEnthalpy, ...
                out.qCHF, c.WallPower, c.WallMesh);
            tc.verifyEqual(qB(c.Diameter, c.Pressure, c.MassFlux, min(xe(end), 0.95)) / out.qCHF, ...
                1, "RelTol", 2e-3);
            tc.verifyTrue(out.converged);
        end
    end
end

function Tu = loadUniform()
dataDir = fullfile(fileparts(mfilename("fullpath")), "..", "data", "raw");
Tu = loadCHFDataset(fullfile(dataDir, "uniform.xml"));
end
