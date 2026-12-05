classdef testChfDimensionlessGroups < matlab.unittest.TestCase
    %TESTCHFDIMENSIONLESSGROUPS  Unit tests for chfDimensionlessGroups.
    %   Reference values are hand-computed at representative ~7 MPa
    %   saturated-water properties so the dimensionless-group formulas are
    %   verified independently of the implementation.

    methods (Test)

        function referenceCondition(tc)
            state = struct('G', 2000, 'Dh', 8e-3, 'qpp', 1e6, 'Tin', 270);
            props = struct('rho_l', 740, 'rho_g', 36.5, 'h_fg', 1.505e6, ...
                'sigma', 0.0166, 'mu_l', 9.12e-5, 'cp_l', 5400, 'Tsat', 285.8);

            g = chfDimensionlessGroups(state, props);

            tc.verifyEqual(g.Re,       1.7543860e5, 'RelTol', 1e-3);
            tc.verifyEqual(g.Bo,       3.322259e-4, 'RelTol', 1e-3);
            tc.verifyEqual(g.We,       2605.0,      'RelTol', 1e-3);
            tc.verifyEqual(g.Ja,       0.0566910,   'RelTol', 1e-3);
            tc.verifyEqual(g.rhoRatio, 20.273973,   'RelTol', 1e-3);
        end

        function vectorisedInputs(tc)
            % Fields hold equal-size arrays; output is computed elementwise.
            state = struct('G', [1000 2000], 'Dh', [8e-3 8e-3], ...
                'qpp', [5e5 1e6], 'Tin', [260 270]);
            props = struct('rho_l', 740, 'rho_g', 36.5, 'h_fg', 1.505e6, ...
                'sigma', 0.0166, 'mu_l', 9.12e-5, 'cp_l', 5400, 'Tsat', 285.8);

            g = chfDimensionlessGroups(state, props);

            tc.verifySize(g.Re, [1 2]);
            tc.verifyGreaterThan(g.Re, 0);
            % Re scales linearly with G at fixed Dh and mu_l.
            tc.verifyEqual(g.Re(2) / g.Re(1), 2, 'RelTol', 1e-6);
        end

        function missingFieldErrors(tc)
            state = struct('G', 2000, 'Dh', 8e-3, 'qpp', 1e6);  % Tin missing
            props = struct('rho_l', 740, 'rho_g', 36.5, 'h_fg', 1.505e6, ...
                'sigma', 0.0166, 'mu_l', 9.12e-5, 'cp_l', 5400, 'Tsat', 285.8);

            tc.verifyError(@() chfDimensionlessGroups(state, props), ...
                "chfDimensionlessGroups:missingField");
        end

    end
end
