classdef testApplicabilityScore < matlab.unittest.TestCase
    %TESTAPPLICABILITYSCORE  Tests for the base-feature extrapolation detector.

    methods (Test)

        function flagsPressureExtrapolation(tc)
            rng(0, "twister");
            Ttr  = makeBase(1e7 * exp(0.1*randn(300,1)));   % training ~10 MPa
            Tin  = makeBase(1e7 * exp(0.1*randn(100,1)));   % in-distribution
            Tfar = makeBase(3e6 * ones(100,1));             % far low-pressure (3 MPa)

            sIn = applicabilityScore(Tin, Ttr);
            sFar = applicabilityScore(Tfar, Ttr);

            tc.verifyLessThan(median(sIn), 0.5);      % in-distribution ~ inside the box
            tc.verifyGreaterThan(median(sFar), 3);    % far pressure flagged (>3 std out of range)
        end

    end
end

function T = makeBase(P)
P = P(:);
n = numel(P);
T = table(0.01 + 0.001*randn(n,1), 1.8 + 0.2*randn(n,1), P, ...
    2000 + 200*randn(n,1), 1.2e6 + 5e4*randn(n,1), ...
    'VariableNames', {'Diameter','Length','Pressure','MassFlux','InletEnthalpy'});
end
