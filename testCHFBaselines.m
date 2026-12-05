classdef testCHFBaselines < matlab.unittest.TestCase
    %TESTCHFBASELINES  Tests for the physics-baseline audit primitives.
    %   All synthetic and deterministic: error metrics, coverage fraction,
    %   and exact recovery of a log-linear relationship by the empirical fit.

    methods (Test)

        function errorMetricsHandExample(tc)
            m = chfErrorMetrics([2; 4], [1; 2]);   % ratios both 2.0
            tc.verifyEqual(m.n, 2);
            tc.verifyEqual(m.MARE, 100, "RelTol", 1e-12);
            tc.verifyEqual(m.rRMSE, 100, "RelTol", 1e-12);
            tc.verifyEqual(m.RMSE, sqrt(2.5), "RelTol", 1e-12);
            tc.verifyEqual(m.ratioMean, 2, "RelTol", 1e-12);
            tc.verifyEqual(m.ratioStd, 0, "AbsTol", 1e-12);
        end

        function metricsSizeMismatchErrors(tc)
            tc.verifyError(@() chfErrorMetrics([1; 2; 3], [1; 2]), ...
                "chfBaseline:sizeMismatch");
        end

        function coverageBox(tc)
            T = table([1; 2; 3; 4], 'VariableNames', {'x'});
            cov = chfCoverage(T, struct('x', [2 3]));
            tc.verifyEqual(cov.fractionAll, 0.5, "RelTol", 1e-12);
            tc.verifyEqual(cov.nValid, 2);
            tc.verifyEqual(cov.nTotal, 4);
            tc.verifyEqual(cov.perVariable.x, 0.5, "RelTol", 1e-12);
        end

        function coverageMissingVariableErrors(tc)
            T = table([1; 2], 'VariableNames', {'x'});
            tc.verifyError(@() chfCoverage(T, struct('y', [0 1])), ...
                "chfCoverage:missingVariable");
        end

        function logLinearRecoversAffineRelation(tc)
            rng(0, "twister");
            n = 60;
            D  = 0.005 + 0.02 * rand(n, 1);
            L  = 0.5 + 3 * rand(n, 1);
            P  = (2 + 15 * rand(n, 1)) * 1e6;
            G  = 300 + 8000 * rand(n, 1);
            IH = 1.0e6 + 4e5 * rand(n, 1);
            T = table(D, L, P, G, IH, 'VariableNames', ...
                {'Diameter', 'Length', 'Pressure', 'MassFlux', 'InletEnthalpy'});
            % CHF is exactly log-linear in the features -> OLS recovers it.
            lny = 13 + 0.5 * log10(D) - 0.3 * log10(L) + 0.8 * log10(P) ...
                + 0.4 * log10(G) + 1e-7 * IH;
            T.HeatFlux = exp(lny);

            model = fitLogLinearCHF(T);
            qhat = predictLogLinearCHF(model, T);
            m = chfErrorMetrics(qhat, T.HeatFlux);

            tc.verifyLessThan(m.MARE, 1e-6);
            tc.verifyTrue(all(qhat > 0));
        end

    end
end
