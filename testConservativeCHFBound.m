classdef testConservativeCHFBound < matlab.unittest.TestCase
    %TESTCONSERVATIVECHFBOUND  Tests for the conservative lower-bound CHF engine.
    %   Verifies the safety-margin behaviour the transient digital twin relies
    %   on: the unsafe-overprediction rate is controlled at the target ALPHA,
    %   conservatism is monotone in ALPHA, and the margin/metric arithmetic is
    %   correct. All tests use synthetic, exchangeable data (no CHF dataset).

    methods (Test)

        function unsafeRateRespectsAlpha(tc)
            rng(0, "twister");
            nCal  = 2000;
            nTest = 20000;
            alpha = 0.1;

            qhat = 1e6 * exp(0.3 * randn(nCal + nTest, 1));  % point predictor
            e    = 0.05 + 0.15 * randn(nCal + nTest, 1);     % log-residual
            qexp = qhat .* exp(e);                           % "measured" CHF

            cal = calibrateConservativeCHFBound(qhat(1:nCal), qexp(1:nCal), alpha);
            bnd = conservativeCHFBound(qhat(nCal+1:end), cal);
            m   = chfSafetyMetrics(qexp(nCal+1:end), bnd.qLCB, bnd.qL, bnd.qU);

            % Conformal guarantee: unsafe rate ~ alpha (finite-sample <= alpha).
            tc.verifyLessThanOrEqual(m.unsafeOverpredictionRate, 0.13);
            tc.verifyGreaterThanOrEqual(m.unsafeOverpredictionRate, 0.07);
            % Two-sided interval should cover about (1 - alpha).
            tc.verifyGreaterThanOrEqual(m.picp, 0.85);
        end

        function largerAlphaIsLessConservative(tc)
            rng(1, "twister");
            qhat = 1e6 * exp(0.3 * randn(3000, 1));
            qexp = qhat .* exp(0.05 + 0.15 * randn(3000, 1));

            cal05 = calibrateConservativeCHFBound(qhat, qexp, 0.05);
            cal20 = calibrateConservativeCHFBound(qhat, qexp, 0.20);

            % Higher alpha -> higher (less conservative) lower-bound offset.
            tc.verifyGreaterThanOrEqual(cal20.logLowerOffset, cal05.logLowerOffset);
        end

        function marginArithmetic(tc)
            tc.verifyEqual(chfThermalMargin(2e6, 1e6), 2, "RelTol", 1e-12);
            m = chfThermalMargin([2e6; 5e5], [1e6; 1e6]);
            tc.verifyEqual(m, [2; 0.5], "RelTol", 1e-12);
        end

        function safetyMetricsHandExample(tc)
            qexp = [10; 10; 10; 10];
            qLCB = [8; 9; 11; 12];   % last two exceed qexp -> unsafe
            qL   = [7; 7; 7; 7];
            qU   = [13; 13; 13; 13];
            m = chfSafetyMetrics(qexp, qLCB, qL, qU);

            tc.verifyEqual(m.unsafeOverpredictionRate, 0.5, "RelTol", 1e-12);
            tc.verifyEqual(m.picp, 1, "RelTol", 1e-12);
            tc.verifyEqual(m.mpiw, 6, "RelTol", 1e-12);
        end

        function boundOrderingAndApply(tc)
            rng(2, "twister");
            qhat = 1e6 * exp(0.3 * randn(500, 1));
            qexp = qhat .* exp(0.05 + 0.15 * randn(500, 1));
            cal  = calibrateConservativeCHFBound(qhat, qexp, 0.1);

            bnd = conservativeCHFBound(qhat, cal);
            tc.verifyEqual(bnd.qLCB, qhat .* exp(cal.logLowerOffset), "RelTol", 1e-12);
            tc.verifyTrue(all(bnd.qL <= bnd.qU));
            tc.verifyTrue(all(bnd.qLCB > 0));
        end

        function invalidInputErrors(tc)
            tc.verifyError(@() calibrateConservativeCHFBound([1;2;3], [1;2], 0.1), ...
                "conservativeCHFBound:sizeMismatch");
            tc.verifyError(@() calibrateConservativeCHFBound([-1;2], [1;2], 0.1), ...
                "MATLAB:validators:mustBePositive");
            tc.verifyError(@() conservativeCHFBound(-1, ...
                struct("logLowerOffset", 0, "logAbsOffset", 0)), ...
                "MATLAB:validators:mustBePositive");
        end

    end
end
