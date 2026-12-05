classdef testWeightedConservativeCHFBound < matlab.unittest.TestCase
    %TESTWEIGHTEDCONSERVATIVECHFBOUND  Weighted (covariate-shift) conformal bound.
    %   Synthetic heteroscedastic data: the unweighted bound loses its unsafe-rate
    %   control when the test conditions shift toward the noisier region; the
    %   likelihood-ratio weighted bound restores it. Unit weights reproduce the
    %   standard split conformal bound exactly.

    methods (Test)

        function unitWeightsReduceToSplitConformal(tc)
            rng(1, "twister"); n = 500; alpha = 0.05;
            qhat = exp(randn(n,1)); qexp = qhat .* exp(0.2*randn(n,1));
            X = randn(n, 2);
            cal = calibrateConservativeCHFBound(qhat, qexp, alpha);
            out = weightedConservativeCHFBound(qhat, qexp, X, qhat(1:10), X(1:10,:), alpha, ...
                "WCal", ones(n,1), "WTest", ones(10,1));
            tc.verifyEqual(out.logLowerOffset, repmat(cal.logLowerOffset, 10, 1), "AbsTol", 1e-12);
            tc.verifyFalse(any(out.uninformative));
        end

        function weightingRestoresCoverageUnderShift(tc)
            rng(7, "twister"); alpha = 0.05; n = 3000; m = 3000;
            xCal  = randn(n,1);                 % calibration conditions
            xTest = 1.5 + randn(m,1);           % shifted test conditions (noisier)
            sdf   = @(x) 0.05 + 0.15 * max(x, 0);
            eCal  = sdf(xCal)  .* randn(n,1);
            eTest = sdf(xTest) .* randn(m,1);
            qhatCal = ones(n,1); qexpCal = exp(eCal);
            qhatTest = ones(m,1); qexpTest = exp(eTest);
            % unweighted split conformal bound
            cal = calibrateConservativeCHFBound(qhatCal, qexpCal, alpha);
            unsafeUnw = mean(qexpTest < qhatTest .* exp(cal.logLowerOffset));
            % exact likelihood-ratio weights (Gaussian shift)
            lr = @(x) exp(-0.5*((x-1.5).^2 - x.^2));
            outTrue = weightedConservativeCHFBound(qhatCal, qexpCal, xCal, qhatTest, xTest, alpha, ...
                "WCal", lr(xCal), "WTest", lr(xTest));
            unsafeTrue = mean(qexpTest < outTrue.qLCB);
            % estimated weights (logistic classifier)
            outEst = weightedConservativeCHFBound(qhatCal, qexpCal, xCal, qhatTest, xTest, alpha);
            unsafeEst = mean(qexpTest < outEst.qLCB);
            tc.verifyGreaterThan(unsafeUnw, alpha + 0.03);          % shift breaks the unweighted bound
            tc.verifyLessThanOrEqual(unsafeTrue, alpha + 0.015);    % exact weights restore control
            tc.verifyLessThanOrEqual(unsafeEst,  alpha + 0.02);     % estimated weights restore control
            tc.verifyGreaterThan(outEst.nEff, 50);
        end

        function farShiftIsFlaggedUninformative(tc)
            rng(3, "twister"); alpha = 0.05; n = 200;
            e = 0.1*randn(n,1); qhat = ones(n,1); qexp = exp(e); X = randn(n,1);
            out = weightedConservativeCHFBound(qhat, qexp, X, 1, 0, alpha, ...
                "WCal", ones(n,1), "WTest", 1e6);
            tc.verifyTrue(out.uninformative);
            tc.verifyEqual(out.qLCB, 0);
        end
    end
end
