classdef testGroupedConformal < matlab.unittest.TestCase
    %TESTGROUPEDCONFORMAL  Tests for group-conditional (Mondrian) conformal.
    %   Two groups with different residual scales: marginal conformal under-covers
    %   the high-noise group, while group-conditional conformal controls the
    %   unsafe rate at alpha within BOTH groups.

    methods (Test)

        function mondrianRestoresPerGroupCoverage(tc)
            rng(0, "twister");
            nA = 4000; nB = 4000; alpha = 0.10;
            qhatA = 1e6 * exp(0.3*randn(nA,1)); qexpA = qhatA .* exp(0.05*randn(nA,1));
            qhatB = 1e6 * exp(0.3*randn(nB,1)); qexpB = qhatB .* exp(0.30*randn(nB,1));
            qhat = [qhatA; qhatB]; qexp = [qexpA; qexpB];
            groups = [ones(nA,1); 2*ones(nB,1)];

            idx = randperm(numel(qhat)); half = floor(numel(qhat)/2);
            ci = idx(1:half); ti = idx(half+1:end);
            yTe = qexp(ti); gTe = groups(ti);

            cm = calibrateConservativeCHFBound(qhat(ci), qexp(ci), alpha);
            bm = conservativeCHFBound(qhat(ti), cm);
            cg = calibrateConservativeCHFBoundGrouped(qhat(ci), qexp(ci), groups(ci), alpha, 2);
            bg = conservativeCHFBoundGrouped(qhat(ti), gTe, cg);

            uM2 = mean(bm.qLCB(gTe==2) > yTe(gTe==2));   % marginal, high-noise group
            uG1 = mean(bg.qLCB(gTe==1) > yTe(gTe==1));
            uG2 = mean(bg.qLCB(gTe==2) > yTe(gTe==2));

            % Mondrian controls BOTH groups near alpha...
            tc.verifyLessThanOrEqual(uG1, 0.15);
            tc.verifyLessThanOrEqual(uG2, 0.15);
            % ...and is more conservative than marginal on the under-covered group.
            tc.verifyLessThan(uG2, uM2);
        end

        function fallbackToGlobalForTinyGroup(tc)
            rng(1, "twister");
            qhat = 1e6 * exp(0.3*randn(500,1)); qexp = qhat .* exp(0.1*randn(500,1));
            groups = ones(500,1); groups(1:5) = 2;   % group 2 too small
            cg = calibrateConservativeCHFBoundGrouped(qhat, qexp, groups, 0.1, 2, "MinPerGroup", 20);
            % group 2 falls back to the global offset
            tc.verifyEqual(cg.logLowerOffset(2), cg.globalLowerOffset, "RelTol", 1e-12);
        end

    end
end
