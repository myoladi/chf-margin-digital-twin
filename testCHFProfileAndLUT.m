classdef testCHFProfileAndLUT < matlab.unittest.TestCase
    %TESTCHFPROFILEANDLUT  Tests for axial profile features and the LUT machine.

    methods (Test)

        function uniformProfileFeatures(tc)
            f = chfAxialProfileFeatures([1 1 1 1], [.5 .5 .5 .5], [.25 .75 1.25 1.75]);
            tc.verifyEqual(f.peakingFactor, 1, "RelTol", 1e-12);
            tc.verifyEqual(f.nonUniformity, 0, "AbsTol", 1e-12);
            tc.verifyEqual(f.axialSkew, 0.5, "RelTol", 1e-12);
            tc.verifyEqual(f.meanPower, 1, "RelTol", 1e-12);
        end

        function outletPeakedProfile(tc)
            f = chfAxialProfileFeatures([0.5 1.0 1.5], [1 1 1], [0.5 1.5 2.5]);
            tc.verifyGreaterThan(f.axialSkew, 0.5);     % power toward outlet
            tc.verifyGreaterThan(f.peakingFactor, 1);
            tc.verifyGreaterThan(f.nonUniformity, 0);
        end

        function profileSizeMismatchErrors(tc)
            tc.verifyError(@() chfAxialProfileFeatures([1 1], [1 1 1], [1 2 3]), ...
                "chfProfile:sizeMismatch");
        end

        function lutInterpolatesLinearExactly(tc)
            P = [1 2 3]; G = [10 20]; x = [0 0.5 1];
            [PP, GG, XX] = ndgrid(P, G, x);
            CHF = 5 + 2*PP + 0.1*GG + 3*XX;            % exactly linear
            lut = struct('P', P, 'G', G, 'x', x, 'CHF', CHF);
            val = groeneveldLUTInterpolator(1.5, 15, 0.25, lut);
            tc.verifyEqual(val, 5 + 2*1.5 + 0.1*15 + 3*0.25, "RelTol", 1e-12);
        end

        function lutExtrapolationNoneReturnsNaN(tc)
            P = [1 2 3]; G = [10 20]; x = [0 0.5 1];
            [PP, GG, XX] = ndgrid(P, G, x);
            CHF = PP + GG + XX;
            lut = struct('P', P, 'G', G, 'x', x, 'CHF', CHF);
            val = groeneveldLUTInterpolator(99, 15, 0.25, lut, 'Extrapolation', 'none');
            tc.verifyTrue(isnan(val));
        end

        function lutBadSizeErrors(tc)
            lut = struct('P', [1 2 3], 'G', [10 20], 'x', [0 1], 'CHF', zeros(2, 2, 2));
            tc.verifyError(@() groeneveldLUTInterpolator(1, 10, 0, lut), ...
                "chfLUT:sizeMismatch");
        end

    end
end
