classdef testReducedSubchannelDT < matlab.unittest.TestCase
    %TESTREDUCEDSUBCHANNELDT  Tests for the reduced-order transient DT marcher.
    %   Verifies exact energy conservation, physical enthalpy/quality growth,
    %   input validation, and the end-to-end safety-margin pathway M(z,t) when
    %   the Task-1 conservative lower-bound CHF engine is injected with a
    %   synthetic CHF model. No CHF dataset is required.

    methods (Test)

        function energyConservationNonUniformPower(tc)
            geom = makeGeom();
            nt = 3;
            % Non-uniform axial power shape (Phase-II-style), scaled per step.
            shape = 1 + 0.5 * cos(pi * (geom.z / geom.z(end) - 0.5));
            bc = struct( ...
                't',    [0 1 2], ...
                'mdot', 0.30, ...
                'hin',  1.20e6, ...
                'hf',   1.30e6, ...
                'hfg',  1.505e6, ...
                'qpp',  1e6 * shape * [1 1.5 2]);

            out = runReducedSubchannelDT(geom, bc);

            powerIn   = trapz(geom.z, bc.qpp * geom.Ph, 1);          % 1-by-nt
            enthRise  = bc.mdot * (out.h(end, :) - out.h(1, :));     % 1-by-nt
            tc.verifyEqual(enthRise, powerIn, 'RelTol', 1e-10);
            tc.verifyEqual(out.h(1, :), bc.hin * ones(1, nt), 'RelTol', 1e-12);
        end

        function enthalpyAndQualityIncreaseDownstream(tc)
            geom = makeGeom();
            bc = struct('t', 0, 'mdot', 0.30, 'hin', 1.20e6, ...
                'hf', 1.30e6, 'hfg', 1.505e6, 'qpp', 1e6 * ones(numel(geom.z), 1));

            out = runReducedSubchannelDT(geom, bc);

            tc.verifyTrue(issorted(out.h, 'ascend'));    % enthalpy rises along z
            tc.verifyTrue(issorted(out.xe, 'ascend'));   % quality rises along z
            tc.verifyGreaterThan(out.h(end), out.h(1));
        end

        function inputValidation(tc)
            geom = makeGeom();
            nz = numel(geom.z);
            goodBC = struct('t', [0 1], 'mdot', 0.3, 'hin', 1.2e6, ...
                'hf', 1.3e6, 'hfg', 1.505e6, 'qpp', 1e6 * ones(nz, 2));

            badSize = goodBC; badSize.qpp = 1e6 * ones(nz, 3);  % nt mismatch
            tc.verifyError(@() runReducedSubchannelDT(geom, badSize), ...
                "reducedSubchannelDT:sizeMismatch");

            badGrid = geom; badGrid.z = flipud(geom.z);          % descending
            tc.verifyError(@() runReducedSubchannelDT(badGrid, goodBC), ...
                "reducedSubchannelDT:badGrid");

            badFlow = goodBC; badFlow.mdot = -0.3;
            tc.verifyError(@() runReducedSubchannelDT(geom, badFlow), ...
                "reducedSubchannelDT:badInput");
        end

        function marginPathwayWithInjectedEngine(tc)
            % End-to-end: ROM marcher -> synthetic CHF model -> Task-1 engine.
            rng(0, 'twister');
            qhatCal = 2e6 * exp(0.30 * randn(500, 1));
            qexpCal = qhatCal .* exp(0.10 + 0.15 * randn(500, 1));
            cal = calibrateConservativeCHFBound(qhatCal, qexpCal, 0.05);

            geom = makeGeom();
            nz = numel(geom.z);
            bc = struct('t', [0 1 2], 'mdot', 0.30, 'hin', 1.20e6, ...
                'hf', 1.30e6, 'hfg', 1.505e6, 'qpp', 1e6 * ones(nz, 1) * [1 1.5 2]);

            out = runReducedSubchannelDT(geom, bc);

            % Synthetic point CHF model: CHF falls as equilibrium quality rises.
            qhat = 3e6 * exp(-2 * max(out.xe, 0));
            bnd  = conservativeCHFBound(qhat, cal);
            margin = chfThermalMargin(bnd.qLCB, bc.qpp);

            tc.verifyTrue(all(isfinite(margin(:))) && all(margin(:) > 0));
            % Margin is non-increasing along the channel at the hottest step.
            tc.verifyTrue(issorted(margin(:, end), 'descend'));
            % Higher power -> lower outlet margin.
            tc.verifyLessThan(margin(end, 3), margin(end, 1));
        end

    end
end

function geom = makeGeom()
%MAKEGEOM  Representative single-channel geometry (uniform 40-node grid).
geom = struct('z', linspace(0, 3.66, 40).', 'Ph', 0.0118);
end
