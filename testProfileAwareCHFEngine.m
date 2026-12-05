classdef testProfileAwareCHFEngine < matlab.unittest.TestCase
    %TESTPROFILEAWARECHFENGINE  Tests for the profile-aware residual CHF engine.
    %   Synthetic, deterministic: CHF is an exactly-known base log-linear term
    %   plus a peaking-dependent residual. The engine must learn the residual
    %   and beat the base-only baseline.

    methods (Test)

        function residualEngineBeatsBaseOnly(tc)
            [Tu, Tn] = makeSyntheticEngineData();
            ntr = 60;
            Ttr = Tn(1:ntr, :);
            Tte = Tn(ntr+1:end, :);

            engine = fitProfileAwareCHFEngine(Tu, Ttr);
            qEng = predictProfileAwareCHFEngine(engine, Tte);
            qBase = predictLogLinearCHF(engine.baseModel, Tte);

            mEng = chfErrorMetrics(qEng, Tte.HeatFlux);
            mBase = chfErrorMetrics(qBase, Tte.HeatFlux);

            tc.verifyLessThan(mEng.MARE, mBase.MARE);   % residual adds value
            tc.verifyLessThan(mEng.MARE, 5);            % recovers the relation
            tc.verifyTrue(all(qEng > 0));
        end

        function conservativeWrapControlsUnsafeRate(tc)
            % Composing the engine with the Task-1 conformal bound must keep
            % the unsafe-overprediction rate at or below alpha on held-out data.
            [Tu, Tn] = makeSyntheticEngineData();
            engine = fitProfileAwareCHFEngine(Tu, Tn(1:50, :));
            Tca = Tn(51:65, :);
            Tte = Tn(66:end, :);

            qCal = predictProfileAwareCHFEngine(engine, Tca);
            cal = calibrateConservativeCHFBound(qCal, Tca.HeatFlux, 0.2);
            qTe = predictProfileAwareCHFEngine(engine, Tte);
            bnd = conservativeCHFBound(qTe, cal);
            m = chfSafetyMetrics(Tte.HeatFlux, bnd.qLCB, bnd.qL, bnd.qU);

            tc.verifyLessThanOrEqual(m.unsafeOverpredictionRate, 0.34);
        end

    end
end

function [Tu, Tn] = makeSyntheticEngineData()
%MAKESYNTHETICENGINEDATA  Uniform + non-uniform tables with a known structure.
rng(0, "twister");
baseLn = @(D, L, P, G, IH) 13 + 0.5*log10(D) - 0.3*log10(L) ...
    + 0.8*log10(P) + 0.4*log10(G) + 1e-7*IH;

nu = 80;
Du = 0.005 + 0.02*rand(nu,1); Lu = 0.5 + 3*rand(nu,1);
Pu = (2 + 15*rand(nu,1))*1e6; Gu = 300 + 8000*rand(nu,1);
IHu = 1.0e6 + 4e5*rand(nu,1);
CHFu = exp(baseLn(Du, Lu, Pu, Gu, IHu));
WPu = repmat({[1 1]}, nu, 1);
WMu = arrayfun(@(L) [L/2 L/2], Lu, "UniformOutput", false);
APu = arrayfun(@(L) [L/4 3*L/4], Lu, "UniformOutput", false);
Tu = table(Du, Lu, Pu, Gu, IHu, CHFu, WPu, WMu, APu, 'VariableNames', ...
    {'Diameter','Length','Pressure','MassFlux','InletEnthalpy','HeatFlux', ...
     'WallPower','WallMesh','axialPosition'});

nn = 80;
Dn = 0.005 + 0.02*rand(nn,1); Ln = 0.5 + 3*rand(nn,1);
Pn = (2 + 15*rand(nn,1))*1e6; Gn = 300 + 8000*rand(nn,1);
IHn = 1.0e6 + 4e5*rand(nn,1);
d = 0.9*rand(nn,1);                                  % peaking = 1 + d
CHFn = exp(baseLn(Dn, Ln, Pn, Gn, IHn) - 0.3*d);     % uniform base over-predicts
WPn = arrayfun(@(dd) [1-dd, 1+dd], d, "UniformOutput", false);
WMn = arrayfun(@(L) [L/2 L/2], Ln, "UniformOutput", false);
APn = arrayfun(@(L) [L/4 3*L/4], Ln, "UniformOutput", false);
Tn = table(Dn, Ln, Pn, Gn, IHn, CHFn, WPn, WMn, APn, 'VariableNames', ...
    {'Diameter','Length','Pressure','MassFlux','InletEnthalpy','HeatFlux', ...
     'WallPower','WallMesh','axialPosition'});
end
