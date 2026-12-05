% run_r3_corr_check.m  (Karpathy loop, experiment 0: physics correlations as
% extrapolation priors). Question: do inlet-form physics correlations developed
% on wide databases (Bowring 0.2-19 MPa; Katto-Ohno dimensionless, low-flow
% regimes) predict the LOW-PRESSURE and LOW-MASS-FLUX tertiles better than the
% learned log-linear base that never saw those regimes?
dataDir = fullfile(fileparts(mfilename("fullpath")), "..", "data", "raw");
Tu = loadCHFDataset(fullfile(dataDir, "uniform.xml"));
Tn = loadCHFDataset(fullfile(dataDir, "nonuniform.xml"));
eP = quantile(Tn.Pressure, [1/3 2/3]); eG = quantile(Tn.MassFlux, [1/3 2/3]);
lowPu = Tu.Pressure <= eP(1); lowPn = Tn.Pressure <= eP(1);
lowGu = Tu.MassFlux <= eG(1); lowGn = Tn.MassFlux <= eG(1);
fprintf("Pressure tertile edges [MPa]: %.2f %.2f | mass flux edges: %.0f %.0f\n", eP/1e6, eG);

corrs = {"Bowring",   @(T) bowringCHF(T.Diameter, T.Length, T.MassFlux, T.Pressure, T.InletEnthalpy); ...
         "KattoOhno", @(T) kattoOhnoCHF(T.Diameter, T.Length, T.MassFlux, T.Pressure, T.InletEnthalpy)};

% learned bases: fit on ALL uniform (in-domain) and on uniform WITHOUT the low regime (audit style)
baseAll  = fitLogLinearCHF(Tu);
baseNoLP = fitLogLinearCHF(Tu(~lowPu, :));
baseNoLG = fitLogLinearCHF(Tu(~lowGu, :));

function rep(name, q, y)
m = chfErrorMetrics(q, y);
fprintf("%-34s MARE %5.1f%%  ratio %.2f  unsafe %.3f  n=%d\n", name, m.MARE, m.ratioMean, mean(q > y), numel(y));
end

fprintf("\n=== Uniform, all (n=%d) ===\n", height(Tu));
rep("log-linear base (fit on all)", predictLogLinearCHF(baseAll, Tu), Tu.HeatFlux);
for k = 1:2, rep(corrs{k,1}, corrs{k,2}(Tu), Tu.HeatFlux); end

fprintf("\n=== Uniform, LOW-P tertile ===\n");
rep("base fit WITHOUT low-P (extrapolation)", predictLogLinearCHF(baseNoLP, Tu(lowPu,:)), Tu.HeatFlux(lowPu));
rep("base fit on all (in-domain ref)", predictLogLinearCHF(baseAll, Tu(lowPu,:)), Tu.HeatFlux(lowPu));
for k = 1:2, rep(corrs{k,1}, corrs{k,2}(Tu(lowPu,:)), Tu.HeatFlux(lowPu)); end

fprintf("\n=== Nonuniform, all (n=%d) (uniform-equivalent predictors) ===\n", height(Tn));
rep("log-linear base (fit on all uniform)", predictLogLinearCHF(baseAll, Tn), Tn.HeatFlux);
for k = 1:2, rep(corrs{k,1}, corrs{k,2}(Tn), Tn.HeatFlux); end

fprintf("\n=== Nonuniform, LOW-P tertile (audit target) ===\n");
rep("base fit WITHOUT low-P (audit base, 35.2%)", predictLogLinearCHF(baseNoLP, Tn(lowPn,:)), Tn.HeatFlux(lowPn));
for k = 1:2, rep(corrs{k,1}, corrs{k,2}(Tn(lowPn,:)), Tn.HeatFlux(lowPn)); end

fprintf("\n=== Nonuniform, LOW-G tertile (audit target) ===\n");
rep("base fit WITHOUT low-G (audit base, 30.8%)", predictLogLinearCHF(baseNoLG, Tn(lowGn,:)), Tn.HeatFlux(lowGn));
for k = 1:2, rep(corrs{k,1}, corrs{k,2}(Tn(lowGn,:)), Tn.HeatFlux(lowGn)); end

% regime population of Katto-Ohno on the low-P nonuniform cases (diagnostic)
[~, rg] = kattoOhnoCHF(Tn.Diameter(lowPn), Tn.Length(lowPn), Tn.MassFlux(lowPn), Tn.Pressure(lowPn), Tn.InletEnthalpy(lowPn));
fprintf("\nKatto-Ohno regime counts on low-P nonuniform: %s\n", mat2str(histcounts(rg, 0.5:1:5.5)));
