% run_r3_bundle_psbt.m  Bundle applicability check of the profile aware engine on
% the OECD/NRC PSBT steady state DNB exercise cases (NEA/NSC/R(2015)7 Volume III;
% test conditions from Volume I Tables 50 to 55, geometry from Tables 20 to 22,
% radial shapes Figures 17, 18, 27, cosine profile Table 16).
%
% Bundle to channel mappings (no spacer credit in any of them):
%   M1 hot subchannel, no mixing: interior subchannel heated on all four sides by
%      rods of relative power 1.00, D = 4 A_sc / (pi d) with A_sc = p^2 - pi d^2/4,
%      hot rod flux F_r q_avg (F_r = 1 / mean relative rod power); lower bound.
%   M2 bundle average hydraulic diameter with the hot rod factor F_r.
%   M3 bundle average hydraulic diameter, average rod (one channel, as in the
%      one dimensional Katto and Ohno application of the FLICA-OVAP benchmark paper).
%   M4 hot subchannel, full mixing: hot rod flux F_r q_avg but enthalpy rise of
%      the bundle average, emulated by the heated equivalent diameter F_r D; upper
%      bound of the mixing effect.
%     P_DNB = q''_CHF(channel) / F_r  *  N_h pi d L      (F_r = 1 for M3)
% The three PSBT input files under data/psbt are regenerated from the two public
% benchmark reports by extract_psbt_public.py (they are not redistributed with the code).
% Measured DNB powers are not distributed with the public reports. The per case
% values were recovered from the vector graphics of Figures AII-1 to AII-6 of
% Volume III (data/psbt/psbt_measured_sets.json: one value per case, unlabeled
% within a series, plus every participant prediction). Case identities are
% assigned by the Katto and Ohno ordering of the cases (independent of the
% engine); the engine's own ordering gives the optimistic optimal assignment,
% reported as a bound. Assignment free statistics (ratio of means, participant
% yardstick) complete the picture.
root = fullfile(fileparts(mfilename("fullpath")), ".."); dataDir = fullfile(root, "data", "raw");
Tu = loadCHFDataset(fullfile(dataDir, "uniform.xml")); Tn = loadCHFDataset(fullfile(dataDir, "nonuniform.xml"));
if ~exist("R3_OPTS", "var"), R3_OPTS = {}; end                        % engine defaults = adopted R3 backbone
rng(0, "twister"); n = height(Tn); idx = randperm(n); ntr = round(0.8*n);
Ttr = Tn(idx(1:ntr), :); Tca = Tn(idx(ntr+1:end), :);
eng = fitProfileAwareCHFEngine(Tu, Ttr, R3_OPTS{:});
cal = calibrateConservativeCHFBound(predictProfileAwareCHFEngine(eng, Tca), Tca.HeatFlux, 0.05);

% ---- PSBT geometry
d = 9.5e-3; dt = 12.24e-3; pitch = 12.6e-3; L = 3.658;
Dsc = 4*(pitch^2 - pi*d^2/4)/(pi*d);                                    % interior subchannel, all walls heated
Dhb = @(W, Nh, Nt) 4*(W^2 - Nh*pi*d^2/4 - Nt*pi*dt^2/4) / (4*W + Nh*pi*d + Nt*pi*dt);   % bundle average hydraulic diameter
cosine = [0.42 0.47 0.56 0.67 0.80 0.94 1.08 1.22 1.34 1.44 1.51 1.55 1.55 1.51 1.44 1.34 1.22 1.08 0.94 0.80 0.67 0.56 0.47 0.42];
uni = ones(1, 24);
FrA = 1/((9 + 16*0.85)/25); FrB = 1/((8 + 16*0.85)/24); FrD = 1/((16 + 20*0.85)/36);
geo = containers.Map();
geo("00") = struct("Nh", 25, "Fr", FrA, "Dh", Dhb(64.9e-3, 25, 0), "profile", uni,    "label", "A0 5x5 uniform radial A");
geo("02") = struct("Nh", 25, "Fr", FrA, "Dh", Dhb(64.9e-3, 25, 0), "profile", uni,    "label", "A2 5x5 uniform radial A");
geo("03") = struct("Nh", 36, "Fr", FrD, "Dh", Dhb(77.5e-3, 36, 0), "profile", uni,    "label", "A3 6x6 uniform radial D");
geo("04") = struct("Nh", 25, "Fr", FrA, "Dh", Dhb(64.9e-3, 25, 0), "profile", cosine, "label", "A4 5x5 cosine radial A");
geo("08") = struct("Nh", 24, "Fr", FrB, "Dh", Dhb(64.9e-3, 24, 1), "profile", cosine, "label", "A8 5x5 thimble cosine radial B");
geo("13") = struct("Nh", 25, "Fr", FrA, "Dh", Dhb(64.9e-3, 25, 0), "profile", cosine, "label", "A4 (series 13) 5x5 cosine radial A");
sers = ["00", "02", "03", "04", "08", "13"];

% ---- exercise cases and conditions
C = readtable(fullfile(root, "data", "psbt", "psbt_dnb_conditions.csv"), "TextType", "string");
ex = string(splitlines(strtrim(fileread(fullfile(root, "data", "psbt", "psbt_exercise_cases.txt")))));
C = C(ismember(C.test, ex), :); m = height(C);
P = C.P_kgcm2a * 98066.5; G = C.G_1e6kgm2hr * 1e6 / 3600; Tin = C.Tin_C;
hIn = zeros(m, 1);
for i = 1:m
    lp = fzero(@(lp) iapwsSat(exp(lp)).TsatC - Tin(i), log(2e6));
    s = iapwsSat(exp(lp)); hIn(i) = s.h_f + (P(i) - exp(lp)) / s.rho_f;   % compressed liquid, first order
end
ser = arrayfun(@(t) extractBefore(t, 3), C.test);
Nh = arrayfun(@(s) geo(char(s)).Nh, ser); Fr = arrayfun(@(s) geo(char(s)).Fr, ser); Dh = arrayfun(@(s) geo(char(s)).Dh, ser);
Aheat = Nh * pi * d * L;
wp = cell(m, 1); wm = cell(m, 1); ap = cell(m, 1);
for i = 1:m, wp{i} = geo(char(ser(i))).profile; wm{i} = (L/24) * ones(1, 24); ap{i} = cumsum(wm{i}) - wm{i}/2; end
maps = {"M1 hot subchannel, no mixing", Dsc*ones(m,1), Fr; "M2 bundle average D_h, hot rod", Dh, Fr; ...
        "M3 bundle average D_h, average rod", Dh, ones(m,1); "M4 hot subchannel, full mixing", Fr*Dsc, Fr};

% ---- measured sets (clusters larger than 1.5 x the median participant count are two coincident cases)
J = jsondecode(fileread(fullfile(root, "data", "psbt", "psbt_measured_sets.json")));
meas = containers.Map(); part = containers.Map();
for s = sers
    cs = J.("x" + string(str2double(s))).cases; nn = arrayfun(@(c) c.n_participants, cs); med = median(nn);
    v = []; pr = [];
    for c = cs(:).', v = [v; repmat(c.measured_MW, max(1, round(c.n_participants/med)), 1)]; pr = [pr; c.participant_MW(:)/c.measured_MW]; end %#ok<AGROW>
    meas(char(s)) = sort(v); part(char(s)) = pr;
end

% ---- independent case identification by the Katto and Ohno ordering
ko = kattoOhnoCHF(Dsc*ones(m,1), L*ones(m,1), G, P, hIn);
mKO = nan(m, 1);
for s = sers
    kk = find(ser == s); mv = meas(char(s)); [~, o] = sort(ko(kk)); nm = min(numel(kk), numel(mv));
    mKO(kk(o(1:nm))) = mv(1:nm);
end

out = fopen(fullfile(root, "results", "psbt_bundle_comparison.md"), "w");
say = @(varargin) sayBoth(out, varargin{:});
say("# PSBT bundle applicability check (%s)\nEngineOpts: %s | interior subchannel D = %.2f mm, bundle D_h = %.2f / %.2f / %.2f mm (5x5, 6x6, thimble), L = %.3f m, F_r = %.3f / %.3f / %.3f (A, B, D)\n", ...
    string(datetime("now")), strjoin([string(R3_OPTS), "(engine defaults)"], " "), Dsc*1e3, geo("00").Dh*1e3, geo("03").Dh*1e3, geo("08").Dh*1e3, L, FrA, FrB, FrD);
say("training box: P %.2f..%.2f MPa, G %.0f..%.0f kg/m2s, D %.1f..%.1f mm, L %.2f..%.2f m, hIn %.0f..%.0f kJ/kg\n\n", ...
    min(Ttr.Pressure)/1e6, max(Ttr.Pressure)/1e6, min(Ttr.MassFlux), max(Ttr.MassFlux), min(Ttr.Diameter)*1e3, max(Ttr.Diameter)*1e3, min(Ttr.Length), max(Ttr.Length), min(Ttr.InletEnthalpy)/1e3, max(Ttr.InletEnthalpy)/1e3);
pred = cell(size(maps, 1), 1);
for k = 1:size(maps, 1)
    Dk = maps{k, 2}; Frk = maps{k, 3};
    Q = table(C.test, Dk, L*ones(m,1), P, G, hIn, ones(m,1)*1e6, wp, wm, ap, ...
        'VariableNames', ["TestID", "Diameter", "Length", "Pressure", "MassFlux", "InletEnthalpy", "HeatFlux", "WallPower", "WallMesh", "axialPosition"]);
    Q.nNodes = cellfun(@numel, Q.WallPower);
    qE = predictProfileAwareCHFEngine(eng, Q); b = conservativeCHFBound(qE, cal); sc = applicabilityScore(Q, eng.residualTrain);
    pE = qE ./ Frk .* Aheat / 1e6; pL = b.qLCB ./ Frk .* Aheat / 1e6;
    r = pE ./ mKO; rl = pL ./ mKO;                                  % Katto and Ohno identified
    ropt = nan(m, 1); agree = false(m, 1);
    for s = sers                                                     % engine ordered (optimistic bound)
        kk = find(ser == s); mv = meas(char(s)); [~, o] = sort(pE(kk)); nm = min(numel(kk), numel(mv));
        ropt(kk(o(1:nm))) = pE(kk(o(1:nm))) ./ mv(1:nm); agree(kk(o(1:nm))) = mv(1:nm) == mKO(kk(o(1:nm)));
    end
    pred{k} = struct("name", maps{k, 1}, "pE", pE, "pL", pL, "sc", sc, "r", r, "rl", rl, "ropt", ropt);
    say("## %s\n| series | assembly | n | meas mean [MW] | engine mean [MW] | ratio of means | MARE (KO identified) | ratio (min..max) | MARE (engine ordered, bound) | rank agreement | LCB below measured | participants MARE (ratio) |\n|---|---|---|---|---|---|---|---|---|---|---|---|\n", maps{k, 1});
    for s = sers
        kk = ser == s & ~isnan(r); pr = part(char(s)); mv = meas(char(s));
        say("| %s | %s | %d | %.2f | %.2f | %.3f | %.1f%% | %.2f (%.2f..%.2f) | %.1f%% | %.2f | %.2f | %.1f%% (%.2f) |\n", s, geo(char(s)).label, nnz(kk), mean(mv), mean(pE(kk)), mean(pE(kk))/mean(mv), ...
            100*mean(abs(r(kk)-1)), mean(r(kk)), min(r(kk)), max(r(kk)), 100*mean(abs(ropt(kk)-1)), mean(agree(kk)), mean(rl(kk) < 1), 100*mean(abs(pr-1)), mean(pr));
    end
    ok = ~isnan(r); prAll = []; for s = sers, prAll = [prAll; part(char(s))]; end %#ok<AGROW>
    say("| all | | %d | | | | %.1f%% | %.2f | %.1f%% | %.2f | %.2f | %.1f%% (%.2f) |\n\n", nnz(ok), 100*mean(abs(r(ok)-1)), mean(r(ok)), 100*mean(abs(ropt(ok)-1)), mean(agree(ok)), mean(rl(ok) < 1), 100*mean(abs(prAll-1)), mean(prAll));
    if k == 1
        R = table(C.test, ser, P/1e6, G, hIn/1e3, sc, ko/1e6, pE, pL, mKO, r, rl, 'VariableNames', ...
            ["test", "series", "P_MPa", "G_kgm2s", "hIn_kJkg", "applicability", "kattoOhno_MWm2", "P_DNB_engine_MW", "P_DNB_LCB_MW", "measured_MW_KO_identified", "ratio", "ratio_LCB"]);
        writetable(R, fullfile(root, "results", "psbt_bundle_predictions.csv"));
        say("M1 applicability score max %.3f (0 = inside the tube training box), cases with score > 0: %d; cases with G < 600 kg/m2s: %d (ratios %s)\n\n", max(sc), nnz(sc > 0), nnz(G < 600), mat2str(round(r(G < 600), 2)'));
    end
end

% ---- leave one series out bundle transfer factor (Katto and Ohno identified ratios)
say("## Leave one series out bundle transfer factor\nFactor = geometric mean of measured/predicted on the other series (all others, or the other cosine series); applied to the held out series.\n");
say("| mapping | held out | factor (all others) | MARE after | mean ratio after | LCB x factor below measured | factor (cosine others) | MARE after |\n|---|---|---|---|---|---|---|---|\n");
for k = [1 4]
    r = pred{k}.r; rl = pred{k}.rl;
    for s = sers
        ho = ser == s & ~isnan(r); oth = ser ~= s & ~isnan(r); cosOth = oth & ismember(ser, ["04", "08", "13"]);
        f1 = exp(-mean(log(r(oth)))); r1 = r(ho) * f1;
        if ismember(s, ["04", "08", "13"]), f2 = exp(-mean(log(r(cosOth)))); r2 = r(ho) * f2; m2 = 100*mean(abs(r2-1)); else, f2 = NaN; m2 = NaN; end
        say("| %s | %s | %.3f | %.1f%% | %.2f | %.2f | %.3f | %.1f%% |\n", pred{k}.name, s, f1, 100*mean(abs(r1-1)), mean(r1), mean(rl(ho) * f1 < 1), f2, m2);
    end
end
% ---- participant coverage grouping (Vol III Table AII-1 read by cell position + figure legend
% styles): cases and figure clusters are grouped by the set of participants that submitted
% them; rank matching is then done inside each group, and a group of one is an identified case.
covFile = fullfile(root, "data", "psbt", "psbt_case_coverage.csv");
pE1 = pred{1}.pE; pL1 = pred{1}.pL; mG_E = nan(m, 1); mG_KO = nan(m, 1); identified = strings(0, 1); grp = [];
if isfile(covFile)
    cov = readtable(covFile, "TextType", "string", "VariableNamingRule", "preserve");
    resolvable = ["CEA-Grenoble", "CEA-Saclay", "EDF", "PSI", "McMaster"];   % marker styles validated against the table
    for s = ["04", "08", "13"]
        kk = find(ser == s); if isempty(kk), continue; end
        sigC = strings(numel(kk), 1);
        for i = 1:numel(kk)
            row = cov(cov.test == C.test(kk(i)), :); if isempty(row), sigC(i) = "?"; continue; end
            pres = resolvable(arrayfun(@(p) row.(p) == 1, resolvable)); sigC(i) = strjoin(sort(pres), "+");
        end
        cs = J.("x" + string(str2double(s))).cases; slotM = zeros(0, 1); slotSig = strings(0, 1);
        for c = cs(:).'
            for q = 1:numel(c.slots)
                names = string(c.slots(q).participants); pres = intersect(names(:).', resolvable);
                slotM(end+1, 1) = c.measured_MW; slotSig(end+1, 1) = strjoin(sort(pres), "+"); %#ok<AGROW>
            end
        end
        [uS, ~, gC] = unique(sigC); ok = numel(slotM) == numel(kk);
        for g = 1:numel(uS), ok = ok && nnz(gC == g) == nnz(slotSig == uS(g)); end
        rec = struct("series", s, "nGroups", numel(uS), "sizes", accumarray(gC, 1).', "consistent", ok, "mareE", NaN, "mareKO", NaN, "identified", strings(0, 1));
        if ok
            for g = 1:numel(uS)
                ic = kk(gC == g); mv = sort(slotM(slotSig == uS(g)));
                [~, oE] = sort(pE1(ic)); mG_E(ic(oE)) = mv;                % engine ordering inside the group
                [~, oK] = sort(ko(ic)); mG_KO(ic(oK)) = mv;                % Katto and Ohno ordering inside the group
                if numel(ic) == 1, identified(end+1, 1) = C.test(ic); rec.identified(end+1, 1) = C.test(ic); end %#ok<AGROW>
            end
            rec.mareE = 100*mean(abs(pE1(kk) ./ mG_E(kk) - 1)); rec.mareKO = 100*mean(abs(pE1(kk) ./ mG_KO(kk) - 1));
        end
        if isempty(grp), grp = rec; else, grp(end+1) = rec; end %#ok<AGROW>
    end
    say("\n## Participant coverage grouping (Table AII-1 read by cell position + legend styles; M1 mapping)\n| series | groups (sizes) | figure consistent with table | group constrained MARE, engine / Katto and Ohno ordering | identified cases |\n|---|---|---|---|---|\n");
    for g = 1:numel(grp)
        say("| %s | %d (%s) | %d | %.1f%% / %.1f%% | %s |\n", grp(g).series, grp(g).nGroups, mat2str(grp(g).sizes), grp(g).consistent, grp(g).mareE, grp(g).mareKO, strjoin(grp(g).identified, ", "));
    end
    say("\n| identified case | G [kg/m2s] | measured [MW] | engine [MW] | engine / measured | LCB / measured |\n|---|---|---|---|---|---|\n");
    for i = find(ismember(C.test, identified)).'
        say("| %s | %.0f | %.2f | %.2f | %.2f | %.2f |\n", C.test(i), G(i), mG_E(i), pE1(i), pE1(i)/mG_E(i), pL1(i)/mG_E(i));
    end
end
fclose(out);
R.measured_MW_group_matched = mG_E;
writetable(R, fullfile(root, "results", "psbt_bundle_predictions.csv"));
save(fullfile(root, "results", "psbt_bundle.mat"), "R", "J", "R3_OPTS", "pred", "ser", "C", "mKO", "meas", "part", "grp", "mG_E", "mG_KO", "identified");
fprintf("\nwritten results/psbt_bundle_comparison.md and results/psbt_bundle_predictions.csv\n");

function sayBoth(out, varargin)
fprintf(1, varargin{:}); fprintf(out, varargin{:});
end
