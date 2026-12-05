% run_r3_all_background.m  Batch driver: full unit test suite, then every figure
% with the adopted engine defaults (confirmation numbers already in results/r3_confirm.md).
r = runtests(pwd); t = table(r); disp(t(:, {'Name','Passed','Failed','Duration'})); fprintf("PASSED %d / %d\n", sum([r.Passed]), numel(r));
t0 = tic; makeIndividualFigures(); fprintf("figures %.0f s\n", toc(t0));
