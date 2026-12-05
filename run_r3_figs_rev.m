% run_r3_figs_rev.m  Regenerate every manuscript figure into the revision package folder
% (600 dpi PNG plus vector PDF under figures/vector).
t0 = tic; makeIndividualFigures("C:\Users\Mehmet\Desktop\Nuclear3\manuscript\revizyon\figures"); fprintf("figures %.0f s\n", toc(t0));
