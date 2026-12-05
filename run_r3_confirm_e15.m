% run_r3_confirm_e15.m  Driver: leakage free confirmation of E15 (blended Katto base,
% mean physics prior dM, separable profile gate with ProfileGateTau 0.5).
R3_OPTS = {"Anchor", "katto", "AnchorMode", "blend", "PhysicsPrior", "dM", "GateSpace", "both", "ProfileGateTau", 0.5};
t0 = tic; run_r3_confirm; fprintf("confirm wall time %.0f s\n", toc(t0));
