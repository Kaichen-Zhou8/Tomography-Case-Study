% RUN_E3_PENALTY_BENCH  Experiment E3 - the penalty term (bench).   Task: C12
% PROVIDED DATA: make_phantom (through utils/get_phantom)
% PREDICTION LOG: write R05 BEFORE running.

%% Sweep
% TODO: nu = 0.01; lambda = 1e-3 ... 1e3 (decades); mean over 5 noise draws; log-axis plot of relative error.
%% Three reconstructions
% TODO: images for lambda too small / about right / too large.
%% Blur-noise split (use linearity)
% TODO: with exact data y0 = A x: blur = ||A_lambda^dagger y0 - x||, noise = ||A_lambda^dagger v||; plot both.
%% Choosing lambda without knowing x
% TODO: residual ||A xhat_lambda - y|| vs. ||v||; pick the largest lambda with residual ~ ||v||.
% TODO: compare with the lambda that minimizes the true error.
