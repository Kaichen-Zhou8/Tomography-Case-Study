% RUN_E1_PERFECT_DATA  Experiment E1 - exact data, exact pseudo-inverse (bench).   Task: C10
% PROVIDED DATA: make_phantom (through utils/get_phantom)
% PREDICTION LOG: write R04 BEFORE running.

%% Setup
% TODO: bench scanners (sharp, blurry); x = get_phantom(16,'shepp'); nu = 0.
%% Reconstruction
% TODO: xhat = A_dagger * (A x) with pinv (bench only).
%% Metrics
% TODO: relative error; max_ij |R_ij - I_ij|, R = A_dagger A.
%% Interpretation
% TODO: name the C.1 property (left-invertible: A_dagger A = I).
