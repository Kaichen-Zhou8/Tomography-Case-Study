% RUN_E3_PENALTY_CLINICAL  Experiment E3 repeated at clinical size (blurry w).   Task: C13
% PROVIDED DATA: make_phantom (through utils/get_phantom)
% PREDICTION LOG: write R05 BEFORE running.
%% Setup
% TODO: clinical blurry A (sparse); x = get_phantom(64,'shepp'); use reg_recon only (square solves).
%% Sweep and split
% TODO: same lambda sweep, blur/noise split, discrepancy-rule lambda.
%% Save best lambda
% TODO: also find best lambda for clinical SHARP w; store both for E5-E8 scripts.
