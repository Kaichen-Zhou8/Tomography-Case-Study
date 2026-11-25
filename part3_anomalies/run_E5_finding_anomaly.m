% RUN_E5_FINDING_ANOMALY  Experiment E5 (clinical, sharp w, nu = 0.01).   Task: C17
% PROVIDED DATA: make_phantom (through utils/get_phantom)
% PREDICTION LOG: write R06 BEFORE running.
%% Setup
% TODO: [X0, x0] = get_phantom(64,'shepp'); regions = phantom_regions(X0, c, r).
% TODO: place the anomaly (r = 3 px, a = 0.1) inside regions.brain; x1 = x0 + delta.
%% Three-panel figure
% TODO: x1; reconstruction of y1 = A x1 + v at your best lambda (from E3); anomaly's own image R*delta.
%% Table over lambda
% TODO: lambda in {0.1, 1, 10, 100, 1000}: CR, sigma_bg (bgmask = regions.bg), CNR.
%% Prediction check
% TODO: does the error-minimizing lambda also maximize CNR? Note what CNR cannot tell about the picture.
