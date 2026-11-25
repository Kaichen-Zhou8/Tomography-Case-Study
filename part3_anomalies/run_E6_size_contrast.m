% RUN_E6_SIZE_CONTRAST  Experiment E6 - how small, how subtle.   Task: C18
% PROVIDED DATA: make_phantom (through utils/get_phantom) for the background mask
% PREDICTION LOG: write R06 BEFORE running.
%% Setup
% TODO: X0 = get_phantom(64,'shepp'); bgmask from phantom_regions.
%% Grid
% TODO: lambda = 10; sharp and blurry; r in {1,2,3,5} px; a in {0.05, 0.1, 0.2}.
%% Efficiency note
% TODO: compute CR and sigma_bg once per (w, r); get CNR for each a by scaling.
%% Result table
% TODO: CNR grid per w; highlight CNR >= 4; report smallest and faintest detectable anomaly.
%% Interpretation
% TODO: what happens to a feature narrower than the PSF.
