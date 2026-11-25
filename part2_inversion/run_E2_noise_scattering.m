% RUN_E2_NOISE_SCATTERING  Experiment E2 - noise vs. scattering (bench).   Task: C11
% PROVIDED DATA: make_phantom (through utils/get_phantom)
% PREDICTION LOG: write R04 BEFORE running.

%% Setup
% TODO: sharp / blurry x nu in {0.001, 0.01, 0.05}; 20 noise draws each.
%% Table
% TODO: mean relative error of A_dagger*y and amplification (error / nu).
%% Failed reconstruction
% TODO: one image where noise destroys the pseudo-inverse reconstruction.
%% Rule of thumb
% TODO: compare error ||A_dagger v|| with rms(v) * ||A_dagger||_F for each case.
%% Interpretation notes
% TODO: why the rule holds (inner products of rows of A_dagger with v) and why Part I
%       overlaps make ||A_dagger|| much larger for large w.
