% RUN_PART1_READING_A  Part I results script (publish this).
% Tasks: C04, C05, C06     Report: Section B.3 deliverables
% PROVIDED DATA: make_phantom for section 5; everything else needs only A.
clear; clc; close all;
%% Part I - Setup
% Building geometry and A for Bench (sharp 0.8 px, blurry 2 px) and Clinical (sharp 0.75, blurry 3).
bench=make_geometry(16, 12); % p = 16, q = 12
% Contents are [P, Q, D, side] for a geometry, access with bench.P, bench.Q, etc.
%16*16 = 256 pixels, 12*4 = 48 sources, 48 detectors, 6*12^2 = 864 measurements
clinical=make_geometry(64, 24); % p = 64, q = 24
%64*64 = 4096 pixels, 24*4 = 96 sources, 96 detectors, 6*24^2 = 3456 measurements
plot_geometry(bench); % plot the bench geometry
plot_geometry(clinical, 1:10); % plot first 10 measurements of clinical geometry
%% 1. Clinical sensitivity maps (rows of A)  [C05]
% TODO: for sharp and blurry w, show four rows each as p-by-p images:
%       a short ray near a corner and a long ray through the center (+2 more of your choice).
% TODO: use a common color scale when comparing sharp vs blurry.

%% 2. Clinical coverage map (A' * 1)  [C05]
% TODO: image of the coverage map for sharp and blurry.

%% 3. Bench point-source responses (columns of A)  [C06]
% TODO: plot A*e_j for a center pixel and a corner pixel, sharp and blurry.

%% 4. Bench overlap: mean cosine of angle between rows  [C06]
% TODO: normalize rows, form the Gram matrix, average over i ~= k WITHOUT loops.
% TODO: report for sharp and blurry; write one sentence on what a large mean
%       cos(theta) says about new information per extra measurement.

%% 5. Phantom at p = 16 and p = 64  [C04] [phantom]
% TODO: get_phantom(16,'shepp'), get_phantom(64,'shepp'); show both.
% TODO: confirm x = X(:) ordering with a reshape round-trip test.
% TODO: note what only p = 64 reveals (small low-contrast features).
% TODO (optional): repeat with 'brain'.
%% C04: Shepp-Logan phantom at p = 16 and p = 64
figure;                                              % new figure, captured by publish
subplot(1,2,1);                                      % left panel: bench size
imagesc(make_phantom(16));                   % show the 16-by-16 phantom.    Removed Shepp - Bradley
axis image; colormap gray; colorbar;                 % square pixels, grayscale, intensity key
title('Shepp-Logan, p = 16');
subplot(1,2,2);                                      % right panel: clinical size
imagesc(make_phantom(64));                   % show the 64-by-64 phantom
axis image; colormap gray; colorbar;
title('Shepp-Logan, p = 64');    %Works when the code is ran as a section (generates 2 graphs on matlab) - Bradley