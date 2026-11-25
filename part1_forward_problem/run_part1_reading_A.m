% RUN_PART1_READING_A  Part I results script (publish this).
% Tasks: C04, C05, C06     Report: Section B.3 deliverables
% PROVIDED DATA: make_phantom for section 5; everything else needs only A.

%% Part I - Setup
% TODO: build geometry and A for Bench (sharp 0.8 px, blurry 2 px) and Clinical (sharp 0.75, blurry 3).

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
