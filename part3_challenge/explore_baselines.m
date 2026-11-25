% EXPLORE_BASELINES  Challenge Step 1 - random, strongest, evenly spaced.   Task: C22
% PROVIDED DATA: make_scanner, score_design
%% Setup
% TODO: seeds 1..20+ (at least 20 scanners); D = make_scanner(seed) returns struct with A, w, q, p, side.
% TODO: budget m = 150; M = number of candidate rows = size(D.A,1).
%% Three baselines
% TODO: random selection; strongest rows (largest row sums, A*1); evenly spaced round(linspace(1,M,m)).
%% Scoring
% TODO: J = score_design(D,S) per scanner and strategy (score_design checks exactly m distinct valid indices).
%% Score distributions
% TODO: boxplot / histogram per strategy. Which works best, which fails, and why?
%% Failure case
% TODO: show the sensitivity maps (rows of A) chosen by one failing strategy; explain in matrix terms.
%% Notes
% TODO: note scanners with an unavailable side (D.side) and how each strategy behaves on them.
