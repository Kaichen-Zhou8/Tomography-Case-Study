function S = choose_measurements(A, m)
% CHOOSE_MEASUREMENTS  Measurement-selection strategy for the class competition.   Task: C23
%   PROVIDED DATA: none by rule (uses only A)
%
%   Inputs  : A (M-by-n candidate matrix, one row per candidate), m (budget)
%   Output  : S  exactly m DISTINCT valid row indices
%
%   START FROM THE INSTRUCTOR'S STUB: keep its name, input order, and any header it provides.
%   Team / members / strategy summary: TODO fill in this comment block.
%
%   RULES (Section D.4)
%     ALLOWED   : row sums, norms, inner products and angles between rows, A*A', and Part I-II tools.
%     FORBIDDEN : phantoms, simulating measurements/reconstructions, calling score_design,
%                 ranking candidate subsets by solving systems.
%     REQUIRED  : < 5 s on one scanner; keep this name and argument order; helpers in this file;
%                 do not tune to one exact lambda / nu / m; handle an unavailable side.

%% Step 0 - Preprocess
% TODO: row norms, normalized rows; avoid building anything larger than M-by-M if M is big.
%% Step 1 - Score or structure the candidates
% TODO: decide the design idea in words first (coverage of pixels, low overlap between chosen rows,
%       balance across sides). Document the idea here.
%% Step 2 - Select
% TODO: pick m distinct indices by your rule (e.g., greedy loop over the m picks is allowed;
%       loops over pixels to build matrices are not).
%% Step 3 - Safety checks
% TODO: exactly m, distinct, within 1..M; deterministic or seeded tie-breaking.
end

%% Helpers (same file)
% TODO: local functions for scoring / overlap updates.
