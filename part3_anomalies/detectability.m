function [CR, sig, CNR] = detectability(A, lambda, delta, nu, bgmask)
% DETECTABILITY  Contrast recovery, background noise sigma, and CNR.   Task: C16
%   PROVIDED DATA: none needed
%
%   Inputs
%     A, lambda : scanner and penalty         delta  : anomaly n-vector
%     nu        : relative noise level        bgmask : logical n-vector (background region)
%   Outputs
%     CR  = max_j (R delta)_j / a,  a = max(delta)           (1 is perfect)
%     sig = std of entries of A_lambda^dagger v over bgmask, across 10 noise draws
%     CNR = a * CR / sig
%
%   Square solves only (use reg_recon). R*delta = reg_recon(A, A*delta, lambda).
%   Note: CR and sig do not depend on the contrast a; CNR is proportional to a.

%% Contrast recovery
% TODO: reconstruct exact data A*delta.
%% Background noise
% TODO: 10 draws of v at relative level nu (relative to the signal you define - document it),
%       reconstruct v alone, collect background entries, take std.
%% CNR
% TODO: combine.
end
