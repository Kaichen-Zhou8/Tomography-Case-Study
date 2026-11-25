function R = phantom_regions(X0, c, r)
% PHANTOM_REGIONS  Logical masks derived from the phantom, for anomaly placement and noise statistics.
%   Tasks: C17, C18, C20 (Section D.1 bgmask, 'brain region')
%   PROVIDED DATA: make_phantom (via get_phantom)
%
%   Inputs
%     X0 : p-by-p phantom
%     c, r : (optional) anomaly center [cx cy] in [0,1]^2 and radius in pixels, to exclude from background
%   Output struct R (each field an n-vector logical, column-stacked like x = X(:))
%     R.brain   : pixels inside the brain tissue (valid places to put an anomaly)
%     R.skull   : bright outer ring
%     R.bg      : background region for sigma_bg (tissue away from the anomaly and from edges)
%
%   Defined from pixel VALUES / pixel-center distances only; no loops over pixels.

%% Region thresholds
% TODO: choose and document tissue-level thresholds from the phantom values.
%% Exclusions
% TODO: remove a margin around the anomaly (and around the skull) from R.bg.
end
