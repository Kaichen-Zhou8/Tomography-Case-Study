% RUN_E4_PSF_ATLAS  Experiment E4 - point-spread functions (clinical, sharp w).   Task: C14
% PROVIDED DATA: none needed
% PREDICTION LOG: write R05 BEFORE running.

%% Setup
% TODO: lambda in {0.1, 1, 10}; pixels: center, mid-edge, corner.
%% PSF images
% TODO: PSF_j = reg_recon(A, A(:,j), lambda), shown as p-by-p images (common color scale per lambda).
%% Peak and spread
% TODO: peak R_jj = PSF_j(j).
% TODO: rho_j = sqrt( sum_k Delta_kj R_kj^2 / sum_k R_kj^2 ), Delta_kj = sigma_k + sigma_j - 2 p_k.p_j,
%       sigma_k = ||p_k||^2 -- compute per column j; do NOT form the full n-by-n Delta unless memory allows.
%% Table
% TODO: 9 rows (3 lambdas x 3 positions): peak, rho.
