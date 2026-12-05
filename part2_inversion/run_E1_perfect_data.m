% RUN_E1_PERFECT_DATA  Experiment E1 - exact data, exact pseudo-inverse (bench).   Task: C10
% PROVIDED DATA: make_phantom (through utils/get_phantom)
% PREDICTION LOG: write R04 BEFORE running.
%   Prediction: (write your 1-2 sentences here before running)

clear; clc;

%% Setup
p  = 16;                                  % bench image size (n = 256)
x  = make_phantom(p);                     % phantom image (your make_phantom takes only p)
x  = x(:);                                % stack columns into n-by-1
nu = 0;                                   % perfect data: no noise
[P,Q,D,~] = make_geometry(16,12);         % bench geometry (m = 864)
n  = size(P,1);                           % number of pixels

widths = [0.8 2.0];                       % sharp, blurry, in pixels
tags   = {'sharp','blurry'};
relerr = zeros(1,2);                      % storage for results
maxdev = zeros(1,2);

%% Reconstruction
for k = 1:2                               % loop over the two scanners, not pixels
    A  = make_forward(P,Q,D,widths(k)/p); % w converted to unit-square units
    y  = measure(A,x,nu);                 % nu = 0 gives y = A*x exactly
    Ap = pinv(A);                         % exact A-dagger (allowed on bench only)
    xhat = Ap*y;                          % xhat = A_dagger * (A x)

%% Metrics
    relerr(k) = norm(xhat - x)/norm(x);           % relative error
    R         = Ap*A;                             % R = A_dagger * A (n-by-n)
    maxdev(k) = max(abs(R - eye(n)),[],'all');    % max_ij |R_ij - I_ij|
end

fprintf('E1: perfect data, bench\n');
fprintf('%-8s %-14s %-14s\n','w','rel. error','max|R-I|');
for k = 1:2
    fprintf('%-8s %-14.3e %-14.3e\n', tags{k}, relerr(k), maxdev(k));
end

%% Interpretation
% Property (C.1): if the columns of A are linearly independent (A is left-invertible),
% then A_dagger*A = I, so xhat = A_dagger*(A x + 0) = x and R = I. With exact data the
% error is zero up to roundoff. If blurry is noticeably worse, the columns are nearly
% dependent (heavy overlap, see mean cos(theta) in C06), so pinv's numerical tolerance
% limits accuracy; this sets up E2, where noise is amplified by A_dagger.