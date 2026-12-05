function [CR, sig, CNR] = detectability(A, lambda, delta, nu, bgmask, y0)
% DETECTABILITY  Contrast recovery, background noise sigma, and CNR.   Task: C16
%   PROVIDED DATA: none needed
%
%   Inputs
%     A, lambda : scanner and penalty         delta  : anomaly n-vector
%     nu        : relative noise level        bgmask : logical n-vector (background region)
%     y0        : (optional) noise reference signal; rms(v) = nu*rms(y0)
%   Outputs
%     CR  = max_j (R delta)_j / a,  a = max(delta)           (1 is perfect)
%     sig = std of entries of A_lambda^dagger v over bgmask, across 10 noise draws
%     CNR = a * CR / sig
%
%   Square solves only (use reg_recon). R*delta = reg_recon(A, A*delta, lambda).
%   Note: CR and sig do not depend on the contrast a; CNR is proportional to a.
%
%   NOISE REFERENCE (documented choice): by default the noise level is set relative to
%   the data of a UNIT-contrast anomaly, y0 = A*(delta/a). This makes sig independent
%   of a. To scale noise to a whole patient instead, pass y0 = A*x1 (also independent of a).

m = size(A,1);                               % number of measurements
a = max(delta);                              % contrast of the anomaly
if nargin < 6 || isempty(y0)
    y0 = A*(delta/a);                        % unit-contrast reference signal
end

%% Contrast recovery
Rd = reg_recon(A, A*delta, lambda);          % R*delta from exact lesion data
CR = max(Rd)/a;                              % peak recovered value / true contrast

%% Background noise
ndraw = 10;                                  % number of noise draws
nb    = nnz(bgmask);                         % number of background pixels
vals  = zeros(nb*ndraw, 1);                  % preallocate collected entries
for d = 1:ndraw                              % loop over draws (not pixels)
    v = nu*norm(y0)/sqrt(m)*randn(m,1);      % same noise model as measure()
    e = reg_recon(A, v, lambda);             % A_lambda^dagger * v
    vals((d-1)*nb+1 : d*nb) = e(bgmask(:));  % keep background entries only
end
sig = std(vals);                             % sigma_bg, pooled over all draws

%% CNR
CNR = a*CR/sig;                              % noise sigmas of contrast
end