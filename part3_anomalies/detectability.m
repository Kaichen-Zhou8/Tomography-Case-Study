function [CR, sig, CNR] = detectability(A, lambda, delta, nu, bgmask, y0)
% DETECTABILITY  Contrast recovery, background noise sigma, and CNR.   Task: C16
%   PROVIDED DATA: none needed
%
%
%   Square solves only (use reg_recon). R*delta = reg_recon(A, A*delta, lambda).



m = size(A,1);   % number of measurements
a = max(delta);    % contrast of the anomaly
if nargin < 6 || isempty(y0)
    y0 = A*(delta/a);  % unit-contrast reference
end

%% Contrast recovery
Rd = reg_recon(A, A*delta, lambda); % R*delta from exact lesion data
CR = max(Rd)/a;  % peak recovered value / true contrast

%% Background noise
ndraw = 10;  % number of noise draws
nb    = nnz(bgmask);  % number of background pixels
vals  = zeros(nb*ndraw, 1);  % preallocate collected entries
for d = 1:ndraw 
    v = nu*norm(y0)/sqrt(m)*randn(m,1);  % same noise model as measure()
    e = reg_recon(A, v, lambda);    % A_lambda^dagger * v
    vals((d-1)*nb+1 : d*nb) = e(bgmask(:));  % keep background entries only
end
sig = std(vals);   

%% CNR
CNR = a*CR/sig;  % noise sigmas of contrast
end