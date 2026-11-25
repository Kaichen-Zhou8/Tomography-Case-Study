function [y, v] = measure(A, x, nu)
% MEASURE  Simulate noisy data y = A x + v with rms(v) = nu * rms(A x).
%   Task: C03     PROVIDED DATA: none needed
%
%   Inputs  : A (m-by-n), x (n-vector), nu (relative noise level; 0 = exact)
%   Outputs : y (m-vector), v (noise actually added)
%
%   Noise model from Section B.1:
%     v = nu * norm(y0)/sqrt(m) * randn(m,1),  y0 = A x

%% TODO: compute y0, scale noise, return y = y0 + v (v = 0 when nu = 0).
end
