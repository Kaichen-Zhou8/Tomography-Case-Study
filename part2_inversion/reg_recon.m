function xh = reg_recon(A, y, lambda)
% REG_RECON  Regularized reconstruction xhat = A_lambda^dagger * y.
%   Task: C07     PROVIDED DATA: none needed
%
%   Solves argmin ||A x - y||^2 + lambda ||x||^2 with ONE square solve:
%     n <= m :  (A'A + lambda I) x = A' y         (n-by-n)
%     m <  n :  x = A' * ((A A' + lambda I) \ y)    (m-by-m)
%
%   Rules: no inv, no pinv, no svd. Backslash on the square system only.
%   Must accept sparse A (clinical) and a matrix Y of several columns if convenient.
%
%   Inputs  : A (m-by-n), y (m-vector), lambda > 0
%   Output  : xh (n-vector)

%% Choose the smaller system
% TODO: compare m and n; build the corresponding square matrix.
%
%% Solve
% TODO: backslash; map back to x if using the m-by-m form.
end
