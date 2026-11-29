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
if size(A, 2) <= size(A, 1)
    A_inv=(A'*A + lambda*eye(size(A,2)))\A';
    xh=A_inv*y;
else
    A_inv=A*(A*A' + lambda*eye(size(A,1)))^(-1);
    xh=A_inv*y;
end
