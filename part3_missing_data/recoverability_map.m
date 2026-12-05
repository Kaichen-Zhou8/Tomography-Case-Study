function [rmap, Z] = recoverability_map(A, K, lambda)
% RECOVERABILITY_MAP  diag(R_K) as a p-by-p image: how strongly a point source comes back.
%   Task: C19     PROVIDED DATA: none needed
%
%   A_K = A(K,:) (equivalent to S*A with selector S; verify once on a small case).
%   G = A_K' * A_K;   solve (G + lambda I) Z = G;   recoverability = diag(Z).
%
%   Inputs  : A, K (surviving rows), lambda
%   Outputs : rmap (n-vector, reshape for display), Z (optional, n-by-n; clinical n = 4096 is fine)
%   Square solve only; no inverse.
n  = size(A,2);                          % number of pixels
AK = A(K,:);                             % keep only the surviving measurements (same as S*A)
G  = full(AK'*AK);                       % n-by-n Gram matrix, dense for the solve
Z  = (G + lambda*speye(n)) \ G;          % one square solve (G + lambda I) Z = G, no inverse
rmap = full(diag(Z));                    % diag(Z) = diag(R_K), as an n-vector
%% TODO: row selection, Gram matrix, backslash, extract diagonal.
end
