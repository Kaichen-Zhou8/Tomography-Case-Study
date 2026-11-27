function A = make_forward(P, Q, D, w)
% MAKE_FORWARD  Build the m-by-n scanner matrix, A_ij = exp(-dist_ij^2 / (2 w^2)).
%   Task: C02     PROVIDED DATA: Aref.A (reference check)
%
%   Inputs
%     P : n-by-2 pixel centers      Q, D : m-by-2 sources / detectors
%     w : blur width in UNIT-SQUARE units (pass w_pixels / p)
%   Output
%     A : m-by-n (sparse at clinical size)
%
%   NO loops over i or j.

%% Ray directions
U = D - Q;
c = sum(Q.*U, 2);

%% Projection parameter tau_ij
tau = (U*P' - c) ./ sum(U.^2, 2);
%% Distance to the closest point on the segment
dist = sqrt(sum((Q + tau.*U - P).^2, 2));
A = exp(-dist.^2 / (2 * w^2));
%% Clinical size only
% TODO: zero entries < 1e-6 and convert to sparse (decide where: here or in a wrapper).
if size(Q, 1) > 1000
    A(A < 1e-6) = 0;
    A = sparse(A);
end
