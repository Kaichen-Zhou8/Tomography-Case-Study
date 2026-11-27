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

% The original distance line, dist = sqrt(sum((Q + tau.*U - P).^2, 2)), would mix
% arrays which the shapes did not match: tau is m-by-n Q and U are mx2 and P is
% nx2. It caused an incompatible sizes error, it would also have given
% one number per row when the formula needs a distance for every measurement/pixel pair.

% The fix computes the x and y differences separately dx and dy. Each one combines a
% row of pixel coordinates with columns of source coordinates and tau  every
% piece expands to an mxn matrix, and dx.^2 + dy.^2 gives the squared distance
% for every pair at once.
%

%% Ray directions
U = D - Q;
c = sum(Q.*U, 2);

%% Projection parameter tau_ij
tau = (U*P' - c) ./ sum(U.^2, 2);
tau = min(1, max(0, tau));   % Bounds it
%% Distance to the closest point on the segment
dx = P(:,1)' - Q(:,1) - tau.*U(:,1);   % m-by-n dx and dy stand for difference in x and y distance
dy = P(:,2)' - Q(:,2) - tau.*U(:,2);   % m-by-n
dist2 = dx.^2 + dy.^2; %pythagoerom thereom for combinded difference in distance
A = exp(-dist2.^2 / (2 * w^2));
%% Clinical size only
% TODO: zero entries < 1e-6 and convert to sparse (decide where: here or in a wrapper).
if size(Q, 1) > 1000
    A(A < 1e-6) = 0;
    A = sparse(A);
end
