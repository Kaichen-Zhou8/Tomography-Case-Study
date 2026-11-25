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
% TODO: U = D - Q;  c = sum(Q.*U, 2).
%
%% Projection parameter tau_ij
% TODO: numerators U*P' - c; divide row i by ||u_i||^2; clamp to [0,1].
%
%% Distance to the closest point on the segment
% TODO: closest point s_i + tau_ij u_i; dist_ij via implicit expansion.
%
%% Gaussian sensitivity
% TODO: exp(-dist.^2 / (2 w^2)).
%
%% Clinical size only
% TODO: zero entries < 1e-6 and convert to sparse (decide where: here or in a wrapper).
%       Avoid building a dense 6144 x 4096 intermediate if memory is tight.
end
