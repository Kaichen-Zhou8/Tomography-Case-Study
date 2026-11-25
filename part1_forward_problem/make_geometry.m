function [P, Q, D, side] = make_geometry(p, q)
% MAKE_GEOMETRY  Pixel centers and all source-detector pairs (Section B.1).
%   Task: C01     DATA: independent
%
%   Inputs
%     p : pixels per side           (n = p^2)
%     q : detectors per side        (4 sides)
%   Outputs
%     P    : n-by-2, row k = center of pixel k, k = i + (j-1)p,
%            center = ((j-1/2)/p, 1 - (i-1/2)/p)
%     Q    : m-by-2, source positions s_i   (rows)
%     D    : m-by-2, detector positions d_i (rows)
%     side : m-by-2, side label (1..4) of each endpoint of measurement i
%            (needed later for M2/M3: side(ia), side(ib))
%
%   Every pair on DIFFERENT sides is measured: m = 6*q^2.

%% Pixel centers
% TODO: build P without looping over pixels (use meshgrid / column-major order).

%
%% Boundary detector positions
% TODO: q points per side on the unit square boundary (decide and document
%       placement, e.g. evenly spaced and not on corners; must match Aref.A once released).
%
%% All pairs on different sides
% TODO: enumerate side pairs (4 choose 2 = 6) x (q x q) points -> m = 6q^2 rows.
%
%% Self-checks
% TODO: assert size(P)=[n 2], size(Q)=size(D)=[m 2], m = 6q^2.
end
