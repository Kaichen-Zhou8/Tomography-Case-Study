function [P, Q, D, side] = make_geometry(p, q)
% MAKE_GEOMETRY  Pixel centers and all source-detector pairs (Section B.1).
%   Task: C01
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

%% Pixel centers matrix P

x=((1:p)-0.5)/p;
y=1-((1:p)'-0.5)/p;
[X, Y] = meshgrid(x, y);
P = [X(:), Y(:)];

%
%% Boundary detector positions (Change here for a different geometry/strategy)

% For Now I will evenly space the detectors along each side of the unit square
% avoiding the corners. This can be changed later if needed.
interval=((1:q)-0.5)/q; % create q points evenly spaced, avoiding corners
pos_x=[zeros(q,1); interval'; ones(q,1); interval'];
pos_y=[interval'; ones(q,1); interval'; zeros(q,1)];
%[side1; side2; side3; side4] in clockwise order starting from left side
% Now we have to create all pairs of points on different sides. There are 4 sides,
% For each pair of sides, we will take all combinations of the q points on each side. 
% This will give us a total of 6*q^2 pairs.
% we can enumerate the pairs as (1,2), (1,3), (1,4), (2,3), (2,4), (3,4). 
positions_Q=[pos_x, pos_y];
positions_D=positions_Q; 
%for now I will use the same positions for both sources and detectors, 
%all sources and detectors are on the boundary of the unit square.
%Since the pairing will be done with indices.
%it will still be compatiable with an approach where the source and detector positions are different.

%% All pairs on different sides

pairs=[]; % initialize empty pairs matrix
for side1=1:3
    for side2=side1+1:4
        % get the indices of the points on each side
        idx1=((side1-1)*q+1:side1*q);
        M=repmat(idx1,q,1);
        % Matrix M will have q rows and q columns, where each row is the indices of the points on side1, repeated q times.
        %M(:) will then result in a vector which each entry of idx1 is repeated q times. This will be the first column of the pairs matrix.
        idx2=((side2-1)*q+1:side2*q)';
        % The second column of the pairs matrix will be the indices of the points on side2, repeated q times Sequentially.
        % This results in a matrix of size q^2 x 2, where each row is a pair of indices (one from side1 and one from side2).
        side_pairs=[M(:), repmat(idx2,q,1)];
        pairs=[pairs; side_pairs];
        %append the side_pairs to the overall pairs matrix
    end
end
Q=zeros(6*q^2,2);
D=zeros(6*q^2,2);
for i=1:6*q^2
    Q(i,:)=positions_Q(pairs(i,1),:);
    D(i,:)=positions_D(pairs(i,2),:);
end
side = ceil(pairs/q);

%% Self-checks
% Verify matrix shapes and the measurement count.
n = p^2;
m = 6*q^2;
assert(isequal(size(P), [n, 2]), ...
    'P must have size [p^2, 2].');
assert(isequal(size(Q), [m, 2]) && isequal(size(D), [m, 2]), ...
    'Q and D must each have size [6*q^2, 2].');
assert(isequal(size(side), [m, 2]), ...
    'side must have size [6*q^2, 2].');

% Verify detector layout and side labels.
assert(all(P(:,1) >= 0 & P(:,1) <= 1 & P(:,2) >= 0 & P(:,2) <= 1), ...
    'Every pixel center must lie inside the unit square.');
assert(all(Q(:,1) >= 0 & Q(:,1) <= 1 & Q(:,2) >= 0 & Q(:,2) <= 1), ...
    'Every source position must lie on or inside the unit square.');
assert(all(D(:,1) >= 0 & D(:,1) <= 1 & D(:,2) >= 0 & D(:,2) <= 1), ...
    'Every detector position must lie on or inside the unit square.');
assert(all(side >= 1 & side <= 4, 'all'), ...
    'Every endpoint side label must be 1, 2, 3, or 4.');
assert(all(side(:,1) ~= side(:,2)), ...
    'Source-detector pairs must use different sides.');
end
