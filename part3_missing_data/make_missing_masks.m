function K = make_missing_masks(scenario, side, varargin)
% MAKE_MISSING_MASKS  Surviving-measurement index sets for scenarios M1-M3.   Task: C19
%   PROVIDED DATA: none needed
%
%   Inputs
%     scenario : 'M1' random dropout (varargin{1} = fraction f lost)
%                'M2' blocked top side: drop every measurement with an endpoint on the top
%                'M3' one-sided access: keep only pairs with both detectors on left or bottom
%     side     : m-by-2 side labels from make_geometry (side(ia), side(ib))
%   Output
%     K        : index vector (or logical mask) of surviving rows
%
%   Use logical indexing for M2/M3; no loops over measurements.

%% Side numbering (from make_geometry): 1 = left, 2 = top, 3 = right, 4 = bottom
LEFT = 1;  TOP = 2;  BOTTOM = 4;
m  = size(side,1);                       % number of measurements
ia = side(:,1);                          % side of each source
ib = side(:,2);                          % side of each detector

switch scenario
    case 'M1'                            % random dropout of a fraction f
        f = varargin{1};                 % fraction of measurements lost
        K = find(rand(m,1) >= f);        % keep each row with probability 1-f
    case 'M2'                            % blocked top side
        K = find(~(ia == TOP | ib == TOP));      % drop any ray touching the top
    case 'M3'                            % one-sided access
        okA = (ia == LEFT) | (ia == BOTTOM);     % source on left or bottom
        okB = (ib == LEFT) | (ib == BOTTOM);     % detector on left or bottom
        K = find(okA & okB);                     % keep only left/bottom pairs
    otherwise
        error('Unknown scenario "%s". Use M1, M2 or M3.', scenario);
end
