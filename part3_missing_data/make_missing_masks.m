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

%% TODO: one branch per scenario; document which side number is 'top', 'left', 'bottom'.
end
