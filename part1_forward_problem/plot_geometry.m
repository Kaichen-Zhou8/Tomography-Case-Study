function plot_geometry(geometry, idx)
%PLOT_GEOMETRY Plots the geometry of the tomography problem.
%   Inputs:
%     geometry : structure containing the geometry information (P, Q, D, side)
%     idx      : index of part of the geometry to plot (optional)
    if nargin < 2 || isempty(idx)
        idx = 1:size(geometry.Q,1);            % default: all measurements
    end
    figure; 
    hold on; 
    axis equal;
        % measurement lines: columns of the 2 x k matrices are individual lines
    plot([geometry.Q(idx,1) geometry.D(idx,1)]', [geometry.Q(idx,2) geometry.D(idx,2)]', ...
         'Color', [0.2 0.4 0.8 0.15]);          % last value = transparency

    % unit square outline
    plot([0 1 1 0 0], [0 0 1 1 0], 'k', 'LineWidth', 1.5);

    % boundary points (each point acts as a source for some pairs and a
    % detector for others, so Q and D share locations)
    scatter(geometry.Q(idx,1), geometry.Q(idx,2), 30, 'r', 'filled');
    scatter(geometry.D(idx,1), geometry.D(idx,2), 30, 'b', 'filled', 'Marker', 's');

    xlim([-0.05 1.05]); ylim([-0.05 1.05]);
    xlabel('x'); ylabel('y');
    title(sprintf('%d measurements', numel(idx)));
    legend({'', 'Sources', 'Detectors'}, 'Location', 'eastoutside');
end