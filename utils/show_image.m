function show_image(v, p, ttl, clim)
% SHOW_IMAGE  Display an n-vector as a p-by-p image with colorbar.
%   Handles the column-stacking convention x = X(:)  (pixel (i,j) <-> k = i + (j-1)p).
%   Inputs
%     v    : n-vector (image, sensitivity row, coverage map, PSF, recoverability map, ...)
%     p    : image side length
%     ttl  : title string (optional)
%     clim : [lo hi] common color scale (optional, needed for side-by-side comparisons)
% PROVIDED DATA: none needed
v = reshape(v, p, p);   % column-stacked to 2D image
imagesc(v);             % display as image
axis image off;         % square pixels, hide axes
colormap gray;          % grayscale
if nargin > 3 && ~isempty(clim)
    caxis(clim);        % common color scale for fair comparison
end
colorbar;               % show color scale
if nargin > 2 && ~isempty(ttl)
    title(ttl);
end
end
