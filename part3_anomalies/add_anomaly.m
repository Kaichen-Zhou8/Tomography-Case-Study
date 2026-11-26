function X1 = add_anomaly(X0, c, r, a)
% ADD_ANOMALY  Add a disk-shaped lesion to an image.   Task: C15   PROVIDED DATA: none needed
%   Inputs
%     X0 : p-by-p image         c : center [cx cy] in [0,1]^2 (unit-square coords)
%     r  : radius in PIXELS     a : contrast added inside the disk
%   Output
%     X1 : image with delta added
%   Also useful: a variant returning delta as an n-vector (zero except on the disk).

%% Pixel-center coordinates, distance to c, mask distance <= r/p, add a.
p  = size(X0,1);                         % image is pxp 

xc = ((1:p) - 0.5)/p;                    % 1-by-p x-coordinates of pixel centers (by column j)
yc = 1 - ((1:p)' - 0.5)/p;               % p-by-1 y-coordinates of pixel centers (by row i)

d2 = (xc - c(1)).^2 + (yc - c(2)).^2;    % pxp squared distance to c (Expanded)

ru   = r/p;                              % radius converted from pixels to unit square units
mask = d2 <= ru^2;                       % true where the pixel center lies inside the disk
mask = mask | (d2 == min(d2(:)));        % always include the pixel nearest c, so r gives one pixel

X1 = X0 + a*mask;                        % add contrast a on the disk, unchanged elsewhere
end
%x0 is the normal point, x0+δ is the abnormal point, or a lesion. A lesion is an abnormality, this code adds a disked shaped lesion to an image, w
%x1 is the lesion or abormality - Bradley
%This code returns the modified image - Bradley
%image is pxp dimesnions