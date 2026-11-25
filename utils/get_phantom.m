function [X, x] = get_phantom(p, kind)
% GET_PHANTOM  The single access point for the provided phantom images.
%   Tasks: C04 and every experiment that needs x
%   PROVIDED DATA: make_phantom
%
%   Inputs
%     p    : image side length (16 or 64)
%     kind : 'shepp' (default) or 'brain' (optional real CT slice)
%   Outputs
%     X : p-by-p image from make_phantom(p, kind)
%     x : X(:), the stacked n-vector (n = p^2)
%
%   Keep ALL phantom calls here so a kind or scaling change happens in one place.

%% TODO: default kind, validate p, call make_phantom, build x = X(:).
%% TODO: confirm the value range and the tissue level (needed to interpret contrast a = 0.1).
end
