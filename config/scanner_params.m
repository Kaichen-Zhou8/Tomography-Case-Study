function S = scanner_params(name, blur)
% SCANNER_PARAMS  Constants for the two scanners in the assignment.
%   S = SCANNER_PARAMS('bench','sharp') etc.
%
%   Inputs
%     name : 'bench' or 'clinical'
%     blur : 'sharp' or 'blurry'
%   Output
%     S    : struct with fields p, n, q, m, w_pixels, w_unit, sparse_threshold
%
%   Values to encode (from Section B.1):
%     Bench    p=16, n=256,  q=12, m=864,  w = 0.8 / 2 pixels
%     Clinical p=64, n=4096, q=32, m=6144, w = 0.75 / 3 pixels
%   w in the unit square is w_pixels / p.
%   Clinical: entries of A below 1e-6 are set to zero; A stored sparse.
%
% Task: C01
% PROVIDED DATA: none needed

%% TODO: fill in the table above and derive n = p^2, m = 6*q^2.
end
