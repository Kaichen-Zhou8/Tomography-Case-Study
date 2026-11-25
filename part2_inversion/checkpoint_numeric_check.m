% CHECKPOINT_NUMERIC_CHECK  Numerical verification of the hand checkpoint (Section C.3 test iv).
% Task: C09 (needs your hand work R02 / R03 for comparison)
% PROVIDED DATA: none needed

%% 2x2 example
% TODO: rays add pixels they cross: y1 = top row, y2 = bottom row, y3 = left column.
% TODO: enter A (3 x 4), g = (1,-1,-1,1).

%% (a)-(b) A*e1 and A*g = 0
% TODO: compare with hand answers.

%% (c) Pseudo-inverse and PSF
% TODO: A_dagger from the given (A*A')^-1; check A*A_dagger = I and A_dagger*A ~= I.
% TODO: PSF at pixel 1 as a 2x2 image.

%% (d)-(f) Penalty version, lambda = 1
% TODO: xhat_lambda for y = A*e1 via reg_recon; compare residual and norm with the pseudo-inverse answer.
