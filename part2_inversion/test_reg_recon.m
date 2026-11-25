function test_reg_recon()
% TEST_REG_RECON  Tests (i)-(iii) from Section C.3.   Task: C08
%   PROVIDED DATA: make_phantom (use get_phantom(16,'shepp') as x on the bench scanner)

%% (i) Tiny lambda on bench
% TODO: agrees with your own (A'A)^-1 A' y (formed only for this check) and with pinv(A)*y.

%% (ii) Both forms agree
% TODO: force n-by-n and m-by-m forms on the same bench problem; compare.

%% (iii) PSF columns
% TODO: reg_recon(A, A(:,j), lambda) equals column j of R = A_lambda^dagger A formed explicitly (bench only).

%% Reporting
% TODO: print each test with its tolerance and PASS/FAIL (shown in published output).
end
