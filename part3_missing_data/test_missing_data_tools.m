function test_missing_data_tools()
% TEST_MISSING_DATA_TOOLS  Sanity tests for C19.   PROVIDED DATA: none needed
%% Selector equivalence
% TODO: on a tiny scanner, S*A equals A(K,:) with S built explicitly.
%% Full set
% TODO: K = all rows reproduces the full-scanner recoverability map.
%% Masks
% TODO: M2 and M3 counts match a hand count on a tiny q; M1 keeps (1-f)*m rows.
%% Recoverability vs PSF peak
% TODO: diag(R_K) equals the peak values of explicitly formed PSFs on bench.
end
