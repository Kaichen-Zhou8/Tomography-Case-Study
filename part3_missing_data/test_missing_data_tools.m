function test_missing_data_tools()
% TEST_MISSING_DATA_TOOLS  Sanity tests for C19.   PROVIDED DATA: none needed

rng(1);                                          % repeatable M1 draws

%% Selector equivalence
[P,Q,D,side] = make_geometry(4,3);               % tiny scanner: p = 4, q = 3, m = 54
A = make_forward(P,Q,D,0.8/4);
m = size(A,1);
K = make_missing_masks('M2', side);              % an example surviving set
S = sparse(1:numel(K), K, 1, numel(K), m);       % explicit selector, rows e_k'
e = norm(A(K,:) - S*A, 'fro');
fprintf('Selector: ||A(K,:) - S*A|| = %g (expect 0)\n', e);
assert(e < 1e-12, 'Selector equivalence failed');

%% Full set
r_all = recoverability_map(A, (1:m)', 1);        % K = all rows
R     = reg_recon(A, A, 1);                      % R = A_lambda^dagger * A
e = norm(diag(R) - r_all);
fprintf('Full set: ||diag(R) - rmap(K=all)|| = %g (expect ~0)\n', e);
assert(e < 1e-10, 'K = all should reproduce the full-scanner map');

%% Masks
% Hand counts for q = 3: each side pair has q^2 = 9 rays.
%   M2 keeps pairs not involving top (2): (1,3),(1,4),(3,4) -> 3*9 = 27
%   M3 keeps only the left-bottom pair (1,4)               -> 9
assert(numel(make_missing_masks('M2', side)) == 27, 'M2 count wrong');
assert(numel(make_missing_masks('M3', side)) == 9,  'M3 count wrong');
[~,~,~,sideC] = make_geometry(64,32);            % clinical labels
mC = size(sideC,1);
f  = 0.5;
nK = numel(make_missing_masks('M1', sideC, f));
fprintf('Masks: M2 = %d (3q^2), M3 = %d (q^2), M1 = %d (about %.0f)\n', ...
    numel(make_missing_masks('M2', sideC)), numel(make_missing_masks('M3', sideC)), nK, (1-f)*mC);
assert(abs(nK - (1-f)*mC) < 5*sqrt(mC*f*(1-f)), 'M1 count too far from (1-f)m');

%% Recoverability vs PSF peak
% On bench, diag(R_K) should equal the PSF value at its own pixel, formed explicitly.
[Pb,Qb,Db,sideb] = make_geometry(16,12);
Ab  = make_forward(Pb,Qb,Db,0.8/16);
Kb  = make_missing_masks('M2', sideb);
AK  = Ab(Kb,:);
Rk  = reg_recon(AK, AK, 1);                      % explicit R_K, column j = PSF at pixel j
rmb = recoverability_map(Ab, Kb, 1);
e = norm(diag(Rk) - rmb);
fprintf('Recoverability: ||diag(R_K) - rmap|| = %g (expect ~0)\n', e);
assert(e < 1e-8, 'Recoverability map does not match explicit PSFs');

disp('All C19 tests passed');
end