function S = choose_measurements(A, m)
%
%   Inputs  : A (M-by-n candidate matrix, one row per candidate), m (budget)
%   Output  : S  exactly m DISTINCT valid row indices
%% Preprocess
A = full(A); 
[M, n] = size(A);
% Input checks
assert(isscalar(m) && m == round(m) && m >= 1, 'm must be a positive integer.');
assert(m <= M, 'Budget m = %d exceeds the number of candidates M = %d.', m, M);
% Row norms ||a_i|| and a mask of usable rows
rnorm = vecnorm(A, 2, 2); % M-by-1
valid = rnorm > 1e-12 * max(rnorm); % rows that see (almost) nothing are not worth a measurement
An = zeros(M, n);
An(valid,:) = A(valid,:) ./ rnorm(valid);
rsum = sum(A, 2);
%Strength vector M*1

S = zeros (m,1);
%initialize chosen indexes S, the single strongest measurement will always be chosen to start off
orthonormal_basis = zeros(n, 0);
[~, S(1)] = max(rsum);
strongest=An(S(1),:)';
[first_direction, orthonormal_basis] = gram_schmidt(strongest, orthonormal_basis);

%initialize orthonormal basis
new_info = ones(M, 1);
new_info = new_info - (An * first_direction).^2;
new_info(~valid) = -Inf;                         
%never pick rows that see nothing
new_info(S(1)) = -Inf;                         
% chosen rows can never be picked again
% new_info(i) = squared length of the part of unit row i orthogonal to the chosen span
% (= sin^2 of the angle between row i and that span; 1 = completely new, 0 = redundant)
num_chosen = 1;

while num_chosen<m
    [largest_new_info, best_row] = max(new_info);
    if largest_new_info <= 1e-11
        break;
    end
    [new_direction, orthonormal_basis] = gram_schmidt(An(best_row,:)', orthonormal_basis);
    if ~any(new_direction)
        new_info(best_row) = -Inf;
        continue;
    end
    num_chosen = num_chosen + 1;
    S(num_chosen) = best_row;
    new_info = new_info - (An * new_direction).^2;
    new_info(S(1:num_chosen)) = -Inf;
    new_info(~valid) = -Inf;

end
if num_chosen < m
    % Fill with the unchosen rows with the most remaining new information, ties by strength
    unchosen = setdiff((1:M)', S(1:num_chosen));
    [~, fill_order] = sortrows([new_info(unchosen), rsum(unchosen)], [-1 -2]);
    S(num_chosen+1:m) = unchosen(fill_order(1:m-num_chosen));
end
assert(numel(S) == m && numel(unique(S)) == m, 'S must contain m distinct indices.');
assert(all(S >= 1 & S <= M & S == round(S)), 'S must be valid row indices of A.');
end

%% Helpers
function [new_direction,new_basis]= gram_schmidt(new_vector,old_basis)
    residual=new_vector;
    for pass = 1:2
        components_along_basis = old_basis' * residual;
        residual = residual - old_basis * components_along_basis;
    end
    residual_length = norm(residual);
    if(residual_length < 1e-11)
        new_direction=zeros(size(residual));
        new_basis=old_basis;
    else
        new_direction = residual / residual_length;
        new_basis = [old_basis, new_direction];
    end
end
