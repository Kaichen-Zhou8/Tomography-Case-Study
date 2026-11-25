%Testing the creation of pixel center matrix P for p=4
p=4;
x=((1:p)-0.5)/p
y=1-((1:p)'-0.5)/p
[X, Y] = meshgrid(x, y)
P = [X(:), Y(:)]
%Testing boundary detector positions for q=4
q=4;
interval=((1:q)-0.5)/q; % create q points evenly spaced, avoiding corners
pos_x=[zeros(q,1); interval'; ones(q,1); interval']
pos_y=[interval'; ones(q,1); interval'; zeros(q,1)]
%[side1; side2; side3; side4] in clockwise order starting from left side
positions=[pos_x, pos_y]
% Now we have to create all pairs of points on different sides. There are 4 sides,
% For each pair of sides, we will take all combinations of the q points on each side. 
% This will give us a total of 6*q^2 pairs.
% we can enumerate the pairs as (1,2), (1,3), (1,4), (2,3), (2,4), (3,4). 
%I will reduce it to q=2 so it is more manageable to check the output.
q=2;
interval=((1:q)-0.5)/q;
pos_x=[zeros(q,1); interval'; ones(q,1); interval'];
pos_y=[interval'; ones(q,1); interval'; zeros(q,1)];
positions_Q=[pos_x, pos_y];
positions_D=positions_Q; 
%for now I will use the same positions for both sources and detectors,
% since the pairing will be done with indices
%it will still be compatiable with an approach where the source and detector positions are different.
idx=(1:q)'; % indices for side 1
pairs=[]; % initialize empty pairs matrix
for side1=1:3
    for side2=side1+1:4
        % get the indices of the points on each side
        idx1=((side1-1)*q+1:side1*q);
        M=repmat(idx1,q,1);
        % Matrix M will have q rows and q columns, where each row is the indices of the points on side1, repeated q times.
        %M(:) will then result in a vector which each entry of idx1 is repeated q times. This will be the first column of the pairs matrix.
        idx2=((side2-1)*q+1:side2*q)';
        % The second column of the pairs matrix will be the indices of the points on side2, repeated q times Sequentially.
        % This results in a matrix of size q^2 x 2, where each row is a pair of indices (one from side1 and one from side2).
        side_pairs=[M(:), repmat(idx2,q,1)];
        pairs=[pairs; side_pairs];
        %append the side_pairs to the overall pairs matrix
    end
end
disp("Pairs matrix for q=2:");
disp(pairs);
% Checking if pairs matrix has the correct size of 6*q^2 rows and 2 columns and if all entries are unique.
disp("Unique pairs:");
disp(size(unique(pairs,'rows')));
disp("Expected size of pairs matrix: 6*q^2 x 2 = 24 x 2");
disp(size(pairs));
Q=zeros(6*q^2,2);
D=zeros(6*q^2,2);
for i=1:6*q^2
    Q(i,:)=positions_Q(pairs(i,1),:);
    D(i,:)=positions_D(pairs(i,2),:);
end
disp("Source positions Q for q=2:");
disp(Q);
disp("Detector positions D for q=2:");
disp(D);
U=D-Q;
disp("Displacement vectors U for q=2:");
disp(U);
disp(positions_Q);

