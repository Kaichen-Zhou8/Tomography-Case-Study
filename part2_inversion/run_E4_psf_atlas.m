% RUN_E4_PSF_ATLAS  Experiment E4 - point-spread functions (clinical, sharp w).   Task: C14
% PROVIDED DATA: none needed

%%PSF = Point spread function
%%RHO = the rms spread of the point spread function
clear; clc;
setup_project;  % project folders on the path

%% Setup
p = 64;    % clinical image size
[P,Q,D,~] = make_geometry(64,32);   % clinical geometry (m = 6144)
A = make_forward(P,Q,D,0.75/p);  % sparse A, sharp w = 0.75 px
sigma = sum(P.^2, 2);  % sigma_k = ||p_k||^2 (n-by-1)

lams  = [0.1 1 10];  % three penalties
% pixel index k = i + (j-1)p, with i = row from top, j = column from left
pix   = [32 + (32-1)*p, ...    % center (i=32, j=32)
         32 + (1-1)*p,  ...      % mid-edge (i=32, j=1), middle of left edge
          1 + (1-1)*p];         % corner (i=1, j=1), top-left
names = {'center','mid-edge','corner'};

peak = zeros(3,3);   % rows = lambda, cols = position
rho  = zeros(3,3);
PSF  = cell(3,3);   % store PSFs for plotting

%% PSF images
for a = 1:3  % loop over lambdas (not pixels)
    for b = 1:3  % loop over the three positions
        j = pix(b);
        PSF{a,b} = full(reg_recon(A, A(:,j), lams(a)));   % full(): cellfun and imagesc need dense vectors

%% Peak and spread
        psf = PSF{a,b}; 
        peak(a,b) = psf(j);   % R_jj. %%Finds and reads the peak value
        dj  = sigma + sigma(j) - 2*(P*P(j,:)'); % Delta_kj for this column only, %%Finds the squared distance
        rho(a,b) = sqrt(sum(dj .* psf.^2) / sum(psf.^2));% RMS spread, unit-square units, turns it into distance
    end
end

figure;   % atlas: rows = lambda, cols = position
for a = 1:3
    cmax = max(cellfun(@(z) max(z), PSF(a,:)));  % common color scale within each lambda
    cmin = min(cellfun(@(z) min(z), PSF(a,:))); %Finds smallest PSF for the three positions for one of lambda, allows all three in the row to share a common color scale
    for b = 1:3
        subplot(3,3,(a-1)*3+b);
        imagesc(reshape(PSF{a,b},p,p)); axis image off; colormap gray;
        clim([cmin cmax]); colorbar;
        title(sprintf('%s, \\lambda = %g', names{b}, lams(a)));
    end
end
sgtitle('E4: PSF atlas, clinical sharp w');

%% Table
fprintf('%-8s %-10s %-12s %-12s\n','lambda','position','peak R_jj','rho (px)');
for a = 1:3
    for b = 1:3
        fprintf('%-8g %-10s %-12.4f %-12.3f\n', lams(a), names{b}, peak(a,b), rho(a,b)*p);
    end
end
% rho*p converts the spread from unit square units to pixels.