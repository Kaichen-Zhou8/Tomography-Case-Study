function X = make_phantom(p)
%   Layout: bright skull ring (1.0), brain tissue (~0.2, so an anomaly of
%   contrast 0.1 is a 50% change as in Section D.1), two dark ventricles
%   (~0.0), and small low-contrast features (~0.3).
%
%   Conventions (Section B.1): pixel (i,j), row i from the top, column j
%   from the left; center ((j-1/2)/p, 1-(i-1/2)/p); x = X(:).
%
%   Input   p : image side length (e.g. 16 or 64)
%   Output  X : p-by-p image

    if ~(isscalar(p) && p >= 1 && p == round(p))
        error('p must be a positive integer.');
    end

    %% Ellipse table, in [-1,1]^2 coordinates (additive intensities)
    %   columns: A (intensity added), a (x semi-axis), b (y semi-axis),
    %            x0, y0 (center), phi (rotation, degrees)
    E = [ ...
         1.00   0.690   0.920    0.000    0.000    0;    % skull (outer)
        -0.80   0.640   0.850    0.000   -0.0184   0;    % brain (cuts skull to a ring)
        -0.20   0.110   0.310    0.220    0.000  -18;    % right ventricle
        -0.20   0.160   0.410   -0.220    0.000   18;    % left ventricle
         0.10   0.210   0.250    0.000    0.350    0;    % large low-contrast feature
         0.10   0.046   0.046    0.000    0.100    0;    % small feature
         0.10   0.046   0.046    0.000   -0.100    0;    % small feature
         0.10   0.046   0.023   -0.080   -0.605    0;    % small feature
         0.10   0.023   0.023    0.000   -0.606    0;    % small feature
         0.10   0.023   0.046    0.060   -0.605    0];   % small feature

    %% Fine grid (supersampled so p = 16 does not look jagged)
    ss = 4;                          % subsamples per pixel side
    pf = p * ss;
    xf = ((1:pf)  - 0.5) / pf;       % 1-by-pf, left to right
    yf = 1 - ((1:pf)' - 0.5) / pf;   % pf-by-1, top to bottom
    u  = 2*xf - 1;                   % map unit square to [-1,1]
    v  = 2*yf - 1;

    %% Accumulate ellipses (loop is over the 10 ellipses, not pixels)
    Xf = zeros(pf, pf);
    for k = 1:size(E, 1)
        A = E(k,1);  a = E(k,2);  b = E(k,3);
        x0 = E(k,4); y0 = E(k,5); ph = deg2rad(E(k,6));

        du = u - x0;                 % 1-by-pf
        dv = v - y0;                 % pf-by-1
        s  =  du*cos(ph) + dv*sin(ph);   % implicit expansion -> pf-by-pf
        t  = -du*sin(ph) + dv*cos(ph);
        inside = (s/a).^2 + (t/b).^2 <= 1;

        Xf = Xf + A * inside;
    end
    Xf = min(max(Xf, 0), 1);

    %% Average each ss-by-ss block back to p-by-p
    X = reshape(mean(mean(reshape(Xf, ss, p, ss, p), 1), 3), p, p);
end