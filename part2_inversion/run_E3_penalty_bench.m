
% PROVIDED DATA: make_phantom (through utils/get_phantom)


clear; clc;
setup_project;  % project folders on the path
rng(1);    % repeatable published output

%% Sweep
p  = 16;  nu = 0.01;    % bench size, 1% noise
x  = make_phantom(p);  x = x(:);    % your make_phantom takes only p
[P,Q,D,~] = make_geometry(16,12);   % bench geometry (m = 864)
lams   = 10.^(-3:3);    % 1e-3 ... 1e3, decades
nL     = numel(lams);
widths = [0.8 2.0];  tags = {'sharp','blurry'};
nd = 5;     % noise draws per lambda


for k = 1:2    % loop over sharp / blurry
    A  = make_forward(P,Q,D,widths(k)/p);
    y0 = A*x;    % exact data
    err = zeros(nL,1); blur = zeros(nL,1); noise = zeros(nL,1); resid = zeros(nL,1);
    for i = 1:nL    % loop over lambda values
        e = zeros(nd,1); nz = zeros(nd,1); rs = zeros(nd,1);
        for d = 1:nd    % loop over noise draws
            [y,v] = measure(A,x,nu);
            xh    = reg_recon(A,y,lams(i));
            e(d)  = norm(xh - x)/norm(x);  % total relative error
            nz(d) = norm(reg_recon(A,v,lams(i)))/norm(x); % noise part ||A_lam^+ v||
            rs(d) = norm(A*xh - y);  % residual
        end
        err(i)   = mean(e);  noise(i) = mean(nz);  resid(i) = mean(rs);
        blur(i)  = norm(reg_recon(A,y0,lams(i)) - x)/norm(x);   % blur part, exact data
    end

    figure;     % log-axis plot of relative error
    loglog(lams, err, 'o-'); grid on;
    xlabel('\lambda'); ylabel('relative error');
    title(['E3 U-curve, ' tags{k}]);

%% Three reconstructions

    [~,ib] = min(err);  % lambda that minimizes the true error
    sel = [1, ib, nL];  % too small / about right / too large
    [y,~] = measure(A,x,nu);  % one noisy data set for the images
%{
    if k == 1
        figure;
        tiledlayout(2,3,'TileSpacing','compact','Padding','compact');
    end
    labels = {'too small', 'about right', 'large'};
    for s = 1:3
        nexttile((k-1)*3+s);
        imagesc(reshape(reg_recon(A,y,lams(sel(s))),p,p));
        axis image off; colormap gray;
        cb = colorbar;
        cb.FontSize = 12;
        title(labels{s},'FontSize',16);
    end

    if k == 2
        exportgraphics(gcf, 'recon_e3.pdf', 'ContentType', 'vector');
    end
%}

    
    


%% Blur-noise split (use linearity)

    figure;
    loglog(lams, blur, 'o-', lams, noise, 's-'); grid on;
    legend('blur ||A_\lambda^\dagger y_0 - x||','noise ||A_\lambda^\dagger v||','Location','best');
    xlabel('\lambda'); ylabel('relative size');
    title(['Blur / noise split, ' tags{k}]);

%% Choosing lambda without knowing x
    vnorm = nu*norm(y0);  % expected ||v|| (rms(v) = nu*rms(y0), m entries)
    idisc = find(resid <= vnorm, 1, 'last');  % largest lambda with residual <= ||v||
    if isempty(idisc), idisc = 1; end
    fprintf('%s: ||v|| ~ %.4f\n', tags{k}, vnorm);
    fprintf('%s: best lambda (true error) = %g (err %.3f); discrepancy lambda = %g (err %.3f)\n', ...
        tags{k}, lams(ib), err(ib), lams(idisc), err(idisc));
    fprintf('%s residuals: %s\n', tags{k}, mat2str(resid',3));

    %% For purposes of the report, I've moved E3 penalty_clinical code here as a duplicate so I can consolidate the figures.

    %{
    p  = 64;  nu = 0.01;  % clinical size, 1% noise
    x  = make_phantom(p);  x = x(:); % make_phantom takes only p
    [P,Q,D,~] = make_geometry(64,32);   % clinical geometry (m = 6144)
    lams   = 10.^(-3:3);  nL = numel(lams);  % 1e-3 ... 1e3, decades
    widths = [3.0 0.75];  % blurry first (required), then sharp
    tags   = {'blurry','sharp'};
    nd     = 2;    % noise draws; raise toward 5 once it runs
    best   = struct();    % stores best lambdas for later scripts

    %% Sweep and split
    for k = 1:2  % loop over blurry / sharp
        A  = make_forward(P,Q,D,widths(k)/p); % sparse A, entries < 1e-6 zeroed
        y0 = A*x; % exact data
        err = zeros(nL,1); blur = zeros(nL,1); noise = zeros(nL,1); resid = zeros(nL,1);
        for i = 1:nL  % loop over lambda values
            e = zeros(nd,1); nz = zeros(nd,1); rs = zeros(nd,1);
            for d = 1:nd   % loop over noise draws
                [y,v] = measure(A,x,nu);
                xh    = reg_recon(A,y,lams(i));  % one square solve
                e(d)  = norm(xh - x)/norm(x);   % total relative error
                nz(d) = norm(reg_recon(A,v,lams(i)))/norm(x);  % noise part
                rs(d) = norm(A*xh - y);   % residual
            end
            err(i) = mean(e);  noise(i) = mean(nz);  resid(i) = mean(rs);
            blur(i) = norm(reg_recon(A,y0,lams(i)) - x)/norm(x); % blur part (exact data)
        end

        [~,ib] = min(err);    % lambda minimizing true error
        vnorm  = nu*norm(y0);     % expected ||v||
        idisc  = find(resid <= vnorm, 1, 'last');  % discrepancy-rule lambda
        if isempty(idisc), idisc = 1; end

        best.(tags{k}).lambda_true = lams(ib);
        best.(tags{k}).lambda_disc = lams(idisc);
        best.(tags{k}).lams = lams;  best.(tags{k}).err = err;
        fprintf('%s: best lambda = %g (err %.3f); discrepancy lambda = %g (err %.3f)\n', ...
            tags{k}, lams(ib), err(ib), lams(idisc), err(idisc));

        figure;   % U-curve
        loglog(lams, err, 'o-'); grid on;
        xlabel('\lambda'); ylabel('relative error');
        title(['Clinical U-curve, ' tags{k}]);

        figure;   % blur / noise split
        loglog(lams, blur, 'o-', lams, noise, 's-'); grid on;
        legend('blur','noise','Location','best');
        xlabel('\lambda'); ylabel('relative size');
        title(['Clinical blur / noise split, ' tags{k}]);
    %}
  
    if k == 1
        figure;
        tiledlayout(1,2);
        axBench = nexttile;
        hold(axBench, 'on'); grid(axBench, 'on');
        set(axBench, 'XScale', 'log', 'FontSize', 20, ...
            'XTick', lams, 'XTickLabel', arrayfun(@(e) sprintf('10^{%d}', e), -3:3, 'UniformOutput', false));
        xlabel(axBench, '\lambda', 'FontSize', 24);
        ylabel(axBench, 'relative error', 'FontSize', 24);
        title(axBench, 'Bench', 'FontSize', 26);

        axClinical = nexttile;
        hold(axClinical, 'on'); grid(axClinical, 'on');
        set(axClinical, 'XScale', 'log', 'FontSize', 20, ...
            'XTick', lams, 'XTickLabel', arrayfun(@(e) sprintf('10^{%d}', e), -3:3, 'UniformOutput', false));
        xlabel(axClinical, '\lambda', 'FontSize', 24);
        ylabel(axClinical, 'relative error', 'FontSize', 24);
        title(axClinical, 'Clinical', 'FontSize', 26);
    end

    if strcmp(tags{k}, 'sharp')
        lineColor = [0 0.4470 0.7410];
    else
        lineColor = [0.8500 0.3250 0.0980];
    end
    semilogx(axBench, lams, err, 'o-', 'Color', lineColor, 'DisplayName', tags{k});
    xlim(axBench, [1e-3 1e3]);
    legend(axBench, 'Location', 'best', 'FontSize', 20);
    
    if k == 2
        pClinical = 64;
        xClinical = make_phantom(pClinical);
        xClinical = xClinical(:);
        [Pc,Qc,Dc,~] = make_geometry(pClinical,32);
        lamsClinical = 10.^(-3:3);
        widthsClinical = [3.0 0.75];
        tagsClinical = {'blurry','sharp'};
        ndClinical = 2;

        for kc = 1:2
            Ac = make_forward(Pc,Qc,Dc,widthsClinical(kc)/pClinical);
            yc0 = Ac*xClinical;
            errClinical = zeros(numel(lamsClinical),1);

            for ic = 1:numel(lamsClinical)
                eClinical = zeros(ndClinical,1);
                for dc = 1:ndClinical
                    yClinical = measure(Ac,xClinical,nu);
                    xhClinical = reg_recon(Ac,yClinical,lamsClinical(ic));
                    eClinical(dc) = norm(xhClinical-xClinical)/norm(xClinical);
                end
                errClinical(ic) = mean(eClinical);
            end

            if strcmp(tagsClinical{kc}, 'sharp')
                lineColor = [0 0.4470 0.7410];
            else
                lineColor = [0.8500 0.3250 0.0980];
            end
            semilogx(axClinical,lamsClinical,errClinical,'o-', ...
                'Color',lineColor,'DisplayName',tagsClinical{kc});
        end
        set(axClinical, 'XTick', lamsClinical, ...
            'XTickLabel', arrayfun(@(e) sprintf('10^{%d}', e), -3:3, 'UniformOutput', false));
        xlim(axClinical, [1e-3 1e3]);
        legend(axClinical,'Location','best','FontSize',20);
    end

    exportgraphics(gcf, 'regularization.pdf', ...
        'ContentType', 'vector');
  

    %%
  
    figure;
    t = tiledlayout(2,2);
    labels = {'bench -- sharp', 'bench -- blurry', ...
              'clinical -- sharp', 'clinical -- blurry'};
    yMin = Inf;
    yMax = 0;
    axesPlot = gobjects(1,4);

    pClinical = 64;
    xClinical = make_phantom(pClinical);
    xClinical = xClinical(:);
    [Pc,Qc,Dc,~] = make_geometry(pClinical,32);

    for i = 1:4
        ax = nexttile;
        axesPlot(i) = ax;
        widthsPlot = [3.0 0.75];
        if i <= 2
            widthPlot = widthsPlot(3-i);
            Ap = make_forward(P,Q,D,widthPlot/p);
            xp = x;
        else
            widthPlot = widthsPlot(5-i);
            Ap = make_forward(Pc,Qc,Dc,widthPlot/pClinical);
            xp = xClinical;
        end

        y0Plot = Ap*xp;
        [~,vPlot] = measure(Ap,xp,nu);
        blurPlot = zeros(size(lams));
        noisePlot = zeros(size(lams));
        for j = 1:numel(lams)
            blurPlot(j) = norm(reg_recon(Ap,y0Plot,lams(j))-xp)/norm(xp);
            noisePlot(j) = norm(reg_recon(Ap,vPlot,lams(j)))/norm(xp);
        end

        valuesPlot = [blurPlot(:); noisePlot(:)];
        positivePlot = valuesPlot(valuesPlot > 0);
        if ~isempty(positivePlot)
            yMin = min(yMin,min(positivePlot));
            yMax = max(yMax,max(positivePlot));
        end

        loglog(ax,lams,blurPlot,'o-',lams,noisePlot,'s-');
        grid(ax,'on');

        ax.XMinorGrid = 'off';
        ax.YMinorGrid = 'off';
        ax.XMinorTick = 'off';
        ax.YMinorTick = 'off';

        title(ax,labels{i},'FontSize',48,'FontWeight','bold');
        xlabel(ax,'\lambda','FontSize',25);
        ylabel(ax,'relative error norm','FontSize',25);
        lgd = legend(ax,'blur','noise','Location','best');
        lgd.FontSize = 25;
    end

    if isfinite(yMin) && yMax > yMin
        set(axesPlot,'YLim',[yMin yMax],'FontSize',15);
    end

    exportgraphics(gcf, 'blurnoise.pdf', ...
        'ContentType', 'vector');
  

end