clc;
clear;
close all;

%% 1. Reproducible random seed
rng(0);

%% 2. Simulation parameters
delta_t = 1;
L       = 2100;
N       = round(L/delta_t);
sigma_ctrl = 0.01;
sigma_case = 0.05;

%% 3. List of s parameters
s = [-0.5, -0.475, -0.45, -0.4, -0.375, -0.35, -0.325, -0.3, -0.275, ...
     -0.25, -0.225, -0.2, -0.175, -0.15, -0.125, -0.1, -0.08, -0.05, ...
     -0.02, -0.001, 0.02, 0.05, 0.08, 0.1, 0.15];
total_s = numel(s);

%% 4. Network topology
D = [ -1  1  0  0  0  0  0  0;
      -1 -1  0  0  0  0  0  0;
       1  0 -1  0  0  0  0  0;
       1  0  0 -1  0  0  0  0;
       1  0  0  0 -1  0  0  0;
       0  0  0  0  1 -1  0  1;
       0  0  0  0  0  0 -1  1;
       0  0  0  0  0  0 -1 -1 ];
total_nodes = size(D,1);
invD = inv(D);

% 4.1 Precompute first-order neighbors
neighbors = cell(total_nodes,1);
for na = 1:total_nodes
    nbrs = unique([find(D(na,:)~=0), find(D(:,na)~=0)']);
    nbrs(nbrs == na) = [];
    neighbors{na} = nbrs;
end

%% 5. Simulate control samples (20 samples)
num_ctrl = 20;
pre_TC   = zeros(total_nodes, num_ctrl);
ss_ctrl  = linspace(-0.5,-0.45,num_ctrl);

for ll = 1:num_ctrl
    q_raw = 0.96^(1/abs(ss_ctrl(ll)));
    q     = max(q_raw,0.035);
    E     = diag([-3/5*q,-4/5,-5/5,-6/5,-7/5,-8/5,-9/5,-10/5]);

    Jmat  = D * E * invD;

    X      = zeros(total_nodes, N);
    X(:,1) = rand(total_nodes,1)*4 + 1;
    eJ     = expm(Jmat * delta_t);

    for t = 1:N-1
        X(:,t+1) = eJ*X(:,t) + sigma_ctrl*randn(total_nodes,1)*sqrt(delta_t);
    end

    pre_TC(:,ll) = X(:,2000);
end

%% 6. Pair the saved cases with the four baseline scores
here = fileparts(mfilename('fullpath'));
inputs = fullfile(fileparts(here),'Simulation');
data = load(fullfile(inputs,'original_inputs.mat'));
graphLR = readtable(fullfile(inputs,'graph_lr.csv'));
settings = s(2:end)';
[n,k] = size(data.kld_all);
[rep,col] = ndgrid(1:n,1:k);
if ~isequal(D,data.D) || ~isequal(s(:),data.s(:)) || ...
        norm(pre_TC-data.pre_TC,'fro')>1e-8 || ...
        ~isequal(graphLR.Replicate,rep(:)) || any(abs(graphLR.Setting-settings(col(:)))>1e-12)
    error('The archived inputs do not match the simulation setup.')
end

stamp = char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'));
folder = fullfile(fileparts(here),'result',['V2_' stamp]);
mkdir(folder);
fprintf('Saving results to %s\n',folder);

%% 7. Score the paired cases
varianceRatio = (sigma_case/sigma_ctrl)^2;
model = v2_fit(data.pre_TC,D~=0,varianceRatio);
raw = cat(3,data.kld_all,data.sle_all,data.sjcd_all,reshape(graphLR.RawScore,n,k),nan(n,k));
angular = nan(n,k);
fits = cell(n,k);
for j = 1:k
    for i = 1:n
        sample = data.v13_cases(:,i,j);
        [raw(i,j,5),angular(i,j),fits{i,j}] = v2_score(sample,model);
    end
    save(fullfile(folder,'checkpoint.mat'),'settings','raw','angular','fits','model');
    fprintf('Scored %d of %d settings\n',j,k);
end
v2_report(folder,settings,raw,angular,fits,model);

function model = v2_fit(reference, adjacency, noiseVariance)
% Genes are rows. noiseVariance is the case-to-control variance ratio.
    p = size(reference,1);
    model.mu = mean(reference,2);
    [R,model.sd] = correlation(reference);
    model.lambda = shrinkage(reference);
    model.R = (1-model.lambda)*R + model.lambda*eye(p);
    model.L = chol(model.R,'lower');
    model.noiseVariance = noiseVariance;
    model.cap = 49;  % Maximum variance multiplier is 50.

    W = model.L\eye(p);
    model.single = W./vecnorm(W,2,1);
    closed = unique(adjacency | adjacency' | eye(p),'rows','stable');
    masks = closed(sum(closed,2)>=2 & sum(closed,2)<p,:);
    if isempty(masks) || any(sum(masks,2)>6)
        error('V2 needs proper one-hop neighborhoods of two to six genes.')
    end

    [model.modes,model.signs,model.lower] = signed_modes(masks,model.R,W,model.cap);
    model.equal = model.L*model.modes;
    model.equal(model.signs==0) = 0;
    model.ops = cell(size(model.lower));
    for id = 1:numel(model.lower)
        genes = find(model.signs(:,id));
        B = W(:,genes).*model.signs(genes,id)';
        model.ops{id} = struct('genes',genes,'B',B,'map',face_maps(B));
    end
    [model.ii,model.jj] = find(triu(true(p),1));
    model.rho = model.R(sub2ind([p p],model.ii,model.jj));
end

function lambda = shrinkage(X)
% Predict held-out cross products from the other controls.
    [p,n] = size(X);
    pairs = triu(true(p),1);
    xx = zeros(n,1);
    xy = zeros(n,1);
    for i = 1:n
        train = X(:,(1:n)~=i);
        [R,sd] = correlation(train);
        z = (X(:,i)-mean(train,2))./sd;
        target = ((n-1)/n)*(z*z');
        xx(i) = sum(R(pairs).^2);
        xy(i) = sum(R(pairs).*target(pairs));
    end
    retention = sum(xy)/max(sum(xx),realmin);
    lambda = 1-min(1-sqrt(eps),max(0,retention));
end

function [R,sd] = correlation(X)
    S = cov(X');
    sd = sqrt(diag(S));
    R = S./(sd*sd');
    R = (R+R')/2;
    R(1:size(R,1)+1:end) = 1;
end

function [modes,signs,lower] = signed_modes(masks,R,W,cap)
    count = sum(2.^(sum(masks,2)-1));
    modes = zeros(size(R,1),count);
    signs = zeros(size(modes));
    lower = zeros(count,1);
    j = 0;
    for m = 1:size(masks,1)
        genes = find(masks(m,:));
        k = numel(genes);
        pairs = triu(true(k),1);
        % Fix the first sign since opposite directions give the same covariance.
        for bits = 0:(2^(k-1)-1)
            h = [1; 1-2*double(bitget(uint32(bits),1:(k-1)))'];
            v = W(:,genes)*h;
            d = v'*v;
            signedRho = R(genes,genes).*(h*h');
            t = feasible_start(signedRho(pairs),cap/d);
            if isinf(t), continue; end
            j = j+1;
            modes(:,j) = v/sqrt(d);
            signs(genes,j) = h;
            lower(j) = min(cap,d*t);
        end
    end
    modes = modes(:,1:j);
    signs = signs(:,1:j);
    lower = lower(1:j);
end

function maps = face_maps(B)
% Project onto the interior and faces of max(loading) <= 2*min(loading).
    [p,k] = size(B);
    I = eye(k);
    maps = zeros(k,p,3^k+1);
    maps(:,:,1) = B\eye(p);
    count = 1;
    for code = 0:(3^k-1)
        group = mod(floor(code./(3.^(0:k-1))),3)';
        low = group==1;
        high = group==2;
        if ~any(low) || ~any(high), continue; end
        F = [double(low)+2*double(high),I(:,group==0)];
        count = count+1;
        maps(:,:,count) = F*((B*F)\eye(p));
    end
    maps = reshape(permute(maps(:,:,1:count),[1 3 2]),k*count,p);
end

function tMin = feasible_start(b,tMax)
% Find where mean absolute correlation recovers its reference value.
    a = numel(b)-sum(abs(b));
    negative = -b(b<0);
    if a>=2*numel(negative)
        tMin = 0;
        return
    end
    gap = @(t) a*t-2*sum(min(t,negative));
    if gap(tMax)<0
        tMin = Inf;
        return
    end
    lo = 0;
    hi = tMax;
    for i = 1:60
        mid = (lo+hi)/2;
        if gap(mid)>=0
            hi = mid;
        else
            lo = mid;
        end
    end
    tMin = hi;
end

function [score,shape,fit] = v2_score(sample,model)
% Fixed-scale gain, angular gain, and the two fitted loading vectors.
    y = model.L\((double(sample(:))-model.mu)./model.sd);
    radius = norm(y);
    energy = radius^2/model.noiseVariance;
    u = y/max(radius,realmin);
    r0 = min(1,max((model.single'*u).^2));
    rEqual = min(1,(model.modes'*u).^2);
    A = model.equal;
    for id = 1:numel(model.ops)
        op = model.ops{id};
        k = numel(op.genes);
        H = reshape(op.map*u,k,[]);
        % Both orientations represent the same rank-one covariance.
        H = H.*sign(H(1,:));
        lo = min(H,[],1);
        good = lo>0 & max(H,[],1)<=2*lo*(1+1e-12);
        if ~any(good), continue; end
        H = H(:,good);
        V = op.B*H;
        lengths = vecnorm(V,2,1);
        [~,ix] = max(abs(u'*V)./lengths);
        A(op.genes,id) = model.signs(op.genes,id).*H(:,ix)/lengths(ix);
    end
    % Keep the equal-loading candidate when it fits better.
    r = min(1,((model.L\A)'*u).^2);
    replace = r<rEqual;
    A(:,replace) = model.equal(:,replace);
    r(replace) = rEqual(replace);
    fixed = fit_branch(model,A,r,rEqual,r0,energy,false);
    angular = fit_branch(model,A,r,rEqual,r0,1,true);
    score = fixed.gain;
    shape = angular.gain;
    fit = struct('energy',energy,'fixed',fixed,'angular',angular);
end

function fit = fit_branch(model,A,r,rEqual,r0,energy,isAngular)
    p = numel(model.mu);
    cap = model.cap;
    opt = @(x) optimum(x,p,energy,isAngular,cap);
    ll = @(x,t) likelihood(x,t,p,energy,isAngular);
    nullLL = ll(r0,opt(r0));

    tEq = max(model.lower,opt(rEqual));
    [best,id] = max(ll(rEqual,tEq));
    theta = tEq(id);
    direction = model.equal(:,id);

    % Check only candidates that could beat the current fit.
    t = opt(r);
    bound = ll(r,t);
    ids = find(bound>max(nullLL,best));
    if ~isempty(ids)
        [ids,t] = feasible_strengths(model,A,ids,t);
        [value,index] = max(ll(r(ids),t(ids)));
        if ~isempty(value) && value>best
            id = ids(index);
            best = value;
            theta = t(id);
            direction = A(:,id);
        end
    end

    gain = best-nullLL;
    if gain<=64*eps(max([1,abs(best),abs(nullLL)]))
        gain = 0;
        theta = 0;
        id = 0;
    end
    upper = max([nullLL;best;bound])-nullLL;
    fit = struct('gain',gain,'mode',id,'theta',theta, ...
        'loading',sqrt(theta)*direction,'upperGap',max(0,upper-gain));
end

function [ids,t] = feasible_strengths(model,A,ids,t)
% Bracket a feasible strength when the unconstrained fit reduces mean |PCC|.
    ok = corr_gain(model,A(:,ids),t(ids))>=0;
    adjust = ids(~ok);
    if isempty(adjust), return; end
    atCap = corr_gain(model,A(:,adjust),model.cap)>=0;
    adjust = adjust(atCap);
    ids = [ids(ok);adjust];
    if isempty(adjust), return; end

    lo = t(adjust);
    hi = model.cap*ones(size(lo));
    for j = 1:48
        mid = (lo+hi)/2;
        pass = corr_gain(model,A(:,adjust),mid)>=0;
        hi(pass) = mid(pass);
        lo(~pass) = mid(~pass);
    end
    t(adjust) = hi;
end

function t = optimum(r,p,E,angular,cap)
    if angular
        t = cap*ones(size(r));
        ix = r<1;
        t(ix) = (p*r(ix)-1)./(1-r(ix));
    else
        t = E*r-1;
    end
    t = min(cap,max(0,t));
end

function value = likelihood(r,t,p,E,angular)
    if angular
        value = 0.5*((p-1)*log1p(t)-p*log1p(t.*(1-r)));
    else
        value = 0.5*(E*r.*(t./(1+t))-log1p(t));
    end
end

function gain = corr_gain(model,A,t)
% Mean change in absolute correlation within each support.
    x = A(model.ii,:);
    y = A(model.jj,:);
    inside = (x~=0 & y~=0);
    v = t(:)';
    rho = (model.rho+v.*x.*y)./sqrt((1+v.*x.^2).*(1+v.*y.^2));
    gain = (sum(inside.*(abs(rho)-abs(model.rho)),1)./sum(inside,1))';
end

function v2_report(folder,s,raw,angular,fits,model)
    labels = ["sMBM (KL)";"SLE";"sJCD";"Graph LR";"V2"];
    [curves,contrast] = summarize(raw,s,labels);
    [shapeCurve,shapeContrast] = summarize(angular,s,"V2 angular");

    [n,k,h] = size(raw);
    [rep,col] = ndgrid(1:n,1:k);
    kl = raw(:,:,1)>contrast.BackgroundCut(1);
    v2 = raw(:,:,5)>contrast.BackgroundCut(5);
    paired = table(s,sum(kl & v2,1)',sum(kl & ~v2,1)',sum(~kl & v2,1)', ...
        sum(~kl & ~v2,1)',mean(v2-kl,1)','VariableNames', ...
        {'Setting','Both','OriginalOnly','V2Only','Neither','RateDifference'});
    samples = [table(rep(:),s(col(:)),'VariableNames',{'Replicate','Setting'}), ...
        array2table(reshape(raw,n*k,h),'VariableNames',{'OriginalKL','SLE','sJCD','GraphLR','V2'}), ...
        table(kl(:),v2(:),'VariableNames',{'KLAlarm','V2Alarm'})];

    save(fullfile(folder,'results.mat'),'model','fits','samples','curves','contrast', ...
        'paired','angular','shapeCurve','shapeContrast');
    writetable(samples,fullfile(folder,'scores.csv'));
    writetable(curves,fullfile(folder,'curve_summary.csv'));
    writetable(contrast,fullfile(folder,'direct_contrast.csv'));
    writetable(paired,fullfile(folder,'paired_vs_smbm.csv'));
    writetable(shapeCurve,fullfile(folder,'angular_curve.csv'));
    writetable(shapeContrast,fullfile(folder,'angular_contrast.csv'));
    fprintf('Reference shrinkage = %.4f\n',model.lambda);
    disp(contrast(:,{'Method','PeakSetting','BackgroundRate','CriticalRate'}))
    v2_plot(folder,curves,labels,n);
end

function [curves,contrast] = summarize(raw,s,labels)
    bg = ismember(s,[-0.475 -0.45]);
    center = s==-0.001;
    [n,k,h] = size(raw);
    mu = reshape(mean(raw,1),k,h);
    ordered = sort(raw,1);
    q = [n/4 3*n/4];
    quartile = (ordered(q,:,:)+ordered(q+1,:,:))/2;
    pool = reshape(raw(:,bg,:),[],h);
    m = mean(pool,1);
    sd = std(pool,0,1);
    scale = sd;
    scale(scale==0) = NaN;
    z = (mu-m)./scale;
    % Strict exceedance handles ties at the empirical cutoff.
    ordered = sort(pool,1,'descend');
    cut = ordered(floor(0.05*size(pool,1))+1,:);
    backgroundRate = mean(pool>cut,1);
    rate = reshape(mean(raw>reshape(cut,1,1,h),1),k,h);
    [jj,mm] = ndgrid(1:k,1:h);
    curves = table(s(jj(:)),reshape(labels(mm(:)),[],1),repmat(n,k*h,1),mu(:), ...
        reshape(quartile(1,:,:),[],1),reshape(quartile(2,:,:),[],1),z(:),rate(:), ...
        'VariableNames',{'Setting','Method','Replicates','Mean','Q25','Q75', ...
        'MeanInBackgroundSD','FractionAboveCut'});
    [peak,ix] = max(mu,[],1);
    contrast = table(labels(:),s(ix(:)),peak',mu(center,:)',m',sd',z(center,:)', ...
        cut',backgroundRate',rate(center,:)', ...
        'VariableNames',{'Method','PeakSetting','PeakMean','CriticalMean','BackgroundMean', ...
        'BackgroundSD','CriticalSeparationInBackgroundSD','BackgroundCut','BackgroundRate','CriticalRate'});
end

function v2_plot(folder,allCurves,labels,n)
    kl = allCurves(allCurves.Method==labels(1),:);
    v2 = allCurves(allCurves.Method==labels(5),:);
    blue = [0.02 0.37 0.67];
    green = [0.0 0.49 0.36];
    rust = [0.78 0.29 0.06];
    s = kl.Setting;
    fig = figure('Color','w','Position',[50 50 1260 820]);
    tiles = tiledlayout(fig,2,2,'TileSpacing','compact','Padding','compact');
    title(tiles,sprintf('simulation'));
    raw_panel(nexttile(tiles),kl,blue,'A   Original sMBM','Mean symmetric KL');
    raw_panel(nexttile(tiles),v2,green,'B   V2 adaptive reference','Log likelihood gain');
    ax = nexttile(tiles);
    curves(ax,s,kl.MeanInBackgroundSD,v2.MeanInBackgroundSD,blue,green);
    style(ax,s,'C   Change from background','Mean shift / background SD');
    legend(ax,{'Original sMBM','V2'},'Location','northwest','Box','off');
    ax = nexttile(tiles);
    curves(ax,s,100*kl.FractionAboveCut,100*v2.FractionAboveCut,blue,green);
    style(ax,s,'D   Empirical background rate at most 5%','Cases above cutoff (%)');
    ylim(ax,[0 100]);
    legend(ax,{'Original sMBM','V2'},'Location','northwest','Box','off');
    save_plot(fig,tiles,folder,'01_smbm_vs_v2');

    overview = figure('Color','w','Position',[50 50 1200 810]);
    tiles = tiledlayout(overview,2,1,'TileSpacing','compact','Padding','compact');
    title(tiles,sprintf('multi compare'));
    colors = [blue;0.55 0.34 0.63;rust;0.42 0.45 0.49;green];
    markers = {'o-','^--','d-.','v:','s-'};
    for panel = 1:2
        ax = nexttile(tiles);
        hold(ax,'on');
        for method = 1:5
            rows = allCurves(allCurves.Method==labels(method),:);
            if panel==1
                values = rows.MeanInBackgroundSD;
            else
                values = 100*rows.FractionAboveCut;
            end
            plot(ax,rows.Setting,values,markers{method},'Color',colors(method,:), ...
                'LineWidth',1.5+0.6*(method==5),'MarkerSize',5);
        end
        if panel==1
            style(ax,s,'A   Mean shift from background','Background SD');
        else
            style(ax,s,'B   Each method uses its own empirical cutoff','Cases above cutoff (%)');
            ylim(ax,[0 100]);
        end
        legend(ax,labels,'Location','northwest','Box','off');
    end
    save_plot(overview,tiles,folder,'02_five_methods');
end

function raw_panel(ax,data,color,heading,units)
    s = data.Setting;
    hold(ax,'on');
    band = fill(ax,[s;flipud(s)],[data.Q25;flipud(data.Q75)],color, ...
        'FaceAlpha',0.16,'EdgeColor','none');
    ln = plot(ax,s,data.Mean,'o-','Color',color,'LineWidth',1.8,'MarkerSize',4);
    style(ax,s,heading,units);
    legend(ax,[ln band],{'Mean','Middle 50% of cases'},'Location','northwest','Box','off');
end

function curves(ax,s,a,b,first,second)
    hold(ax,'on');
    plot(ax,s,a,'o-','Color',first,'LineWidth',1.7,'MarkerSize',5);
    plot(ax,s,b,'s--','Color',second,'LineWidth',1.7,'MarkerSize',4);
end

function style(ax,s,heading,units)
    xlim(ax,[min(s),max(s)]);
    ax.FontSize = 11;
    ax.YGrid = 'on';
    ax.GridAlpha = 0.16;
    ax.Box = 'off';
    xlabel(ax,'Simulation parameter s');
    ylabel(ax,units);
    title(ax,heading,'FontSize',12);
end

function save_plot(fig,tiles,folder,name)
    base = fullfile(folder,name);
    print(fig,[base '.png'],'-dpng','-r200');
    savefig(fig,[base '.fig']);
    exportgraphics(tiles,[base '.pdf'],'ContentType','vector');
end
