clc;
clear;
close all;

root = fileparts(fileparts(mfilename('fullpath')));
dataDir = fullfile(root,'data');
if ~isfolder(dataDir)
    unzip(fullfile(root,'data.zip'),root);
end

%% 1. Read network topology
fid = fopen(fullfile(dataDir,'adj_edges_all.txt'));
adjacent_network = {};
j = 0;
while ~feof(fid)
    tline = fgetl(fid);
    j = j + 1;
    adjacent_network{j} = regexp(tline, '\t', 'split');
end
fclose(fid);
total_node_num = j;

%% 2. Read control-group expression data (58 samples)
fpi = fopen(fullfile(dataDir,'pruning_normal_expression_step2.txt'));
textscan(fpi, '%s', 1, 'delimiter','\n');
fmt = '%s';
for i = 2:59
    fmt = [fmt ' %f'];
end
lines    = textscan(fpi, fmt, 1e6, 'delimiter','\t');
pipi     = lines{1};
pprofile = [];
for i = 2:59
    pprofile = [pprofile, lines{i}];
end
fclose(fpi);
tempcontrol = pprofile;

%% 3. Read tumor-group expression data (424 samples)
fpi = fopen(fullfile(dataDir,'pruning_tumor_expression_step2.txt'));
textscan(fpi, '%s', 1, 'delimiter','\n');
textscan(fpi, '%s', 1, 'delimiter','\n');
fmt = '%s';
for i = 2:426
    fmt = [fmt ' %f'];
end
lines    = textscan(fpi, fmt, 1e6, 'delimiter','\t');
mprofile = [];
for i = 2:426
    mprofile = [mprofile, lines{i}];
end
fclose(fpi);

%% 4. Define sample numbers per stage and merge I and IA
orig_patients_num = [3,106,124,39,59,62,10,21];
patients_num = [sum(orig_patients_num(1:2)), orig_patients_num(3:end)];
stage_names  = {'I+IA','IB','IIA','IIB','IIIA','IIIB','IV'};
nStages      = numel(patients_num);
maxNS        = max(patients_num);

%% 5. Organize tumor data according to the new stages
nGenes   = size(pprofile,1);
tempcase = zeros(nGenes, nStages, maxNS);
idx = 1;
for l = 1:nStages
    nS = patients_num(l);
    tempcase(:,l,1:nS) = mprofile(:, idx:idx+nS-1);
    idx = idx + nS;
end

%% 6. Fit each neighborhood once for all patients
stamp = char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'));
folder = fullfile(root,'result',['V2_' stamp]);
mkdir(folder);
fprintf('Saving results to %s\n',folder);

limit = 5;
mu = mean(tempcontrol,2);
sd = std(tempcontrol,0,2);
% Each gene needs variation in every leave-one-out training set.
sorted = sort(tempcontrol,2);
usable = sorted(:,2)<sorted(:,end) & sorted(:,1)<sorted(:,end-1);
controls = (tempcontrol-mu)./sd;
inStage = (1:maxNS)' <= patients_num;
cases = reshape(permute(tempcase,[1 3 2]),nGenes,[]);
Z = (cases(:,inStage(:))-mu)./sd;

scores = nan(nGenes,size(Z,2));
lambda = nan(nGenes,1);
modules = cell(nGenes,1);
for na = 1:total_node_num
    row = str2double(adjacent_network{na});
    center = row(1);
    nbrs = unique(row(2:end));
    nbrs = nbrs(isfinite(nbrs) & nbrs~=center);
    nbrs = nbrs(usable(nbrs));
    if ~usable(center) || isempty(nbrs), continue; end

    % Rank direct neighbors using the controls alone.
    rho = controls(nbrs,:)*controls(center,:)';
    [~,order] = sort(abs(rho),'descend');
    nodes = [center,reshape(nbrs(order(1:min(limit,end))),1,[])];
    modules{center} = nodes;
    [scores(center,:),lambda(center)] = local_score(tempcontrol(nodes,:),Z(nodes,:));
    if mod(na,500)==0
        fprintf('Processed %d of %d nodes\n',na,total_node_num);
        save(fullfile(folder,'checkpoint.mat'),'na','scores','lambda','modules');
    end
end

%% 7. IQR filtering within each patient
clean = scores;
for i = 1:size(scores,2)
    v = scores(:,i);
    q = quantile(v(isfinite(v)),[0.25 0.75]);
    span = 1.5*(q(2)-q(1));
    clean(v<q(1)-span | v>q(2)+span,i) = NaN;
end

%% 8. Summarize the top 5% of nodes
topN = floor(total_node_num*0.05);
stage = repelem(1:nStages,patients_num);
patientScore = nan(size(stage));
for i = 1:numel(stage)
    v = sort(clean(isfinite(clean(:,i)),i),'descend');
    patientScore(i) = mean(v(1:min(topN,end)));
end
stageScore = accumarray(stage',patientScore',[nStages 1],@(v) mean(v,'omitnan'));
patients = table((1:numel(stage))',stage_names(stage)',patientScore', ...
    'VariableNames',{'Sample','Stage','Top5Mean'});
stages = table(stage_names',patients_num',stageScore, ...
    'VariableNames',{'Stage','Patients','MeanV2'});
writetable(patients,fullfile(folder,'patients.csv'));
writetable(stages,fullfile(folder,'stages.csv'));
save(fullfile(folder,'results.mat'),'scores','clean','lambda','modules', ...
    'pipi','patients','stages','mu','sd');
disp(stages)

%% 9. Patient and stage curves
fig = figure('Color','w');
tiledlayout(2,1);
nexttile;
plot(stage,patientScore,'*');
xticks(1:nStages);
xticklabels(stage_names);
ylabel('Top 5% mean V2');
nexttile;
plot(1:nStages,stageScore,'-o','LineWidth',1.5);
xticks(1:nStages);
xticklabels(stage_names);
xlabel('Stage');
ylabel('Stage mean V2');
savefig(fig,fullfile(folder,'stages.fig'));
exportgraphics(fig,fullfile(folder,'stages.png'),'Resolution',200);

%% 10. Gene scores in expression-file order
write_scores(fullfile(folder,'expression_to_V2_IIIB.txt'),pipi,clean(:,stage==6));
write_scores(fullfile(folder,'expression_to_V2_allStages.txt'),pipi,clean);

function write_scores(path,names,X)
    X(isnan(X)) = 0;
    fid = fopen(path,'w');
    for i = 1:numel(names)
        fprintf(fid,'%s',names{i});
        fprintf(fid,'\t%f',X(i,:));
        fprintf(fid,'\n');
    end
    fclose(fid);
end

function [score,lambda] = local_score(X,Z)
% Compare a shared change with the best single gene in this neighborhood.
    k = size(X,1);
    cap = 49;
    lambda = shrinkage(X);
    R = (1-lambda)*correlation(X) + lambda*eye(k);
    W = chol(R,'lower')\eye(k);
    Y = W*Z;
    single = W./vecnorm(W);
    d0 = max((single'*Y).^2,[],1);
    baseline = log_gain(d0,min(cap,max(0,d0-1)));
    best = baseline;

    [modes,signs,lower] = signed_modes(true(1,k),R,W,cap);
    if ~isempty(lower)
        d = (modes'*Y).^2;
        t = max(lower,min(cap,d-1));
        best = max(best,max(log_gain(d,t),[],1));
    end

    model.cap = cap;
    [model.ii,model.jj] = find(triu(true(k),1));
    model.rho = R(sub2ind([k k],model.ii,model.jj));
    [faces,corners] = loading_faces(k);
    radius = vecnorm(Y);
    for j = 1:numel(lower)
        B = W.*signs(:,j)';
        % The normalized corners bound the angle of every feasible ray.
        V = B*corners;
        cosine = min(modes(:,j)'*V./vecnorm(V));
        span = acos(max(0,min(1,cosine)));
        angle = acos(min(1,abs(modes(:,j)'*Y)./max(radius,realmin)));
        bound = (radius.*cos(max(0,angle-span))).^2;
        if cosine<=0, bound = radius.^2; end
        cols = find(log_gain(bound,min(cap,max(0,bound-1)))>best);
        if isempty(cols), continue; end

        [H,d] = project_loadings(B,Y(:,cols),faces);
        t = min(cap,max(0,d-1));
        ids = find(log_gain(d,t)>best(cols));
        if isempty(ids), continue; end
        A = signs(:,j).*H;
        [ids,t] = feasible_strengths(model,A,ids(:),t(:));
        if isempty(ids), continue; end
        idx = cols(ids);
        best(idx) = max(best(idx),log_gain(d(ids),reshape(t(ids),1,[])));
    end
    score = best-baseline;
    score(score<=64*eps(max(1,abs(best)))) = 0;
end

function value = log_gain(d,t)
    value = 0.5*(d.*t./(1+t)-log1p(t));
end

function [faces,corners] = loading_faces(k)
% 0 is free, 1 is at the lower bound and 2 at the upper bound.
    persistent cache
    if isempty(cache), cache = cell(6,1); end
    if isempty(cache{k})
        groups = dec2base(0:3^k-1,3,k)-'0';
        groups = groups(any(groups==1,2) & any(groups==2,2),:);
        I = eye(k);
        faces = cell(k,1);
        faces{k} = I;
        for n = 1:k-1
            rows = groups(sum(groups==0,2)==n-1,:);
            F = zeros(k,n,size(rows,1));
            for i = 1:size(rows,1)
                F(:,:,i) = [rows(i,:)',I(:,rows(i,:)==0)];
            end
            faces{n} = F;
        end
        cache{k} = faces;
    end
    faces = cache{k};
    corners = reshape(faces{1},k,[]);
end

function [H,d] = project_loadings(B,Y,faces)
% Solve each face for the whole batch, then keep the best feasible ray.
    [k,n] = size(Y);
    maps = cell(k,1);
    for j = 1:k
        F = faces{j};
        P = pagemtimes(F,pagemldivide(pagemtimes(B,F),eye(k)));
        maps{j} = reshape(permute(P,[1 3 2]),[],k);
    end
    A = reshape(vertcat(maps{:})*Y,k,[]);
    A = A.*sign(A(1,:));
    lo = min(A,[],1);
    valid = lo>0 & max(A,[],1)<=2*lo*(1+1e-12);
    V = B*A;
    lengths = vecnorm(V);
    values = reshape(lengths.^2,[],n);
    values(~valid) = -Inf;
    [d,row] = max(values,[],1);
    idx = row+(0:n-1)*size(values,1);
    H = A(:,idx)./max(lengths(idx),realmin);
    d(~isfinite(d)) = 0;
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

function gain = corr_gain(model,A,t)
% Mean change in absolute correlation within each support.
    x = A(model.ii,:);
    y = A(model.jj,:);
    inside = (x~=0 & y~=0);
    v = t(:)';
    rho = (model.rho+v.*x.*y)./sqrt((1+v.*x.^2).*(1+v.*y.^2));
    gain = (sum(inside.*(abs(rho)-abs(model.rho)),1)./sum(inside,1))';
end
