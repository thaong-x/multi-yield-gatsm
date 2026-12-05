function out = bootstraapriskpremiails(x,y,n,k,m,hp,freq,tConv,xUnd,obsModel,l2)
% this code implements the procedure of Michael D. Bauer and James D.
% Hamilton
% Inputs:
% 'x' and 'y', those are unspanned variables and yields, respectively
% 'n' is the size of the boostraap
% 'k' is the numner of yield factors included in the analysis
% 'm' are the murities of the bonds
% 'hp' is the holding period of the returns
% 'freq' is the frequency of the data:'w','m','q','y';
% 'regHp' are the holding periods for which once wants to make the robust
% 'regMat' are the maturities for which once wants to make the robust regression
% 'namevar'
%
% clear 
% clc
% load bootstraap_analysis.mat
% m = [1 10]; 
% n=tExtra; 
x = x*100;
y = y*100;  
% m = 1;
% xUnd = x;
% underlying = ~isempty(xUnd); 
if isempty(xUnd)
    underlying = 0;
else
    underlying = 1;
    lUnd = xUnd.lUnd; 
    indx = xUnd.indx;
    xUnd1 = xUnd.xUnd1*100; 
    xUnd = xUnd.xUnd*100;
    xUnd = xUnd(l2:end,:);     
end 

% m = [1 2];

% Outputs:
% xBoot = % unspanned variable: [time, number of series, number of bootstraap]
% out.yBoot = % yields: [time, number of series/murity, number of bootstraap]
% erBoot = % excess retuen: [time, number of series/murity, number of bootstraap, holding period]

%%%%% test code %%%%%%
% clear
% clc
%
% k = 3;
% n = 10;
% x = cumsum(randn(50,5));
% y = cumsum(randn(50,15));
% m = [13,15];
% hp = [12];
% freq = 'm';
% % typeregression = 'all';
% tConv = 1;
% obsModel = 'var';
% x,y,n,k,m,hp,freq,rtConv,typeregression,obsModel
   
 
%%%%% rnd test code %%%%%% 
l1 = 1; % lags on the PC
% l2 = 3; % lags on the X
y            = y(l2:end,:);  
[xRow, xCol] = size(x);
[yRow, yCol] = size(y);
[coeff,~,~]     = pca(y); 
score = y*coeff;
latentMdl           = varm(k,l1);
latentEst           = estimate(latentMdl,score(:,1:k));
% lPhi = [];
% lComp = [];
% for j =1:l1
%     lPhi = [lPhi latentEst.AR{1,j}];
%     lComp = [lComp score(l1 - j + 1 :end-j,1:k)];
% end 
tExtra = 0; 
switch obsModel
    case 'var'
        observMdl           = varm(xCol,l2);
        observEst           = estimate(observMdl,x);
        cObs                = observEst.Constant;
        if l2 == 1
            Phi = observEst.AR{1,1};
            observError         = x(l2+1:end,:)-(cObs+observEst.AR{1,1}*x(1:end-1,:)')';
        else
            xPhi = []; 
            for j =1:l2
                xPhi = [xPhi observEst.AR{1,j}];
            end   
            xl = lagmatrixbrp(x,l2);
            xl(:,1)  = [];
            observError         = x(l2+1:end,:)-(cObs+xPhi*xl(1:end-1,:)')';
            Phi = [xPhi;[eye((l2-1)*xCol) zeros((l2-1)*xCol,xCol)]];
        end
    case 'regr'
        % latentMdl           = varm(k,l1);
        % %         latentMdl.Constant  = zeros(k,1);
        % latentEst           = estimate(latentMdl,score(:,1:k));
        % lPhi = latentEst.AR{1,1};
        whichstats = {'beta','r'};
        Phi         = zeros(xCol);
        cObs        = zeros(xCol,1);
        observError = zeros(xRow-1,xCol);
        for j = 1:xCol
            stats  = regstats(x(l2+1:end,j),x(1:end-l2,j),'linear',whichstats);
            %             stats  = regstats(x(2:end,j)-repmat(meanX,[xRow-1 1]),x(1:end-1,j)-repmat(meanX,[xRow-1 1]),'linear',whichstats);
            Phi(j,j) = stats.beta(2);
            cObs(j,1)  = stats.beta(1);
            observError(:,j) = stats.r;
        end
    case 'bc'
        [latentEst.AR{1,1}, latentEst.Constant, ~] = est_bc_var(score(:,1:k));
        [observEst.AR{1,1}, observEst.Constant, ~] = est_bc_var(x);
        observError         = x(2:end,1:xCol)-(observEst.Constant+observEst.AR{1,1} * x(1:end-1,1:xCol)')';
        Phi                 = observEst.AR{1,1};
        cObs                = observEst.Constant;
end
if underlying
    [xUndRow,xUndCol]       = size(xUnd);
    underlyingMdl           = varm(xUndCol,lUnd);
    underlyingEst           = estimate(underlyingMdl,xUnd);
    cUnd                    = underlyingEst.Constant;
    PhiUnd = [];
    for j =1:lUnd
        PhiUnd = [PhiUnd underlyingEst.AR{1,j}];
    end
    xUndl               = lagmatrixbrp(xUnd,lUnd);
    xUndl(:,1)          = [];
    undError            = xUnd(lUnd+1:end,:)-(cUnd+PhiUnd*xUndl(1:end-1,:)')';
    PhiUnd                 = [PhiUnd;[eye((lUnd-1)*xUndCol) zeros((lUnd-1)*xUndCol,xUndCol)]];
end
 
 
 
latentError         = score(2:end,1:k)-(latentEst.Constant+latentEst.AR{1,1}* score(1:end-1,1:k)')';
yErr                = y(1:end,:) - (score(1:end,1:k)*coeff(:,1:k)');
stdYErr             = std(yErr);
cObs              = repmat(cObs,[1  n]);
latentBoot        = zeros(k,n,xRow-l2+1); 
xBoot             = zeros(xCol*l2,n,xRow-l2+1+tExtra);
yBoot             = zeros(yCol,n,yRow+tExtra);
if underlying
    cUnd              = repmat(cUnd,[1  n]);
    xBootUnd          = zeros(xUndCol*lUnd,n,xRow-l2+1);
end
latentBoot(:,:,1) = repmat(score(1,1:k)',[1  n]);
for j = 1:l2
    xBoot(1+(j-1)*xCol:xCol*(j),:,1) = repmat((x(l2+1-j,:))',[1  n]);
end 
if l2>1
x = xl;
end
yBoot(:,:,1) = (latentBoot(:,:,1)'*coeff(:,1:k)')';
if underlying
    for j = 1:lUnd  
        xBootUnd(1+(j-1)*xUndCol:xUndCol*(j),:,1)  = repmat((xUnd(lUnd+1-j,:))',[1  n]);
    end
end
cLat = repmat(latentEst.Constant,[1  n]);
if underlying
    errorsModels = [latentError observError undError]; 
else
    errorsModels = [latentError observError];
end
% rs = zeros(size(errorsModels,1)+1,size(errorsModels,2),n);
% for s = 1:n
%     rs(:,:,s) = StationaryBootstrap(errorsModels, lUnd, size(errorsModels,1)+1);
% end
for j = 2 :yRow +tExtra 
    % r = permute(rs(j,:,:),[3 2 1]);
    r = datasample(errorsModels,n);
    latentBoot(:,:,j)   =  cLat + latentEst.AR{1,1}*latentBoot(:,:,j-1)  + r(:,1:k)'; % latentError(r(:,j-1),:)';
    xBoot(:,:,j)        =  [cObs; zeros(xCol*(l2-1),n)] + Phi*xBoot(:,:,j-1) + [r(:,k+1:k+xCol) zeros(n,xCol*(l2-1))]'; % +   observError(r(:,j-1),:)';
    if underlying 
        % jUnd = lUnd-l2 + j; 
        % xBootUnd(:,:,j)        =  cUnd + PhiUnd*xBootUnd(:,:,j-1) + r(:,k+xCol+1:end)'; % +   observError(r(:,j-1),:)';
        xBootUnd(:,:,j)        =  [cUnd; zeros(xUndCol*(lUnd-1),n)] + PhiUnd*xBootUnd(:,:,j-1) + [r(:,k+xCol+1:end) zeros(n,xUndCol*(lUnd-1))]'; % +   observError(r(:,j-1),:)';
    end 
    yBoot(:,:,j)        =  (latentBoot(:,:,j)'*coeff(:,1:k)')'+  diag(stdYErr)*randn(yCol,n);% diag(stdYErr)*yErr(:,:,j);
end    
if underlying
    if tConv == 1
        xBootUnd       =  xBootUnd(end,:,:); % +   observError(r(:,j-1),:)';
        if ~isempty(xUnd1)
            jxBootUnd = zeros(xUndCol*lUnd,n,xRow-l2+1+size(xUnd1,1));
            for j = size(xUnd1,1)
                jxBootUnd(:,:,j) = repmat(xUnd1(j),1,n);
            end
            jxBootUnd(:,:,size(xUnd1,1)+1:end)=xBootUnd;
            xBootUnd = jxBootUnd(:,:,1:end-size(xUnd1,1));
        end
 
            
        % xUnd           =  xUnd(:,1);
        % xUnd           =  movsum(xUnd,[12 0],1);
        if isempty(xUnd1)
            xUnd           =  [xUnd(1:end-indx+1)];  
        else
            xUnd           =  [xUnd1;xUnd(1:end-size(xUnd1,1))];
        end
    else
        xBootUnd       =  sum(xBootUnd(:,:,:),1); %xBootUnd(1,:,:); % +   observError(r(:,j-1),:)';
        % xUnd           =  xUnd(:,1);
        xUnd           =  movsum(xUnd,[12 0],1);
        xUnd           =  xUnd(12:end,1);
    end
end 

clear r yErr  

latentBoot = permute(latentBoot,[3 1 2]); % [time, number of series, number of bootstraap]
xBoot = permute(xBoot,[3 1 2]); % [time, number of series, number of bootstraap]
switch freq % get the right frequency
    case 'd'
        f = 260;
    case 'w'
        f = 52;
    case 'm'
        f = 12;
    case 'q'
        f = 4;
    case 'y'
        f = 1;
end

yBoot = permute(yBoot,[3 2 1]);
if underlying
    xBootUnd = permute(xBootUnd,[3 2 1]);
end
bootriskpremia = NaN(yRow+tExtra,n,numel(m),numel(hp)); % [time, bootstraap,maturities,holding periods]
actualriskpremia = NaN(yRow,numel(m),numel(hp)); % [time, bootstraap,maturities,holding periods]
for jj = 1:numel(hp)
    for j =1:numel(m)
        if underlying 
            if tConv == 1
                % bootriskpremia(1:end-tConv*hp(jj),:,j,jj) = yBoot(1:end-tConv*hp(jj),:,m(j))/hp(jj) - ((12*m(j))/(12*m(j)))*yBoot(2:end-tConv*hp(jj)+1,:,m(j))/hp(jj);
                % actualriskpremia(1:end-tConv*hp(jj),j,jj) = y(1:end-tConv*hp(jj),m(j))/hp(jj)  - ((12*m(j))/(12*m(j)))*y(2:end-tConv*hp(jj)+1,m(j))/hp(jj);
                bootriskpremia(1:end-tConv*hp(jj),:,j,jj) = yBoot(1:end-tConv*hp(jj),:,m(j))/hp(jj) - ((12*m(j)-1)/(12*m(j)))*yBoot(2:end-tConv*hp(jj)+1,:,m(j))/hp(jj)- xBootUnd(1:end-1,:,:);
                actualriskpremia(1:end-tConv*hp(jj),j,jj) = y(1:end-tConv*hp(jj),m(j))/hp(jj)  - ((12*m(j)-1)/(12*m(j)))*y(2:end-tConv*hp(jj)+1,m(j))/hp(jj)- xUnd(1:end-1,:,:);
            else
                if m(j) == hp(jj)
                    bootriskpremia(1:end-tConv*hp(jj),:,j,jj) =  m(j)*yBoot(1:end-tConv*hp(jj),:,m(j))/hp(jj) - xBootUnd(1+tConv*hp(jj)-indx:end-indx,:,:);
                    actualriskpremia(1:end-tConv*hp(jj),j,jj) = m(j)*y(1:end-tConv*hp(jj),m(j))/hp(jj) - xUnd(1+tConv*hp(jj)-indx:end-indx,:,:);
                else
                    bootriskpremia(1:end-tConv*hp(jj),:,j,jj) = -(m(j)-hp(jj))*yBoot(1+tConv*hp(jj):end,:,m(j)-hp(jj))/hp(jj) + m(j)*yBoot(1:end-tConv*hp(jj),:,m(j))/hp(jj) - xBootUnd(1+tConv*hp(jj)-indx:end-indx,:,:);
                    actualriskpremia(1:end-tConv*hp(jj),j,jj) = -(m(j)-hp(jj))*y(1+tConv*hp(jj):end,m(j)-hp(jj))/hp(jj) + m(j)*y(1:end-tConv*hp(jj),m(j))/hp(jj) - xUnd(1+tConv*hp(jj)-indx:end-indx,:,:);
                end
            end
        else 
            if m(j)>hp(jj)
                bootriskpremia(1:end-tConv*hp(jj),:,j,jj) = -(m(j)-hp(jj))*yBoot(1+tConv*hp(jj):end,:,m(j)-hp(jj))/hp(jj) + m(j)*yBoot(1:end-tConv*hp(jj),:,m(j))/hp(jj) - yBoot(1:end-tConv*hp(jj),:,hp(jj));
                actualriskpremia(1:end-tConv*hp(jj),j,jj) = -(m(j)-hp(jj))*y(1+tConv*hp(jj):end,m(j)-hp(jj))/hp(jj) + m(j)*y(1:end-tConv*hp(jj),m(j))/hp(jj) - y(1:end-tConv*hp(jj),hp(jj));
            end  
        end
    end 
end 
erBoot = permute(bootriskpremia,[1 3 2 4]); % [time, maturities, number of bootstraap, holding period]
actualErBoot = permute(actualriskpremia,[1 2 3]); % [time, maturities, number of bootstraap, holding period]
clear yBoot
clear y
clear bootriskpremia
whichstats = {'adjrsquare','tstat'};
nRSquaredAll    = nan(numel(m),numel(hp));
nBetaAll        = nan(numel(m),xCol*l2+k+1,numel(hp));
actTAll         = nan(numel(m),xCol*l2+k+1,numel(hp));
actTLat         = nan(numel(m),k+1,numel(hp)); 
actTAllSingle   = nan(numel(m),xCol*l2,numel(hp));
nRSquaredSingle  = nan(numel(m),xCol,numel(hp));       % Maturity, control variable, holding period, draws
rSquaredAllDiff= nan(numel(m),numel(hp));
rSquaredSingleDiff = nan(numel(m),xCol,numel(hp));
for i = 1:numel(hp)
    for ii = 1:numel(m)
        % if  m(ii)>hp(i)
        control =  [score(1:end-tConv*hp(i),1:k)]; 
        jstat  = ...
            regstats(actualErBoot(1:end-tConv*hp(i),ii,i),control,'linear',whichstats);
        nrSquaredLatent  = jstat.adjrsquare;
        [jstat.tstat.t, ~, jstat.tstat.pvals] = myhac(actualErBoot(1:end-tConv*hp(i),ii,i),control);
        %                                     betaSingle(ii,:,iii+k+1,i,nBoot)  = stats.(['hp',num2str(i),'mat',num2str(ii)]).tstat.beta';
        actTLat(ii,:,i)     = jstat.tstat.t';

        % for iii = 1:xCol
        %     control =  [score(1:end-tConv*hp(i),1:k) x(1:end-tConv*hp(i),iii+(0:xCol:xCol*(l2-1)))] ;
        %     jstat  = ...
        %         regstats(actualErBoot(1:end-tConv*hp(i),ii,i),control,'linear',whichstats);
        %     nRSquaredSingle(ii,iii,i)  = jstat.adjrsquare;
        %     [jstat.tstat.t, ~, jstat.tstat.pvals] = myhac(actualErBoot(1:end-tConv*hp(i),ii,i),control);
        %     %                                     betaSingle(ii,:,iii+k+1,i,nBoot)  = stats.(['hp',num2str(i),'mat',num2str(ii)]).tstat.beta';
        %     actTAllSingle(ii,iii+(0:xCol:xCol*(l2-1)),i) = jstat.tstat.t(end-l2+1:end)';
        % end

        control =  [score(1:end-tConv*hp(i),1:k) x(1:end-tConv*hp(i),:)];
        jstat  = ...
            regstats(actualErBoot(1:end-tConv*hp(i),ii,i),control,'linear',whichstats);
        % [EstCov,se,coeff] = hac(control,actualErBoot(1:end-tConv*hp(i),ii,i),'bandwidth',12,'display','off');
        [jstat.tstat.t, ~, jstat.tstat.pvals] = myhac(actualErBoot(1:end-tConv*hp(i),ii,i),control);
        nRSquaredAll(ii,i)  = jstat.adjrsquare;
        nBetaAll(ii,:,i)    = jstat.tstat.beta';
        actTAll(ii,:,i)     = jstat.tstat.t';
        rSquaredSingleDiff(ii,:,i)  = nRSquaredSingle(ii,:,i) - nrSquaredLatent;
        rSquaredAllDiff(ii,i)  = nRSquaredAll(ii,i)- nrSquaredLatent;
        % end
    end 
end   
out.actual.rSquaredAll          = nRSquaredAll;
out.actual.betaAll              = nBetaAll;
out.actual.tAll                 = actTAll;
out.actual.rSquaredSingleDiff   = rSquaredSingleDiff; 
out.actual.rSquaredAllDiff      = rSquaredAllDiff; 
out.actual.actTAllSingle        = actTAllSingle; 
% clear  nRSquaredAll nRSquaredAll nBetaAll actTAll rSquaredSingleDiff rSquaredAllDiff actTAllSingle
clearvars -except m k hp latentBoot xBoot tConv erBoot xCol l2 out n actTLat
% whichstats = {'adjrsquare','tstat'};
% rSquaredLat = nan(numel(m),numel(hp),n);
%         beta = nan(numel(m),k+1,numel(hp),n); 

% out.rSquaredLatMed = nan(numel(m),numel(hp));
% out.rSquaredLatLow = nan(numel(m),numel(hp));
% out.rSquaredLatUp = nan(numel(m),numel(hp));

% out.tLatMed = nan(numel(m),k+1,numel(hp));
out.pVal.coeffLat = nan(numel(m),k+1,numel(hp));
% out.tLatUp = nan(numel(m),k+1,numel(hp));
I = numel(hp); 
II = numel(m);  
tstatLat= nan(numel(m),k+1,numel(hp),n);
parfor nBoot = 1:n
    % tstatLat = zeros(numel(m),k+1,numel(hp));
    for i = 1:I
        for ii = 1:II
            % if  m(ii)>hp(i)
            control =  [latentBoot(1:end-tConv*hp(i),1:k,nBoot)];
            % jstat  = ...
            %     regstats(erBoot(1:end-tConv*hp(i),ii,nBoot,i),control,'linear',whichstats);
            [t, ~, ~] = myhac(erBoot(1:end-tConv*hp(i),ii,nBoot,i),control);
            % rSquaredLat(ii,i,nBoot)  = jstat.adjrsquare;
            tstatLat(ii,:,i,nBoot)  = (abs(t)'>abs(actTLat(ii,:,i)));
            %                         beta(ii,:,i,nBoot)  = stats.(['hp',num2str(i),'mat',num2str(ii)]).tstat.beta';
            % end
        end 
    end 
end
out.pVal.coeffLat = mean(tstatLat,4);

% for i = 1:numel(hp)
%     for ii = 1:numel(m)
%         % if  m(ii)>hp(i)
%         % out.rSquaredLatMed(ii,i)    = quantile(permute(rSquared(ii,i,:),[3 1 2]) ,0.5);
%         % out.rSquaredLatLow(ii,i)    = quantile(permute(rSquared(ii,i,:),[3 1 2]) ,0.025);
%         % out.rSquaredLatUp(ii,i)     = quantile(permute(rSquared(ii,i,:),[3 1 2]) ,0.975);
%         % out.tLatMed(ii,:,i)         = quantile(permute(abs(tstat(ii,:,i,:)),[4 2 1 3]) ,0.5);
%         out.pVal.coeffLat(ii,:,i)        = sum(permute(tstat(ii,:,i,:),[4 2 1 3]))/n;
%         % out.tLatUp(ii,:,i)          = quantile(permute(abs(tstat(ii,:,i,:)),[4 2 1 3]) ,0.975);
%         % end
%     end
% end
% out.pVal.coeffLat =  out.tLatPval; 

% tAll                = zeros(numel(m),xCol*l2+k+1,numel(hp));   % Maturity, control variable, holding period
tAll                = nan(numel(m),xCol*l2+k+1,numel(hp),n);   % Maturity, control variable, holding period, draws
% tAllSingle          = nan(numel(m),xCol,numel(hp),n);   % Maturity, control variable, holding period, draws
% rSquaredAll         = nan(numel(m),1,numel(hp),n);          % Maturity, control variable, holding period, draws
% rSquaredAllDiff     = nan(numel(m),1,numel(hp),n);          % Maturity, control variable, holding period, draws
% rSquaredSingle      = nan(numel(m),xCol,numel(hp),n);       % Maturity, control variable, holding period, draws
% rSquaredAllSingleDiff     = nan(numel(m),xCol,numel(hp),n); % Maturity, control variable, holding period, draws
% rSquaredAllSingleDiffCount= zeros(numel(m),xCol,numel(hp)); % Maturity, control variable, holding periods
% rSquaredAllDiffCount     = zeros(numel(m),1,numel(hp)); % Maturity, control variable, holding period

% rSquaredAllSingleDiffCount= nan(numel(m),xCol,numel(hp),n); % Maturity, control variable, holding period, draws
% rSquaredAllDiffCount     = nan(numel(m),1,numel(hp),n); % Maturity, control variable, holding period, draws
I = numel(hp);
II = numel(m);
for nBoot = 1:n
    % nRSquaredSingle         = nan(numel(m),xCol,numel(hp)); % Maturity, control variable, holding period
    % nRSquaredAll            = nan(numel(m),1,numel(hp)); % Maturity, control variable, holding period
    % nRSquaredAllSingleDiff  = nan(numel(m),xCol,numel(hp)); % Maturity, control variable, holding period
    % nRSquaredAllDiff        = nan(numel(m),1,numel(hp)); % Maturity, control variable, holding period
    %                     nBetaAll = nan(numel(m),xCol+k+1,numel(hp));
    % nTAll                   = nan(numel(m),xCol*l2+k+1,numel(hp)); % Maturity, control variable, holding period
    % nTAllSingle             = nan(numel(m),xCol*l2,numel(hp)); % Maturity, control variable, holding period
    for i = 1:I
        for ii = 1:II
            % if  m(ii)>hp(i)
            % for iii = 1:xCol
            %     control =  [latentBoot(1:end-tConv*hp(i),:,nBoot) xBoot(1:end-tConv*hp(i),iii+(0:xCol:xCol*(l2-1)),nBoot)];
            %     % jstat  = ...
            %     %     regstats(erBoot(1:end-tConv*hp(i),ii,nBoot,i),control,'linear',whichstats);
            %     % nRSquaredSingle(ii,iii,i)  = jstat.adjrsquare;
            %     [jstat.tstat.t, ~, jstat.tstat.pvals] = myhac(erBoot(1:end-tConv*hp(i),ii,nBoot,i),control);
            %     nTAllSingle(ii,iii+(0:xCol:xCol*(l2-1)),i) = jstat.tstat.t(end-l2+1:end); 
            % end 
            control =  [latentBoot(1:end-tConv*hp(i),:,nBoot) xBoot(1:end-tConv*hp(i),:,nBoot)];
            % jstat  = ...
            %     regstats(erBoot(1:end-tConv*hp(i),ii,nBoot,i),control,'linear',whichstats);

            [t, ~, ~] = myhac(erBoot(1:end-tConv*hp(i),ii,nBoot,i),control);
            %                                 statsHAC[b, 1:K] <- abs(mod2$coef/SEs)[-1]
            % nRSquaredAll(ii,1,i)  = jstat.adjrsquare;
            %                                 nBetaAll(ii,:,i)  = jstat.tstat.beta';
            tAll(ii,:,i,nBoot)  = abs(t')>abs(out.actual.tAll(ii,:,i)); 
            % nTAllSingle(ii,:,i)  =  abs(nTAllSingle(ii,:,i))>abs(out.actual.actTAllSingle(ii,:,i));

            % control =  [latentBoot(1:end-tConv*hp(i),:,nBoot)];
            % jstat  = ...
            %     regstats(erBoot(1:end-tConv*hp(i),ii,nBoot,i),control,'linear',whichstats);
            % nRSquaredAllDiff(ii,1,i)        = nRSquaredAll(ii,1,i) - rSquaredLat(ii,:,i);
            % nRSquaredAllSingleDiff(ii,:,i)  = nRSquaredSingle(ii,:,i) - rSquaredLat(ii,:,i);
            % end
        end
    end
    % rSquaredSingle(:,:,:,nBoot)             = nRSquaredSingle;
    % rSquaredAll(:,1,:,nBoot)                = nRSquaredAll;
    % rSquaredAllDiff(:,1,:,nBoot)            = nRSquaredAllDiff;
    % rSquaredAllSingleDiff(:,:,:,nBoot)      = nRSquaredAllSingleDiff;
    % rSquaredAllSingleDiffCount = (nRSquaredAllSingleDiff>out.actual.rSquaredSingleDiff)+rSquaredAllSingleDiffCount;
    % rSquaredAllDiffCount       = rSquaredAllDiffCount + (nRSquaredAllDiff>out.actual.rSquaredAllDiff);
    % tAll(ii,:,i,nBoot)                       = tAll + nTAll;
    % tAll(:,:,:,nBoot)                       = nTAll;
    % tAllSingle(:,:,:,nBoot)             = nTAllSingle;
end

% out.rSquaredAllMed      = nan(numel(m),1,numel(hp));      % Maturity, control variable, holding period
% out.rSquaredAllLow      = nan(numel(m),1,numel(hp));      % Maturity, control variable, holding period
% out.rSquaredAllUp       = nan(numel(m),1,numel(hp));      % Maturity, control variable, holding period
% out.rSquaredSingleMed   = nan(numel(m),xCol,numel(hp));   % Maturity, control variable, holding period
% out.rSquaredSingleLow   = nan(numel(m),xCol,numel(hp));   % Maturity, control variable, holding period
% out.rSquaredSingleUp    = nan(numel(m),xCol,numel(hp));   % Maturity, control variable, holding period
% out.rSquaredAllSingleDiffMed    = nan(numel(m),xCol,numel(hp)); % Maturity, control variable, holding period
% out.rSquaredAllSingleDiffLow    = nan(numel(m),xCol,numel(hp)); % Maturity, control variable, holding period
% out.rSquaredAllSingleDiffUp     = nan(numel(m),xCol,numel(hp)); % Maturity, control variable, holding period
% out.pVal.coeffAll = nan(numel(m),xCol*l2+k+1,numel(hp));    % Maturity, control variable, holding period
% out.pVal.rSquaredDiffSingle = nan(numel(m),xCol,numel(hp));    % Maturity, control variable, holding period
% out.pVal.rSquaredDiffAll = nan(numel(m),1,numel(hp));    % Maturity, control variable, holding period
out.pVal.coeffAll =mean(tAll,4);    % Maturity, control variable, holding period
out.pVal.all = tAll;
% out.pVal.rSquaredDiffSingle = nan(numel(m),xCol,numel(hp));    % Maturity, control variable, holding period
% out.pVal.rSquaredDiffAll = nan(numel(m),1,numel(hp));    % Maturity, control variable, holding period
  
% for i = 1:numel(hp)
%     for ii = 1:numel(m)
%         % out.rSquaredSingleMed(ii,:,i)           = quantile(permute(rSquaredSingle(ii,:,i,:),[4 2 1 3]) ,0.5);
%         % out.rSquaredSingleLow(ii,:,i)           = quantile(permute(rSquaredSingle(ii,:,i,:),[4 2 1 3]) ,0.025);
%         % out.rSquaredSingleUp(ii,:,i)            = quantile(permute(rSquaredSingle(ii,:,i,:),[4 2 1 3]) ,0.975);
%         % out.rSquaredAllSingleDiffMed(ii,:,i)    = quantile(permute(rSquaredAllSingleDiff(ii,:,i,:),[4 2 1 3]) ,0.50);
%         % out.rSquaredAllSingleDiffLow(ii,:,i)    = quantile(permute(rSquaredAllSingleDiff(ii,:,i,:),[4 2 1 3]) ,0.167);
%         % out.rSquaredAllSingleDiffUp(ii,:,i)     = quantile(permute(rSquaredAllSingleDiff(ii,:,i,:),[4 2 1 3]) ,0.833);
%         % out.rSquaredAllMed(ii,:,i)     = quantile(permute(rSquaredAll(ii,i,:),[4 2 1 3]) ,0.5);
%         % out.rSquaredAllLow(ii,:,i)     = quantile(permute(rSquaredAll(ii,i,:),[4 2 1 3]) ,0.025);
%         % out.rSquaredAllUp(ii,:,i)      = quantile(permute(rSquaredAll(ii,i,:),[4 2 1 3]) ,0.975);
%         % out.rSquaredAllDiffMed(ii,:,i) = quantile(permute(rSquaredAllDiff(ii,i,:),[4 2 1 3]) ,0.5);
%         % out.rSquaredAllDiffLow(ii,:,i) = quantile(permute(rSquaredAllDiff(ii,i,:),[4 2 1 3]) ,0.025);
%         % out.rSquaredAllDiffUp(ii,:,i)  = quantile(permute(rSquaredAllDiff(ii,i,:),[4 2 1 3]) ,0.975);
%         % out.rSquaredAll(ii,:,i)        = permute(quantile(permute(rSquaredAll(ii,i,:),[4 2 1 3]) ,[.025 0.165 0.5 0.835 .975]), [1 3 2]);
%         % out.rSquaredAllDiff(ii,:,i)    = permute(quantile(permute(rSquaredAllDiff(ii,i,:),[4 2 1 3]) ,[.025 0.165 0.5 0.835 .975]), [1 3 2]);
%         out.pVal.coeffAll(ii,:,i)               = sum(permute(abs(tAll(ii,:,i,:)),[4 2 1 3]))/n;
%         out.pVal.rSquaredDiffSingle(ii,:,i)     = sum(permute(abs(rSquaredAllSingleDiffCount(ii,:,i,:)),[4 2 1 3]))/n; 
%         out.pVal.rSquaredDiffAll(ii,:,i)        = sum(permute(abs(rSquaredAllDiffCount(ii,:,i,:)),[4 2 1 3]))/n; 
%     end
% end



end 

function [x] = lagmatrixbrp(y,l)
% GOAL
% Transorm the matrix y in a matrix of lagged values x such that each row
% of x is made of 1 plus the lagged values of y, from lag 0 to lag l-1;
% INPUTS
% y = matrix of inputs
% l = number of lags
% OUTPUT
[N T]   =   size(y); 
if N >T, 
    y       = y'; 
    [N T]   =   size(y);
end
x      =   zeros(l*N+1, T-l+1);
x(1,:) =   ones(1,T-l+1);
for j = 1:l 
    min = (l*N+1) - j*N + 1;
    max = (l*N+1) - (j-1)*N;
    x(min:max,:) =  y(:,j:(end -(l -(j-1))+1));
end
x     =   x';
end

