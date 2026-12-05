function out = bootstraapriskpremia2(x,y,n,k,m,hp,freq,tConv,typeregression,obsModel)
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




% Outputs:
% xBoot = % unspanned variable: [time, number of series, number of bootstraap]
% out.yBoot = % yields: [time, number of series/murity, number of bootstraap]
% erBoot = % excess retuen: [time, number of series/murity, number of bootstraap, holding period]

%%%%% test code %%%%%%
% clear
% clc
%
% k = 3;
% n = 100;
% x = cumsum(randn(50,5));
% y = cumsum(randn(50,15));
% m = [6,13,15];
% hp = [1,3,5];
% freq = 'm';
% typeregression = 'all';
% nargin = 8;
%%%%% rnd test code %%%%%%
[xRow, xCol] = size(x);
[yRow, yCol] = size(y);
% [coeff,score,~]     = pca(y);
% score*coeff'; % demeaned yield curve
% score = (y(:,:)*coeff); % nondemenead PC
% (mean(y)*coeff)+ score -(y(:,:)*coeff);
% score = (mean(y)*coeff)+ score;
% latentMdl           = varm(k,1);
% latentEst           = estimate(latentMdl,score(:,1:k));
% latentError         = score(2:end,1:k)-(latentEst.Constant+latentEst.AR{1,1}*score(1:end-1,1:k)')';
% yErr                = y - (score(:,1:k)*coeff(:,1:k)') - 0*repmat(mean(y),yRow,1);
% stdYErr             = std(yErr);
switch obsModel
    case 'var'
        observMdl           = varm(xCol,1);
        observEst           = estimate(observMdl,x);
        observError         = x(2:end,1:xCol)-(observEst.Constant+observEst.AR{1,1} * x(1:end-1,1:xCol)')';
        Phi                 = observEst.AR{1,1};
        cObs                = observEst.Constant;
        clear observMdl observEst
    case 'regr'
        whichstats = {'beta','r'};
        Phi         = zeros(xCol);
        cObs        = zeros(xCol,1);
        observError = zeros(xRow-1,xCol);
        for j = 1:xCol
            stats  = regstats(x(2:end,j),x(1:end-1,j),'linear',whichstats);
            Phi(j,j) = stats.beta(2);
            cObs(j)  = stats.beta(1);
            observError(:,j) = stats.r;
        end
        whichstats = {'beta','r'};
        Rho         = zeros(yCol);
        cY        = zeros(yCol,1);
        yError = zeros(yRow-1,yCol);
        for j = 1:yCol
            stats  = regstats(y(2:end,j),y(1:end-1,j),'linear',whichstats);
            Rho(j,j) = stats.beta(2);
            cY(j)  = stats.beta(1);
            yError(:,j) = stats.r;
        end
end
cObs              = repmat(cObs,[1  n]);
cY                = repmat(cY,[1  n]);
xBoot             = zeros(xCol,n,xRow);
yBoot             = zeros(yCol,n,yRow);
xBoot(:,:,1)      = repmat((x(1,:))',[1  n]); % [number of series, number of bootstraap, time]
yBoot(:,:,1)      = repmat(1*(y(1,:))',[1  n]); % [number of series/murity, number of bootstraap, time]

% yBoot(:,:,1)      = repmat(y(1,:)',[1  n]); % [number of series/murity, number of bootstraap, time]

% r1 = randi(yRow-1,n,yRow);
r = zeros(yRow-1,n);
for j = 1:n
    r(:,j) = datasample(1:yRow-1,yRow-1,'Replace',true)';
end
r = r';
for j = 2:yRow
    xBoot(:,:,j)        =   cObs+Phi*xBoot(:,:,j-1)       +   observError(r(:,j-1),:)';
    yBoot(:,:,j)        =   cY+Rho*yBoot(:,:,j-1)       +   yError(r(:,j-1),:)';
end
% [coeff,score,~]     = pca(y);
% score*coeff'; % demeaned yield curve
% score = (y(:,:)*coeff); % nondemenead PC
% (mean(y)*coeff)+ score -(y(:,:)*coeff);
% score = (mean(y)*coeff)+ score;

latentBoot        = zeros(xRow,k,n);
for j = 1:n
    [coeff,score,~]     = pca(permute(yBoot(:,j,:),[3 1 2]));
    score = (mean(permute(yBoot(:,j,:),[3 1 2]))*coeff)+ score;
    latentBoot(:,:,j)   = score(:,1:k); 
end
clear r yErr

xBoot = permute(xBoot,[3 1 2]); % [time, number of series, number of bootstraap]
% out.yBoot = permute(yBoot,[3 1 2]); % [time, number of series, number of bootstraap]


if nargin > 4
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
    % This part of the code assumes that the yields of all murities are
    % provided a inputs.
    yBoot = permute(yBoot,[3 2 1]);
    realizedriskpremia = NaN(yRow,n,yCol,numel(hp)); % [time, bootstraap,maturities,holding periods]
    for jj = 1:numel(hp)
        for j =1:numel(m)
            if m(j)>hp(jj)
                realizedriskpremia(1:end-tConv*hp(jj),:,j,jj) = -(m(j)-hp(jj))*yBoot(1+tConv*hp(jj):end,:,m(j)-hp(jj))/hp(jj) + m(j)*yBoot(1:end-tConv*hp(jj),:,m(j))/hp(jj) - yBoot(1:end-tConv*hp(jj),:,hp(jj));
                realizedriskpremia(1:end-tConv*hp(jj),:,j,jj) = realizedriskpremia(1:end-tConv*hp(jj),:,j,jj)* hp(jj)/f;
            end
        end
    end
    erBoot = permute(realizedriskpremia,[1 3 2 4]); % [time, maturities, number of bootstraap, holding period]
    clear y
    clear realizedriskpremia
    if nargin > 7 % perform the regressions
        whichstats = {'adjrsquare','tstat'};
        rSquared = nan(numel(m),numel(hp),n);
        beta = nan(numel(m),k+1,numel(hp),n);
        out.rSquaredLatMed = nan(numel(m),numel(hp));
        out.rSquaredLatLow = nan(numel(m),numel(hp));
        out.rSquaredLatUp = nan(numel(m),numel(hp));
        out.BetaLatMed = nan(numel(m),k+1,numel(hp));
        out.BetaLatLow = nan(numel(m),k+1,numel(hp));
        out.BetaLatUp = nan(numel(m),k+1,numel(hp));
        for nBoot = 1:n
            for i = 1:numel(hp)
                for ii = 1:numel(m)
                    if  m(ii)>hp(i)
                        control =  [latentBoot(1:end-tConv*hp(i),1:k,nBoot)];
                        stats.(['hp',num2str(i),'mat',num2str(ii)])  = ...
                            regstats(erBoot(1:end-tConv*hp(i),ii,nBoot,i),control,'linear',whichstats);
                        rSquared(ii,i,nBoot)  = stats.(['hp',num2str(i),'mat',num2str(ii)]).adjrsquare;
                        beta(ii,:,i,nBoot)  = stats.(['hp',num2str(i),'mat',num2str(ii)]).tstat.beta';
                    end
                end
            end
        end
        for i = 1:numel(hp)
            for ii = 1:numel(m)
                if  m(ii)>hp(i)
                    out.rSquaredLatMed(ii,i)    = quantile(permute(rSquared(ii,i,:),[3 1 2]) ,0.5);
                    out.rSquaredLatLow(ii,i)    = quantile(permute(rSquared(ii,i,:),[3 1 2]) ,0.025);
                    out.rSquaredLatUp(ii,i)     = quantile(permute(rSquared(ii,i,:),[3 1 2]) ,0.975);
                    out.BetaLatMed(ii,:,i)      = quantile(permute(beta(ii,:,i,:),[4 2 1 3]) ,0.5);
                    out.BetaLatLow(ii,:,i)      = quantile(permute(beta(ii,:,i,:),[4 2 1 3]) ,0.025);
                    out.BetaLatUp(ii,:,i)       = quantile(permute(beta(ii,:,i,:),[4 2 1 3]) ,0.975);
                end
            end
        end
        
        switch typeregression
            
            case 'together'
                
                out.rSquaredAllMed = nan(numel(m),numel(hp));
                out.rSquaredAllLow = nan(numel(m),numel(hp));
                out.rSquaredAllUp = nan(numel(m),numel(hp));
                out.BetaAllMed = nan(numel(m),xCol+k+1,numel(hp));
                out.BetaAllLow = nan(numel(m),xCol+k+1,numel(hp));
                out.BetaAllUp = nan(numel(m),xCol+k+1,numel(hp));
                betaAll = nan(numel(m),xCol+k+1,numel(hp),n);
                rSquaredAll = nan(numel(m),numel(hp),n);
                parfor nBoot = 1:n
                    nrSquaredAll     = nan(numel(m),numel(hp));
                    nbetaAll = nan(numel(m),xCol+k+1,numel(hp));
                    for i = 1:numel(hp)
                        for ii = 1:numel(m)
                            if  m(ii)>hp(i)
                                
                                control =  [latentBoot(1:end-tConv*hp(i),:,nBoot) xBoot(1:end-tConv*hp(i),:,nBoot)];
                                jstat  = ...
                                    regstats(erBoot(1:end-tConv*hp(i),ii,nBoot,i),control,'linear',whichstats);
                                nrSquaredAll(ii,i)  = jstat.adjrsquare;
                                nbetaAll(ii,:,i)  = jstat.tstat.beta';
                                
                            end
                        end
                    end
                    rSquaredAll(:,:,nBoot)  = nrSquaredAll;
                    betaAll(:,:,:,nBoot)  = nbetaAll;
                    
                end
                for i = 1:numel(hp)
                    for ii = 1:numel(m)
                        if  m(ii)>hp(i)
                            out.rSquaredAllMed(ii,i)    = quantile(permute(rSquaredAll(ii,i,:),[4 1 3 2]) ,0.5);
                            out.rSquaredAllLow(ii,i)    = quantile(permute(rSquaredAll(ii,i,:),[4 1 3 2]) ,0.025);
                            out.rSquaredAllUp(ii,i)     = quantile(permute(rSquaredAll(ii,i,:),[4 1 3 2]) ,0.975);
                            out.BetaAllMed(ii,:,i)      = quantile(permute(betaAll(ii,:,i,:),[4 2 1 3]) ,0.5);
                            out.BetaAllLow(ii,:,i)      = quantile(permute(betaAll(ii,:,i,:),[4 2 1 3]) ,0.025);
                            out.BetaAllUp(ii,:,i)       = quantile(permute(betaAll(ii,:,i,:),[4 2 1 3]) ,0.975);
                            
                        end
                    end
                end
                
            case 'single'
                out.rSquaredSingleMed = nan(numel(m),xCol,numel(hp));
                out.rSquaredSingleLow = nan(numel(m),xCol,numel(hp));
                out.rSquaredSingleUp = nan(numel(m),xCol,numel(hp));
                out.BetaSingleMed = nan(numel(m),xCol+k+1,xCol,numel(hp));
                out.BetaSingleLow = nan(numel(m),xCol+k+1,xCol,numel(hp));
                out.BetaSingleUp = nan(numel(m),xCol+k+1,xCol,numel(hp));
                
                betaSingle = nan(numel(m),xCol+k+1,xCol,numel(hp),n);
                betaIncrease = nan(numel(m),xCol+k+1,xCol,numel(hp),n);
                rSquaredSingle = nan(numel(m),xCol,numel(hp),n);
                for nBoot = 1:n
                    nrSquaredSingle = nan(numel(m),xCol,numel(hp));
                    for i = 1:numel(hp)
                        for ii = 1:numel(m)
                            if  m(ii)>hp(i)
                                
                                for iii = 1:xCol
                                    control =  [latentBoot(1:end-tConv*hp(i),:,nBoot) xBoot(1:end-tConv*hp(i),iii,nBoot)];
                                    jstat  = ...
                                        regstats(erBoot(1:end-tConv*hp(i),ii,nBoot,i),control,'linear',whichstats);
                                    nrSquaredSingle(ii,iii,i)  = jstat.adjrsquare;
                                    %                                     betaSingle(ii,:,iii+k+1,i,nBoot)  = stats.(['hp',num2str(i),'mat',num2str(ii)]).tstat.beta';
                                end
                            end
                        end
                    end
                    rSquaredSingle(:,:,:,nBoot) = nrSquaredSingle;
                    
                end
                for i = 1:numel(hp)
                    for ii = 1:numel(m)
                        if  m(ii)>hp(i)
                            for iii = 1:xCol
                                out.rSquaredSingleMed(ii,iii,i) = quantile(permute(rSquaredSingle(ii,iii,i,:),[4 1 3 2]) ,0.5);
                                out.rSquaredSingleLow(ii,iii,i) = quantile(permute(rSquaredSingle(ii,iii,i,:),[4 1 3 2]) ,0.025);
                                out.rSquaredSingleUp(ii,iii,i) = quantile(permute(rSquaredSingle(ii,iii,i,:),[4 1 3 2]) ,0.975);
                            end
                        end
                    end
                end
                
            case 'increasing'
                
                out.rSquaredIncreaseMed = nan(numel(m),xCol,numel(hp));
                out.rSquaredIncreaseLow = nan(numel(m),xCol,numel(hp));
                out.rSquaredIncreaseUp = nan(numel(m),xCol,numel(hp));
                out.BetaIncreaseMed = nan(numel(m),xCol+k+1,xCol,numel(hp));
                out.BetaIncreaseLow = nan(numel(m),xCol+k+1,xCol,numel(hp));
                out.BetaIncreaseUp = nan(numel(m),xCol+k+1,xCol,numel(hp));
                rSquaredIncrease = nan(numel(m),xCol,numel(hp),n);
                parfor nBoot = 1:n
                    nrSquaredIncrease = nan(numel(m),xCol,numel(hp));
                    for i = 1:numel(hp)
                        for ii = 1:numel(m)
                            if  m(ii)>hp(i)
                                for iii = 1:xCol
                                    control =  [latentBoot(1:end-tConv*hp(i),:,nBoot) xBoot(1:end-tConv*hp(i),1:iii,nBoot)];
                                    jstat  = ...
                                        regstats(erBoot(1:end-tConv*hp(i),ii,nBoot,i),control,'linear',whichstats);
                                    nrSquaredIncrease(ii,iii,i)  = jstat.adjrsquare;
                                    %                                     betaIncrease(ii,:,iii+k+1,i,nBoot)  = stats.(['hp',num2str(i),'mat',num2str(ii)]).tstat.beta';
                                end
                            end
                        end
                    end
                    rSquaredIncrease(:,:,:,nBoot) = nrSquaredIncrease;
                    
                end
                for i = 1:numel(hp)
                    for ii = 1:numel(m)
                        if  m(ii)>hp(i)
                            for iii = 1:xCol
                                out.rSquaredIncreaseMed(ii,iii,i) = quantile(permute(rSquaredIncrease(ii,iii,i,:),[4 1 3 2]) ,0.5);
                                out.rSquaredIncreaseLow(ii,iii,i) = quantile(permute(rSquaredIncrease(ii,iii,i,:),[4 1 3 2]) ,0.025);
                                out.rSquaredIncreaseUp(ii,iii,i) = quantile(permute(rSquaredIncrease(ii,iii,i,:),[4 1 3 2]) ,0.975);
                            end
                        end
                    end
                end
                
            case 'all'
                out.rSquaredAllMed = nan(numel(m),numel(hp));
                out.rSquaredAllLow = nan(numel(m),numel(hp));
                out.rSquaredAllUp = nan(numel(m),numel(hp));
                out.rSquaredSingleMed = nan(numel(m),xCol,numel(hp));
                out.rSquaredSingleLow = nan(numel(m),xCol,numel(hp));
                out.rSquaredSingleUp = nan(numel(m),xCol,numel(hp));
                out.rSquaredIncreaseMed = nan(numel(m),xCol,numel(hp));
                out.rSquaredIncreaseLow = nan(numel(m),xCol,numel(hp));
                out.rSquaredIncreaseUp = nan(numel(m),xCol,numel(hp));
                
                out.BetaAllMed = nan(numel(m),xCol+k+1,numel(hp));
                out.BetaAllLow = nan(numel(m),xCol+k+1,numel(hp));
                out.BetaAllUp = nan(numel(m),xCol+k+1,numel(hp));
                out.BetaIncreaseMed = nan(numel(m),xCol+k+1,xCol,numel(hp));
                out.BetaIncreaseLow = nan(numel(m),xCol+k+1,xCol,numel(hp));
                out.BetaIncreaseUp = nan(numel(m),xCol+k+1,xCol,numel(hp));
                out.BetaSingleMed = nan(numel(m),xCol+k+1,xCol,numel(hp));
                out.BetaSingleLow = nan(numel(m),xCol+k+1,xCol,numel(hp));
                out.BetaSingleUp = nan(numel(m),xCol+k+1,xCol,numel(hp));
                
                betaSingle          = nan(numel(m),xCol+k+1,xCol,numel(hp),n);
                betaIncrease        = nan(numel(m),xCol+k+1,xCol,numel(hp),n);
                betaAll             = nan(numel(m),xCol+k+1,numel(hp),n);
                rSquaredAll         = nan(numel(m),numel(hp),n);
                rSquaredAllDiff     = nan(numel(m),numel(hp),n);
                rSquaredSingle      = nan(numel(m),xCol,numel(hp),n);
                rSquaredIncrease    = nan(numel(m),xCol,numel(hp),n);
                parfor nBoot = 1:n
                    nrSquaredSingle = nan(numel(m),xCol,numel(hp));
                    nrSquaredIncrease = nan(numel(m),xCol,numel(hp));
                    nrSquaredAll     = nan(numel(m),numel(hp));
                    nrSquaredAllDiff    = nan(numel(m),numel(hp));
                    nbetaAll = nan(numel(m),xCol+k+1,numel(hp));
                    for i = 1:numel(hp)
                        for ii = 1:numel(m)
                            if  m(ii)>hp(i)                                
                                for iii = 1:xCol
                                    control =  [latentBoot(1:end-tConv*hp(i),:,nBoot) xBoot(1:end-tConv*hp(i),1:iii,nBoot)];
                                    jstat  = ...
                                        regstats(erBoot(1:end-tConv*hp(i),ii,nBoot,i),control,'linear',whichstats);
                                    nrSquaredIncrease(ii,iii,i)  = jstat.adjrsquare;
                                    %                                     betaIncrease(ii,:,iii+k+1,i,nBoot)  = stats.(['hp',num2str(i),'mat',num2str(ii)]).tstat.beta';
                                    control =  [latentBoot(1:end-tConv*hp(i),:,nBoot) xBoot(1:end-tConv*hp(i),iii,nBoot)];
                                    jstat  = ...
                                        regstats(erBoot(1:end-tConv*hp(i),ii,nBoot,i),control,'linear',whichstats);
                                    nrSquaredSingle(ii,iii,i)  = jstat.adjrsquare;
                                    %                                     betaSingle(ii,:,iii+k+1,i,nBoot)  = stats.(['hp',num2str(i),'mat',num2str(ii)]).tstat.beta';
                                end                                
                                control =  [latentBoot(1:end-tConv*hp(i),:,nBoot) xBoot(1:end-tConv*hp(i),:,nBoot)];
                                jstat  = ...
                                    regstats(erBoot(1:end-tConv*hp(i),ii,nBoot,i),control,'linear',whichstats);
                                nrSquaredAll(ii,i)  = jstat.adjrsquare;
                                nbetaAll(ii,:,i)  = jstat.tstat.beta';
                                
                                control =  [latentBoot(1:end-tConv*hp(i),:,nBoot)];
                                jstat  = ...
                                    regstats(erBoot(1:end-tConv*hp(i),ii,nBoot,i),control,'linear',whichstats);
                                nrSquaredAllDiff(ii,i)  = nrSquaredAll(ii,i) - jstat.adjrsquare;
                            end
                        end
                    end
                    rSquaredSingle(:,:,:,nBoot)     = nrSquaredSingle;
                    rSquaredIncrease(:,:,:,nBoot)   = nrSquaredIncrease;
                    rSquaredAll(:,:,nBoot)          = nrSquaredAll;
                    rSquaredAllDiff(:,:,nBoot)      = nrSquaredAllDiff;
                    betaAll(:,:,:,nBoot)            = nbetaAll;
                end
                for i = 1:numel(hp)
                    for ii = 1:numel(m)
                        if  m(ii)>hp(i)
                            for iii = 1:xCol
                                out.rSquaredIncreaseMed(ii,iii,i) = quantile(permute(rSquaredIncrease(ii,iii,i,:),[4 1 3 2]) ,0.5);
                                out.rSquaredIncreaseLow(ii,iii,i) = quantile(permute(rSquaredIncrease(ii,iii,i,:),[4 1 3 2]) ,0.025);
                                out.rSquaredIncreaseUp(ii,iii,i) = quantile(permute(rSquaredIncrease(ii,iii,i,:),[4 1 3 2]) ,0.975);
                                out.rSquaredSingleMed(ii,iii,i) = quantile(permute(rSquaredSingle(ii,iii,i,:),[4 1 3 2]) ,0.5);
                                out.rSquaredSingleLow(ii,iii,i) = quantile(permute(rSquaredSingle(ii,iii,i,:),[4 1 3 2]) ,0.025);
                                out.rSquaredSingleUp(ii,iii,i) = quantile(permute(rSquaredSingle(ii,iii,i,:),[4 1 3 2]) ,0.975);
                                
                                %                                     out.BetaIncreaseMed(ii,:,iii,i)      = quantile(permute(betaIncrease(ii,:,iii,i,:),[5 2 1 3 4]) ,0.5);
                                %                                     out.BetaIncreaseLow(ii,:,iii,i)      = quantile(permute(betaIncrease(ii,:,iii,i,:),[5 2 1 3 4]) ,0.025);
                                %                                     out.BetaIncreaseUp(ii,:,iii,i)       = quantile(permute(betaIncrease(ii,:,iii,i,:),[5 2 1 3 4]) ,0.975);
                                %                                     out.BetaSingleMed(ii,:,iii,i)      = quantile(permute(betaSingle(ii,:,iii,i,:),[5 2 1 3 4]) ,0.5);
                                %                                     out.BetaSingleLow(ii,:,iii,i)      = quantile(permute(betaSingle(ii,:,iii,i,:),[5 2 1 3 4]) ,0.025);
                                %                                     out.BetaSingleUp(ii,:,iii,i)       = quantile(permute(betaSingle(ii,:,iii,i,:),[5 2 1 3 4]) ,0.975);
                            end
                            
                            out.rSquaredAllMed(ii,i)    = quantile(permute(rSquaredAll(ii,i,:),[4 1 3 2]) ,0.5);
                            out.rSquaredAllLow(ii,i)    = quantile(permute(rSquaredAll(ii,i,:),[4 1 3 2]) ,0.025);
                            out.rSquaredAllUp(ii,i)     = quantile(permute(rSquaredAll(ii,i,:),[4 1 3 2]) ,0.975);
                            out.rSquaredAllDiffMed(ii,i)= quantile(permute(rSquaredAllDiff(ii,i,:),[4 1 3 2]) ,0.5);
                            out.rSquaredAllDiffLow(ii,i)= quantile(permute(rSquaredAllDiff(ii,i,:),[4 1 3 2]) ,0.025);
                            out.rSquaredAllDiffUp(ii,i) = quantile(permute(rSquaredAllDiff(ii,i,:),[4 1 3 2]) ,0.975);
                            out.rSquaredAll(ii,i,:)     = permute(quantile(permute(rSquaredAll(ii,i,:),[4 1 3 2]) ,[.025 0.165 0.5 0.835 .975]), [1 3 2]);
                            out.rSquaredAllDiff(ii,i,:) = permute(quantile(permute(rSquaredAllDiff(ii,i,:),[4 1 3 2]) ,[.025 0.165 0.5 0.835 .975]), [1 3 2]);
                            out.BetaAllMed(ii,:,i)      = quantile(permute(betaAll(ii,:,i,:),[4 2 1 3]) ,0.5);
                            out.BetaAllLow(ii,:,i)      = quantile(permute(betaAll(ii,:,i,:),[4 2 1 3]) ,0.025);
                            out.BetaAllUp(ii,:,i)       = quantile(permute(betaAll(ii,:,i,:),[4 2 1 3]) ,0.975);
                        end
                    end
                end
        end
    end
end

