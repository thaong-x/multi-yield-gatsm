function out = bootstraapriskpremia(x,y,n,k,m,hp,freq,tConv,typeregression,obsModel,shocks,laggedControls)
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
[coeff,score,~]     = pca(y);



% score*coeff'; % demeaned yield curve
% score = (y(:,:)*coeff); % nondemenead PC
% (mean(y)*coeff)+ score -(y(:,:)*coeff);
% score = (mean(y)*coeff)+ score;
meanY = mean(y);
meanX = mean(x);
lag1 = 1;
lag2 = 1;

switch obsModel
    case 'var'
        latentMdl           = varm(k,lag1);
        %         latentMdl.Constant  = zeros(k,1);
        latentEst           = estimate(latentMdl,score(:,1:k));
        lPhi = [];
        lComp = [];
        for j =1:lag1
            lPhi = [lPhi latentEst.AR{1,j}];
            lComp = [lComp score(lag1-j+1:end-j,1:k)];
        end
        observMdl           = varm(xCol,lag2);
        if shocks
            observEst           = estimate(observMdl,randn(size(x,1),size(x,2)));
        else
            observEst           = estimate(observMdl,x);
        end
        xPhi = [];
        xComp = [];
        for j =1:lag2
            xPhi = [xPhi (1-shocks)*observEst.AR{1,j}];
            xComp = [xComp x(lag2+1-j : end-j,1:xCol)];
        end
        observError         = x(lag2+1:end,1:xCol)-((1-shocks)*observEst.Constant+xPhi*xComp')';
        cObs                = (1-shocks)*observEst.Constant;
        
    case 'regr'
        latentMdl           = varm(k,1);
        %         latentMdl.Constant  = zeros(k,1);
        latentEst           = estimate(latentMdl,score(:,1:k));
        whichstats = {'beta','r'};
        Phi         = zeros(xCol);
        cObs        = zeros(xCol,1);
        observError = zeros(xRow-1,xCol);
        for j = 1:xCol
            stats  = regstats(x(2:end,j),x(1:end-1,j),'linear',whichstats);
            %             stats  = regstats(x(2:end,j)-repmat(meanX,[xRow-1 1]),x(1:end-1,j)-repmat(meanX,[xRow-1 1]),'linear',whichstats);
            Phi(j,j) = stats.beta(2);
            cObs(j)  = stats.beta(1);
            observError(:,j) = stats.r;
        end
    case 'bc'
        [latentEst.AR{1,1}, latentEst.Constant, ~] = est_bc_var(score(:,1:k));
        [observEst.AR{1,1}, observEst.Constant, ~] = est_bc_var(x);
        observError         = x(2:end,1:xCol)-(observEst.Constant+observEst.AR{1,1} * x(1:end-1,1:xCol)')';
        Phi                 = observEst.AR{1,1};
        cObs                = observEst.Constant;
end
latentError         = score(lag1+1:end,1:k)-(latentEst.Constant+lPhi*lComp')';
yErr                = y - (score(:,1:k)*coeff(:,1:k)');
stdYErr             = std(yErr);
cObs              = repmat(cObs,[1  n]);
latentBoot        = zeros(k,n,xRow);
xBoot             = zeros(xCol,n,xRow);
yBoot             = zeros(yCol,n,yRow);
for j =1:lag2
    latentBoot(:,:,j) = repmat(score(j,1:k)',[1  n]);
    xBoot(:,:,j) = repmat((x(j,:))',[1  n]);
end
latentError = latentError(1+size(latentError,1)-size(observError,1):end,:);

cLat = repmat(latentEst.Constant,[1  n]);

for j = lag2+1:yRow
    r = datasample([latentError observError],n);
    lLag = 0;
    xLag = 0;
    for jj =1:lag2
        xLag = [xLag+(1-shocks)*observEst.AR{1,jj}*xBoot(:,:,j-jj)];
    end
    for jj =1:lag1
        lLag = [lLag+latentEst.AR{1,jj}*latentBoot(:,:,j-jj)];
    end
    latentBoot(:,:,j)   =  cLat + lLag + r(:,1:k)'; % latentError(r(:,j-1),:)';
    xBoot(:,:,j)        =  cObs + xLag + r(:,k+1:end)'; % +   observError(r(:,j-1),:)';
    yBoot(:,:,j)        =  (latentBoot(:,:,j)'*coeff(:,1:k)')'  +  diag(stdYErr)*randn(yCol,n);% diag(stdYErr)*yErr(:,:,j);
    %     yBoot(:,:,j)        =   cYld + (latentBoot(:,:,j)'*coeff(:,1:k)')'  ;
end

clear r yErr
latentBoot = permute(latentBoot,[3 1 2]); % [time, number of series, number of bootstraap]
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
    realizedriskpremia = NaN(yRow,n,numel(m),numel(hp)); % [time, bootstraap,maturities,holding periods]
    actualriskpremia = NaN(yRow,numel(m),numel(hp)); % [time, bootstraap,maturities,holding periods]
    for jj = 1:numel(hp)
        for j =1:numel(m)
            if m(j)>hp(jj)
                realizedriskpremia(1:end-tConv*hp(jj),:,j,jj) = -(m(j)-hp(jj))*yBoot(1+tConv*hp(jj):end,:,m(j)-hp(jj))/hp(jj) + m(j)*yBoot(1:end-tConv*hp(jj),:,m(j))/hp(jj) - yBoot(1:end-tConv*hp(jj),:,hp(jj));
                realizedriskpremia(1:end-tConv*hp(jj),:,j,jj) = realizedriskpremia(1:end-tConv*hp(jj),:,j,jj)* hp(jj)/f;
                actualriskpremia(1:end-tConv*hp(jj),j,jj) = -(m(j)-hp(jj))*y(1+tConv*hp(jj):end,m(j)-hp(jj))/hp(jj) + m(j)*y(1:end-tConv*hp(jj),m(j))/hp(jj) - y(1:end-tConv*hp(jj),hp(jj));
                actualriskpremia(1:end-tConv*hp(jj),j,jj) = actualriskpremia(1:end-tConv*hp(jj),j,jj)* hp(jj)/f;
            end
        end
    end
    erBoot = permute(realizedriskpremia,[1 3 2 4]); % [time, maturities, number of bootstraap, holding period]
    actualErBoot = permute(actualriskpremia,[1 2 3]); % [time, maturities, number of bootstraap, holding period]
    clear yBoot
    clear y
    clear realizedriskpremia
    whichstats = {'adjrsquare','tstat'};
    nrSquaredAll     = nan(numel(m),numel(hp));
    nbetaAll = nan(numel(m),xCol+k+1,numel(hp));
    acttAll = nan(numel(m),xCol+k+1,numel(hp));
    for i = 1:numel(hp)
        for ii = 1:numel(m)
            if  m(ii)>hp(i)
                control =  [score(1:end-tConv*hp(i),1:k) x(1:end-tConv*hp(i),:)];
                jstat  = ...
                    regstats(actualErBoot(1:end-tConv*hp(i),ii,i),control,'linear',whichstats);
                [EstCov,se,coeff] = hac(control,actualErBoot(1:end-tConv*hp(i),ii,i),'bandwidth',12,'display','off');
                nrSquaredAll(ii,i)  = jstat.adjrsquare;
                nbetaAll(ii,:,i)  = jstat.tstat.beta';
                acttAll(ii,:,i)  = (coeff./se)';
            end
        end
    end
    out.actual.SquaredAll = nrSquaredAll;
    out.actual.betaAll = nbetaAll;
    out.actual.tAll = acttAll;
    
    if nargin > 7 % perform the regressions
        whichstats = {'adjrsquare','tstat'};
        rSquared = nan(numel(m),numel(hp),n);
        %         beta = nan(numel(m),k+1,numel(hp),n);
        tstat = nan(numel(m),k+1,numel(hp),n);
        out.rSquaredLatMed = nan(numel(m),numel(hp));
        out.rSquaredLatLow = nan(numel(m),numel(hp));
        out.rSquaredLatUp = nan(numel(m),numel(hp));
        %         out.BetaLatMed = nan(numel(m),k+1,numel(hp));
        %         out.BetaLatLow = nan(numel(m),k+1,numel(hp));
        %         out.BetaLatUp = nan(numel(m),k+1,numel(hp));
        out.tLatMed = nan(numel(m),k+1,numel(hp));
        out.tLatPval = nan(numel(m),k+1,numel(hp));
        out.tLatUp = nan(numel(m),k+1,numel(hp));
        for nBoot = 1:n
            for i = 1:numel(hp)
                for ii = 1:numel(m)
                    if  m(ii)>hp(i)
                        control =  [latentBoot(1:end-tConv*hp(i),1:k,nBoot)];
                        jstat  = ...
                            regstats(erBoot(1:end-tConv*hp(i),ii,nBoot,i),control,'linear',whichstats);
                        [EstCov,se,coeff] = hac(control,erBoot(1:end-tConv*hp(i),ii,nBoot,i),'bandwidth',12,'display','off');
                        jstat.tstat.t = (coeff./se);
                        rSquared(ii,i,nBoot)  = jstat.adjrsquare;
                        tstat(ii,:,i,nBoot)  = jstat.tstat.t';
                        %                         beta(ii,:,i,nBoot)  = stats.(['hp',num2str(i),'mat',num2str(ii)]).tstat.beta';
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
                    %                     out.BetaLatMed(ii,:,i)      = quantile(permute(beta(ii,:,i,:),[4 2 1 3]) ,0.5);
                    %                     out.BetaLatLow(ii,:,i)      = quantile(permute(beta(ii,:,i,:),[4 2 1 3]) ,0.025);
                    %                     out.BetaLatUp(ii,:,i)       = quantile(permute(beta(ii,:,i,:),[4 2 1 3]) ,0.975);
                    out.tLatMed(ii,:,i)      = quantile(permute(abs(tstat(ii,:,i,:)),[4 2 1 3]) ,0.5);
                    out.tLatPval(ii,:,i)      = sum(permute(abs(tstat(ii,:,i,:)),[4 2 1 3])>1.96)/n;
                    
                    out.tLatUp(ii,:,i)       = quantile(permute(abs(tstat(ii,:,i,:)),[4 2 1 3]) ,0.975);
                end
            end
        end
        
        switch typeregression
            
            case 'together'
                
                out.rSquaredAllMed = nan(numel(m),numel(hp));
                out.rSquaredAllLow = nan(numel(m),numel(hp));
                out.rSquaredAllUp = nan(numel(m),numel(hp));
                %                 out.BetaAllMed = nan(numel(m),xCol+k+1,numel(hp));
                %                 out.BetaAllLow = nan(numel(m),xCol+k+1,numel(hp));
                %                 out.BetaAllUp = nan(numel(m),xCol+k+1,numel(hp));
                %                 betaAll = nan(numel(m),xCol+k+1,numel(hp),n);
                rSquaredAll = nan(numel(m),numel(hp),n);
                for nBoot = 1:n
                    nrSquaredAll     = nan(numel(m),numel(hp));
                    %                     nbetaAll = nan(numel(m),xCol+k+1,numel(hp));
                    for i = 1:numel(hp)
                        for ii = 1:numel(m)
                            if  m(ii)>hp(i)
                                control =  [latentBoot(1:end-tConv*hp(i),:,nBoot) xBoot(1:end-tConv*hp(i),:,nBoot)];
                                jstat  = ...
                                    regstats(erBoot(1:end-tConv*hp(i),ii,nBoot,i),control,'linear',whichstats);
                                nrSquaredAll(ii,i)  = jstat.adjrsquare;
                                %                                 nbetaAll(ii,:,i)  = jstat.tstat.beta';
                            end
                        end
                    end
                    
                    for i = 1:numel(hp)
                        for ii = 1:numel(m)
                            if  m(ii)>hp(i)
                                control =  [latentBoot(1:end-tConv*hp(i),:,nBoot) xBoot(1:end-tConv*hp(i),:,nBoot)];
                                jstat  = ...
                                    regstats(erBoot(1:end-tConv*hp(i),ii,nBoot,i),control,'linear',whichstats);
                                nrSquaredAll(ii,i)  = jstat.adjrsquare;
                                %                                 nbetaAll(ii,:,i)  = jstat.tstat.beta';
                            end
                        end
                    end
                    
                    rSquaredAll(:,:,nBoot)  = nrSquaredAll;
                    %                     betaAll(:,:,:,nBoot)  = nbetaAll;
                    
                end
                for i = 1:numel(hp)
                    for ii = 1:numel(m)
                        if  m(ii)>hp(i)
                            out.rSquaredAllMed(ii,i)    = quantile(permute(rSquaredAll(ii,i,:),[4 1 3 2]) ,0.5);
                            out.rSquaredAllLow(ii,i)    = quantile(permute(rSquaredAll(ii,i,:),[4 1 3 2]) ,0.025);
                            out.rSquaredAllUp(ii,i)     = quantile(permute(rSquaredAll(ii,i,:),[4 1 3 2]) ,0.975);
                            %                             out.BetaAllMed(ii,:,i)      = quantile(permute(betaAll(ii,:,i,:),[4 2 1 3]) ,0.5);
                            %                             out.BetaAllLow(ii,:,i)      = quantile(permute(betaAll(ii,:,i,:),[4 2 1 3]) ,0.025);
                            %                             out.BetaAllUp(ii,:,i)       = quantile(permute(betaAll(ii,:,i,:),[4 2 1 3]) ,0.975);
                            
                        end
                    end
                end
                
            case 'single'
                out.rSquaredSingleMed = nan(numel(m),xCol,numel(hp));
                out.rSquaredSingleLow = nan(numel(m),xCol,numel(hp));
                out.rSquaredSingleUp = nan(numel(m),xCol,numel(hp));
                %                 out.BetaSingleMed = nan(numel(m),xCol+k+1,xCol,numel(hp));
                %                 out.BetaSingleLow = nan(numel(m),xCol+k+1,xCol,numel(hp));
                %                 out.BetaSingleUp = nan(numel(m),xCol+k+1,xCol,numel(hp));
                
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
                
                out.tAllMed = nan(numel(m),xCol+k+1,numel(hp));
                out.tAllPval = nan(numel(m),xCol+k+1,numel(hp));
                out.tAllUp = nan(numel(m),xCol+k+1,numel(hp));
                %
                %                 out.BetaAllMed = nan(numel(m),xCol+k+1,numel(hp));
                %                 out.BetaAllLow = nan(numel(m),xCol+k+1,numel(hp));
                %                 out.BetaAllUp = nan(numel(m),xCol+k+1,numel(hp));
                %                 out.BetaIncreaseMed = nan(numel(m),xCol+k+1,xCol,numel(hp));
                %                 out.BetaIncreaseLow = nan(numel(m),xCol+k+1,xCol,numel(hp));
                %                 out.BetaIncreaseUp = nan(numel(m),xCol+k+1,xCol,numel(hp));
                %                 out.BetaSingleMed = nan(numel(m),xCol+k+1,xCol,numel(hp));
                %                 out.BetaSingleLow = nan(numel(m),xCol+k+1,xCol,numel(hp));
                %                 out.BetaSingleUp = nan(numel(m),xCol+k+1,xCol,numel(hp));
                
                %                 betaAll             = nan(numel(m),xCol+k+1,numel(hp),n);
                tAll                = nan(numel(m),xCol+k+1,numel(hp),n);
                ttAll               = nan(numel(m),xCol+k+1,numel(hp),n);
                rSquaredAll         = nan(numel(m),numel(hp),n);
                rSquaredAllDiff     = nan(numel(m),numel(hp),n);
                rSquaredSingle      = nan(numel(m),xCol,numel(hp),n);
                rSquaredIncrease    = nan(numel(m),xCol,numel(hp),n);
                parfor nBoot = 1:n
                    nrSquaredSingle = nan(numel(m),xCol,numel(hp));
                    nrSquaredIncrease = nan(numel(m),xCol,numel(hp));
                    nrSquaredAll     = nan(numel(m),numel(hp));
                    nrSquaredAllDiff    = nan(numel(m),numel(hp));
                    %                     nbetaAll = nan(numel(m),xCol+k+1,numel(hp));
%                     ntAll = nan(numel(m),xCol+k+1,numel(hp));
%                     nntAll = nan(numel(m),xCol+k+1,numel(hp));
                    for i = 1:numel(hp)
                        for ii = 1:numel(m)
                            if  m(ii)>hp(i)
%                                 for iii = 1:xCol
%                                     control =  [latentBoot(1:end-tConv*hp(i),:,nBoot) xBoot(1:end-tConv*hp(i),1:iii,nBoot)];
%                                     jstat  = ...
%                                         regstats(erBoot(1:end-tConv*hp(i),ii,nBoot,i),control,'linear',whichstats);
%                                     nrSquaredIncrease(ii,iii,i)  = jstat.adjrsquare;
%                                     %                                     betaIncrease(ii,:,iii+k+1,i,nBoot)  = stats.(['hp',num2str(i),'mat',num2str(ii)]).tstat.beta';
%                                     control =  [latentBoot(1:end-tConv*hp(i),:,nBoot) xBoot(1:end-tConv*hp(i),iii,nBoot)];
%                                     jstat  = ...
%                                         regstats(erBoot(1:end-tConv*hp(i),ii,nBoot,i),control,'linear',whichstats);
%                                     nrSquaredSingle(ii,iii,i)  = jstat.adjrsquare;
%                                     %                                     betaSingle(ii,:,iii+k+1,i,nBoot)  = stats.(['hp',num2str(i),'mat',num2str(ii)]).tstat.beta';
%                                 end
                                
                                control =  xBoot(1:end-tConv*hp(i),:,nBoot);
                                xComp = [];
                                for j =1:laggedControls
                                    xComp = [xComp control(laggedControls+1-j : end-j+1,1:xCol)];
                                end
                                control = movavg(control,'simple',laggedControls);
                                xComp = control(laggedControls:end,:);
                                control =  [latentBoot(laggedControls:end-tConv*hp(i),:,nBoot) xComp];
%                                 jstat  = ...
%                                     regstats(erBoot(13:end-tConv*hp(i),ii,nBoot,i),control,'linear',whichstats);
%                                 [EstCov,se,coeff] = hac(control,erBoot(13:end-tConv*hp(i),ii,nBoot,i),'bandwidth',12,'display','off');
%                                 control =  [latentBoot(1:end-tConv*hp(i),:,nBoot) xBoot(1:end-tConv*hp(i),:,nBoot)];
                                
                                jstat  = ...
                                    regstats(erBoot(laggedControls:end-tConv*hp(i),ii,nBoot,i),control,'linear',whichstats);
                                [EstCov,se,coeff] = hac(control,erBoot(laggedControls:end-tConv*hp(i),ii,nBoot,i),'bandwidth',12,'display','off');
                                jstat.tstat.t = (coeff./se);
                                %                                 statsHAC[b, 1:K] <- abs(mod2$coef/SEs)[-1]
                                nrSquaredAll(ii,i)  = jstat.adjrsquare;
                                %                                 nbetaAll(ii,:,i)  = jstat.tstat.beta';
%                                 ntAll(ii,:,i)  = abs(jstat.tstat.t')>abs(acttAll(ii,:,i));
%                                 nntAll(ii,:,i)  = abs(jstat.tstat.t');
                                
                                control =  [latentBoot(laggedControls:end-tConv*hp(i),:,nBoot)];
                                jstat  = ...
                                    regstats(erBoot(laggedControls:end-tConv*hp(i),ii,nBoot,i),control,'linear',whichstats);
                                nrSquaredAllDiff(ii,i)  = nrSquaredAll(ii,i) - jstat.adjrsquare;
                            end
                        end
                    end
                    rSquaredSingle(:,:,:,nBoot)     = nrSquaredSingle;
                    rSquaredIncrease(:,:,:,nBoot)   = nrSquaredIncrease;
                    rSquaredAll(:,:,nBoot)          = nrSquaredAll;
                    rSquaredAllDiff(:,:,nBoot)      = nrSquaredAllDiff;
                    %                     betaAll(:,:,:,nBoot)            = nbetaAll;
%                     tAll(:,:,:,nBoot)            = ntAll;
%                     ttAll(:,:,:,nBoot)            = nntAll;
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
                            %                             out.BetaAllMed(ii,:,i)      = quantile(permute(betaAll(ii,:,i,:),[4 2 1 3]) ,0.5);
                            %                             out.BetaAllLow(ii,:,i)      = quantile(permute(betaAll(ii,:,i,:),[4 2 1 3]) ,0.025);
                            %                             out.BetaAllUp(ii,:,i)       = quantile(permute(betaAll(ii,:,i,:),[4 2 1 3]) ,0.975);
                            out.tAllMed(ii,:,i)         = quantile(permute(abs(tAll(ii,:,i,:)),[4 2 1 3]) ,0.5);
                            out.tAllPval(ii,:,i)        = sum(permute(abs(tAll(ii,:,i,:)),[4 2 1 3]))/n;
                            out.tAllUp(ii,:,i)          = quantile(permute(abs(ttAll(ii,:,i,:)),[4 2 1 3]) ,0.95);
                        end
                    end
                end
        end
    end
end

