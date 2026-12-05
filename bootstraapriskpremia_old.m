function out = bootstraapriskpremia_old(x,y,n,k,m,hp,freq,typeregression)
% this code implements the procedure of Michael D. Bauer and James D.
% Hamilton
% Inputs:
% 'x' and 'y', those are unspanned variables and yields, respectively
% 'n' is the size of the boostraap
% 'k' is the numner of yield factors included in the analysis
% 'm' are the murities of the bonds
% 'hp' is the holding period of the returns
% 'freq' is the frequency of the data:'d','w','m','q','y';
% 'regHp' are the holding periods for which once wants to make the robust
% 'regMat' are the maturities for which once wants to make the robust regression
% 'namevar'
%




% Outputs:
% out.xBoot = % unspanned variable: [time, number of series, number of bootstraap]
% out.yBoot = % yields: [time, number of series/murity, number of bootstraap]
% out.erBoot = % excess retuen: [time, number of series/murity, number of bootstraap, holding period]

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
if xRow < xCol
    x = x';
    [~, xCol] = size(x);
end
if yRow < yCol
    x = x';
    [yRow, yCol] = size(y);
end
[coeff,score,~]     = pca(y);
latentMdl           =  varm(k,1);

latentEst           = estimate(latentMdl,score(:,1:k));
latentError         = score(2:end,1:k)-(latentEst.Constant+latentEst.AR{1,1}*score(1:end-1,1:k)')';
yErr                = y - (score(:,1:k)*coeff(:,1:k)')- repmat(mean(y),yRow,1);
stdYErr             = std(yErr);
observMdl           = varm(xCol,1);
observEst           = estimate(observMdl,x);
observError         = x(2:end,1:xCol)-(observEst.Constant+observEst.AR{1,1} * x(1:end-1,1:xCol)')';
latentBoot(:,:,1) = 0*repmat(score(1,1:k)',[1  n]); % [number of series, number of bootstraap, time]
xBoot(:,:,1)      = repmat(x(1,:)',[1  n]); % [number of series, number of bootstraap, time]
yBoot(:,:,1)      = repmat(y(1,:)',[1  n]); % [number of series/murity, number of bootstraap, time]
for j = 2:yRow
    r                   =   randi(yRow-1,n,1);
    bootLatErr          =   latentError(r,:)';
    bootObsErr          =   observError(r,:)';
    latentBoot(:,:,j)   =   repmat(latentEst.Constant,[1  n])+latentEst.AR{1,1}*latentBoot(:,:,j-1) + bootLatErr;
    xBoot(:,:,j)        =   repmat(observEst.Constant,[1  n])+observEst.AR{1,1}*xBoot(:,:,j-1) + bootObsErr;
    yBoot(:,:,j)        =   repmat(mean(y)',[1  n]) + (latentBoot(:,:,j)'*coeff(:,1:k)')' +0*diag(stdYErr)*randn(yCol,n);
end
out.score = score; % [time, number of series, number of bootstraap]

out.latentBoot = permute(latentBoot,[3 1 2]); % [time, number of series, number of bootstraap]
out.xBoot = permute(xBoot,[3 1 2]); % [time, number of series, number of bootstraap]
out.yBoot = permute(yBoot,[3 1 2]); % [time, number of series, number of bootstraap]


if nargin > 4
    switch freq % get the right frequency
        case 'd'
            f = 252;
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
                realizedriskpremia(1:end-hp(jj),:,j,jj) = -(m(j)-hp(jj))*yBoot(1+hp(jj):end,:,m(j)-hp(jj))/hp(jj) + m(j)*yBoot(1:end-hp(jj),:,m(j))/hp(jj) - yBoot(1:end-hp(jj),:,hp(jj));
                realizedriskpremia(1:end-hp(jj),:,j,jj) = realizedriskpremia(1:end-hp(jj),:,j,jj)* hp(jj)/f;
            end
        end
    end
    out.erBoot = permute(realizedriskpremia,[1 3 2 4]); % [time, maturities, number of bootstraap, holding period]
    
    if nargin > 7 % perform the regressions
        whichstats = {'adjrsquare'};
        rSquared = nan(numel(m),numel(hp),n);
        out.rSquaredLatMed = nan(numel(m),numel(hp));
        out.rSquaredLatLow = nan(numel(m),numel(hp));
        out.rSquaredLatUp = nan(numel(m),numel(hp));
        parfor nBoot = 1:n
            for i = 1:numel(hp)
                for ii = 1:numel(m)
                    if  m(ii)>hp(i)
                        control =  [out.latentBoot(1:end-hp(i),:,nBoot)];
                        stats.(['hp',num2str(i),'mat',num2str(ii)])  = ...
                            %                             regstats(out.erBoot(1:end-hp(i),ii,nBoot,i),control,'linear',whichstats);
                        jstats = ...
                            regstats(out.erBoot(1:end-hp(i),ii,nBoot,i),control,'linear',whichstats);
                        
                        %                         rSquared(ii,i,nBoot)  = stats.(['hp',num2str(i),'mat',num2str(ii)]).adjrsquare;
                        rSquared(ii,i,nBoot)  = jstats.adjrsquare;
                    end
                end
            end
        end
        for i = 1:numel(hp)
            for ii = 1:numel(m)
                if  m(ii)>hp(i)
                    out.rSquaredLatMed(ii,i) = quantile(permute(rSquared(ii,i,:),[3 1 2]) ,0.5);
                    out.rSquaredLatLow(ii,i) = quantile(permute(rSquared(ii,i,:),[3 1 2]) ,0.025);
                    out.rSquaredLatUp(ii,i) = quantile(permute(rSquared(ii,i,:),[3 1 2]) ,0.975);
                end
            end
        end
        
        switch typeregression
            
            case 'together'
                out.rSquaredAllMed = nan(numel(m),numel(hp));
                out.rSquaredAllLow = nan(numel(m),numel(hp));
                out.rSquaredAllUp = nan(numel(m),numel(hp));
                
                rSquared = nan(numel(m),numel(hp),n);
                for nBoot = 1:n
                    for i = 1:numel(hp)
                        for ii = 1:numel(m)
                            if  m(ii)>hp(i)
                                control =  [out.latentBoot(1:end-hp(i),:,nBoot) out.xBoot(1:end-hp(i),:,nBoot)];
                                stats.(['hp',num2str(i),'mat',num2str(ii)])  = ...
                                    regstats(out.erBoot(1:end-hp(i),ii,nBoot,i),control,'linear',whichstats);
                                rSquared(ii,i,nBoot)  = stats.(['hp',num2str(i),'mat',num2str(ii)]).adjrsquare;
                            end
                        end
                    end
                end
                for i = 1:numel(hp)
                    for ii = 1:numel(m)
                        if  m(ii)>hp(i)
                            out.rSquaredAllMed(ii,i) = quantile(permute(rSquared(ii,i,:),[3 1 2]) ,0.5);
                            out.rSquaredAllLow(ii,i) = quantile(permute(rSquared(ii,i,:),[3 1 2]) ,0.025);
                            out.rSquaredAllUp(ii,i) = quantile(permute(rSquared(ii,i,:),[3 1 2]) ,0.975);
                        end
                    end
                end
            case 'single'
                
                out.rSquaredSingleMed = nan(numel(m),xCol,numel(hp));
                out.rSquaredSingleLow = nan(numel(m),xCol,numel(hp));
                out.rSquaredSingleUp = nan(numel(m),xCol,numel(hp));
                
                rSquared = nan(numel(m),xCol,numel(hp),n);
                for nBoot = 1:n
                    for i = 1:numel(hp)
                        for ii = 1:numel(m)
                            if  m(ii)>hp(i)
                                for iii = 1:xCol
                                    control =  [out.latentBoot(1:end-hp(i),:,nBoot) out.xBoot(1:end-hp(i),iii,nBoot)];
                                    stats.(['hp',num2str(i),'mat',num2str(ii),'nVar',num2str(iii)])  = ...
                                        regstats(out.erBoot(1:end-hp(i),ii,nBoot,i),control,'linear',whichstats);
                                    rSquared(ii,iii,i,nBoot)  = stats.(['hp',num2str(i),'mat',num2str(ii),'nVar',num2str(iii)]).adjrsquare;
                                end
                            end
                        end
                    end
                end
                for i = 1:numel(hp)
                    for ii = 1:numel(m)
                        if  m(ii)>hp(i)
                            for iii = 1:xCol
                                out.rSquaredSingleMed(ii,iii,i) = quantile(permute(rSquared(ii,iii,i,:),[4 1 3 2]) ,0.5);
                                out.rSquaredSingleLow(ii,iii,i) = quantile(permute(rSquared(ii,iii,i,:),[4 1 3 2]) ,0.025);
                                out.rSquaredSingleUp(ii,iii,i) = quantile(permute(rSquared(ii,iii,i,:),[4 1 3 2]) ,0.975);
                            end
                        end
                    end
                end
            case 'increasing'
                
                out.rSquaredIncreaseMed = nan(numel(m),xCol,numel(hp));
                out.rSquaredIncreaseLow = nan(numel(m),xCol,numel(hp));
                out.rSquaredIncreaseUp = nan(numel(m),xCol,numel(hp));
                
                rSquared = nan(numel(m),xCol,numel(hp),n);
                for nBoot = 1:n
                    for i = 1:numel(hp)
                        for ii = 1:numel(m)
                            if  m(ii)>hp(i)
                                for iii = 1:xCol
                                    control =  [out.latentBoot(1:end-hp(i),:,nBoot) out.xBoot(1:end-hp(i),1:iii,nBoot)];
                                    stats.(['hp',num2str(i),'mat',num2str(ii),'nVar',num2str(iii)])  = ...
                                        regstats(out.erBoot(1:end-hp(i),ii,nBoot,i),control,'linear',whichstats);
                                    rSquared(ii,iii,i,nBoot)  = stats.(['hp',num2str(i),'mat',num2str(ii),'nVar',num2str(iii)]).adjrsquare;
                                end
                            end
                        end
                    end
                end
                for i = 1:numel(hp)
                    for ii = 1:numel(m)
                        if  m(ii)>hp(i)
                            for iii = 1:xCol
                                out.rSquaredIncreaseMed(ii,iii,i) = quantile(permute(rSquared(ii,iii,i,:),[4 1 3 2]) ,0.5);
                                out.rSquaredIncreaseLow(ii,iii,i) = quantile(permute(rSquared(ii,iii,i,:),[4 1 3 2]) ,0.025);
                                out.rSquaredIncreaseUp(ii,iii,i) = quantile(permute(rSquared(ii,iii,i,:),[4 1 3 2]) ,0.975);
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
                rSquaredAll = nan(numel(m),numel(hp),n);
                rSquaredSingle = nan(numel(m),xCol,numel(hp),n);
                rSquaredIncrease = nan(numel(m),xCol,numel(hp),n);
                parfor nBoot = 1:n
                    for i = 1:numel(hp)
                        for ii = 1:numel(m)
                            if  m(ii)>hp(i)
                                for iii = 1:xCol
                                    control =  [out.latentBoot(1:end-hp(i),:,nBoot) out.xBoot(1:end-hp(i),1:iii,nBoot)];
                                    %                                     stats.(['hp',num2str(i),'mat',num2str(ii),'nVar',num2str(iii)])  = ...
                                    %                                         regstats(out.erBoot(1:end-hp(i),ii,nBoot,i),control,'linear',whichstats);
                                    jstats = ...
                                        regstats(out.erBoot(1:end-hp(i),ii,nBoot,i),control,'linear',whichstats);
                                    
                                    rSquaredIncrease(ii,iii,i,nBoot)  = jstats.adjrsquare;
                                    control =  [out.latentBoot(1:end-hp(i),:,nBoot) out.xBoot(1:end-hp(i),iii,nBoot)];
                                    %                                     stats.(['hp',num2str(i),'mat',num2str(ii),'nVar',num2str(iii)])  = ...
                                    %                                         regstats(out.erBoot(1:end-hp(i),ii,nBoot,i),control,'linear',whichstats);
                                    %                                     rSquaredSingle(ii,iii,i,nBoot)  = stats.(['hp',num2str(i),'mat',num2str(ii),'nVar',num2str(iii)]).adjrsquare;
                                    jstats  = ...
                                        regstats(out.erBoot(1:end-hp(i),ii,nBoot,i),control,'linear',whichstats);
                                    rSquaredSingle(ii,iii,i,nBoot)  = jstats.adjrsquare;
                                end
                                control =  [out.latentBoot(1:end-hp(i),:,nBoot) out.xBoot(1:end-hp(i),:,nBoot)];
                                jstats  = ...
                                    regstats(out.erBoot(1:end-hp(i),ii,nBoot,i),control,'linear',whichstats);
                                rSquaredAll(ii,i,nBoot)  = jstats.adjrsquare;
                            end
                        end
                    end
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
                            end
                            out.rSquaredAllMed(ii,i) = quantile(permute(rSquaredAll(ii,i,:),[4 1 3 2]) ,0.5);
                            out.rSquaredAllLow(ii,i) = quantile(permute(rSquaredAll(ii,i,:),[4 1 3 2]) ,0.025);
                            out.rSquaredAllUp(ii,i) = quantile(permute(rSquaredAll(ii,i,:),[4 1 3 2]) ,0.975);
                        end
                    end
                end
        end
    end
end

