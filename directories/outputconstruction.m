function [loadings, analysis] = outputconstruction(riskFactors,sp,y,future_paths,future_shocks,in,options)
% Description of the function
%
% Main authors: Hans Dewachter and Leonardo Iania.
% Modifications: Bruno De Backer.
% Multi-yield modifications: Thao Nguyen

% load testvardec
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Computation of the final loadings (corresponding to the MLE)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 
% System ensuring no-arbitrage: W=latent factors, P=principal components
% Yt = AX + BX*Xt (=>"LdsLat" below)
% Pt = W*Yt
%    = W*AX + W*BX*Xt => Sigma_P = W*BX*Sigma_X
%
% Substituting: 
% Yt = AX + BX*((W*BX)\(Pt - W*AX))
%    = (I - BX*((W*BX)\W))*AX + BX*(W*BX)\Pt
%    = AP' + BP'*Pt
% where AP = (I - BX*(W*BX\W))*AX (=>"LdTs.a" below)
%       BP = BX*(W*BX)^(-1)       (=>"LdTs.b" below)
%
% First use of recursions: without using Sigma_X to obtain the correct
% "B" loadings on the latent factors (the "A" loadings will be wrong)
% k_inf (one per term structure) and Sigma_Q exactly as in the estimation
[in.step2Joint.c_q, in.step2Joint.kinf, ~, in.step2Joint.sig_q, okK] = concentratekinf(in.step2Joint, options.mdl, y, sp);
if ~okK
    warning('k_inf concentration failed at the estimated parameters.');
end
 
ldsLat = loadingsmultirating(in.step2Joint.c_q,in.step2Joint.phi_q,in.step2Joint.sig_q*0,in.step2Joint.rho_0,in.step2Joint.rho_1,options.mdl.mat'*options.mdl.freq,options.mdl.nsrf,options.mdl.freq,options.mdl.nts,'full');
% Second use of recursions: to recover the correct "A" loadings by
% pluging in Sigma_X obtained from the transformation of Sigma_P (known
% after estimaton of the VAR by OLS) using the "B" loadings (known
% after the first use of the recursions).
% Recall that Sigma_X = (W*BX)\Sigma_P, see above.
ldsLat = loadingsmultirating(in.step2Joint.c_q,in.step2Joint.phi_q,inv(options.mdl.w*ldsLat.b)*in.step2Joint.sig_q,in.step2Joint.rho_0,in.step2Joint.rho_1,options.mdl.mat'*options.mdl.freq,options.mdl.nsrf,options.mdl.freq,options.mdl.nts,'full');

% Compute the "A" and "B" loadings on the principal components (see passage
% from loadings of yields on latent factors to loadings on principal
% components above)
ldsTs.b = ldsLat.b*inv(options.mdl.w*ldsLat.b);
ldsTs.a = (eye(size(ldsLat.a,1))-ldsLat.b*inv(options.mdl.w*ldsLat.b)*options.mdl.w)*ldsLat.a;

% Do the same but for "full" loadings on the principal components
% ("full" = loadings for all maturities, also those not in the sample)
options.mdl.wFull = zeros(options.mdl.nsrf,max(options.mdl.mat)*options.mdl.freq*options.mdl.nts);
for n = 1:options.mdl.nts
    for i = 1:options.mdl.nmat
        options.mdl.wFull(:,round(options.mdl.mat(i)*options.mdl.freq,0)+(n-1)*max(options.mdl.mat)*options.mdl.freq) = options.mdl.w(:,i+(n-1)*options.mdl.nmat);
    end
end
ldsTs.bFull = ldsLat.bFull*inv(options.mdl.wFull*ldsLat.bFull);
ldsTs.aFull = (eye(size(ldsLat.aFull,1))-ldsLat.bFull*inv(options.mdl.wFull*ldsLat.bFull)*options.mdl.wFull)*ldsLat.aFull;


% ldsEC = loadingsmultirating(options.mdl.ord'*in.step2Joint.c_p,...
%     options.mdl.ord'*in.step2Joint.phi_p*options.mdl.ord,...
%     options.mdl.ord'*in.step2Joint.sig_p*options.mdl.ord,ldsTs.aFull(1),...
%     [ldsTs.bFull(1,:) zeros(1,options.mdl.nlocalunsp + options.mdl.nlunsp*(options.mdl.nurf-options.mdl.nlocalunsp))],...
%     options.mdl.mat'*options.mdl.freq,...
%     options.mdl.nsrf+options.mdl.nlocalunsp+options.mdl.nlunsp*(options.mdl.nurf-options.mdl.nlocalunsp),...
%     options.mdl.freq,options.mdl.nts,'full');

% adjust for the case of more than 1 term structure
temp_rho0 = [];
temp_rho1 = [];
for j=1:options.mdl.nts
    idx = max(options.mdl.mat)*options.mdl.freq*(j-1) + 1;
    temp_rho0 = [temp_rho0; ldsTs.aFull(idx)];
    temp_rho1 = [temp_rho1; ldsTs.bFull(idx,:)];
end
ldsEC = loadingsmultirating(options.mdl.ord'*in.step2Joint.c_p,...
    options.mdl.ord'*in.step2Joint.phi_p*options.mdl.ord,...
    options.mdl.ord'*in.step2Joint.sig_p*options.mdl.ord, temp_rho0,...
    [temp_rho1 zeros(options.mdl.nts,options.mdl.nlocalunsp + options.mdl.nlunsp*(options.mdl.nurf-options.mdl.nlocalunsp))],...
    options.mdl.mat'*options.mdl.freq,...
    options.mdl.nsrf+options.mdl.nlocalunsp+options.mdl.nlunsp*(options.mdl.nurf-options.mdl.nlocalunsp),...
    options.mdl.freq,options.mdl.nts,'full');
ldsTP.aFull =ldsTs.aFull - ldsEC.aFull;
ldsTP.bFull = [ldsTs.bFull zeros(size(ldsTs.bFull,1),size(ldsEC.bFull,2)-size(ldsTs.bFull,2) )] - ldsEC.bFull;
ldsTP.a =ldsTs.a - ldsEC.a;
ldsTP.b =[ldsTs.b zeros(size(ldsTs.b,1),size(ldsEC.b,2)-size(ldsTs.b,2) )] - ldsEC.b;


for j = 1:options.mdl.nts % loop over the number of term structures
    
    % For maturities in the original dataset ------------------------------
    
    % Selects parameters related to a particular yield curve
    matInd = (1:options.mdl.nmat)+options.mdl.nmat*(j-1);
    % Rearrange loadings for proper presentation in MATLAB output
    % yields in level 
    % principal components
    loadings.a = ldsTs.a(matInd,:);
    loadings.b = ldsTs.b(matInd,:);
    loadings.aFw1y = matInd(2:end)'.*ldsTs.a(matInd(2:end))-matInd(1:end-1)'.*ldsTs.a(matInd(1:end-1),:);
    loadings.bFw1y =  repmat(matInd(2:end)',1,size(ldsTs.b,2)).*ldsTs.b(matInd(2:end),:)-repmat(matInd(1:end-1)',1,size(ldsTs.b,2)).*ldsTs.b(matInd(1:end-1),:);
    loadings.aFw1y = [0; loadings.aFw1y];
    loadings.bFw1y =  [zeros(1,size(ldsTs.b,2)); loadings.bFw1y];
    loadings.aFw5y = matInd(6:10)'.*ldsTs.a(matInd(6:10),:)-matInd(1:10-5)'.*ldsTs.a(matInd(1:10-5),:);
    loadings.bFw5y =  repmat(matInd(6:10)',1,size(ldsTs.b,2)).*ldsTs.b(matInd(6:10),:)-repmat(matInd(1:10-5)',1,size(ldsTs.b,2)).*ldsTs.b(matInd(1:10-5),:);
    loadings.aFw5y =  [zeros(5,1); .2*loadings.aFw5y;zeros(numel(matInd)-10,1)];
    loadings.bFw5y =  [zeros(5,size(ldsTs.b,2)); .2*loadings.bFw5y;zeros(numel(matInd)-10,size(ldsTs.b,2))];
    % Expected component
    loadings.aEC = ldsEC.a(matInd,:); 
    loadings.bEC = ldsEC.b(matInd,:);
    ldsTs.aEC =loadings.aEC; 
    ldsTs.bEC =loadings.bEC;  
    nmat = size(ldsTs.aEC,1);
    % adjust for the case of more than 1 term structure
    loadings.aFw1yEC = matInd(2:end)'.*ldsTs.aEC(2:nmat)-matInd(1:end-1)'.*ldsTs.aEC(1:nmat-1,:);
    loadings.aFw1yEC = matInd(2:end)'.*ldsTs.aEC(2:nmat)-matInd(1:end-1)'.*ldsTs.aEC(1:nmat-1,:);
    loadings.bFw1yEC = repmat((2:nmat)',1,size(ldsTs.bEC,2)).*ldsTs.bEC(2:nmat,:)-repmat((1:nmat-1)',1,size(ldsTs.bEC,2)).*ldsTs.bEC(1:nmat-1,:);
    loadings.aFw1yEC = [0; loadings.aFw1yEC];
    loadings.bFw1yEC =  [zeros(1,size(ldsTs.bEC,2)); loadings.bFw1yEC];
    loadings.aFw5yEC = (6:10)'.*ldsTs.aEC(6:10,:)-(1:5)'.*ldsTs.aEC(1:5,:);
    loadings.bFw5yEC =  repmat((6:10)',1,size(ldsTs.bEC,2)).*ldsTs.bEC(6:10,:)-repmat((1:10-5)',1,size(ldsTs.bEC,2)).*ldsTs.bEC(1:10-5,:);
    loadings.aFw5yEC =  [zeros(5,1); .2*loadings.aFw5yEC; zeros(numel(matInd)-10,1) ];
    loadings.bFw5yEC =  [zeros(5,size(loadings.bFw5yEC,2)); .2*loadings.bFw5yEC;zeros(numel(matInd)-10,size(loadings.bFw5yEC,2))];

    % loadings.aFw1yEC = matInd(2:end)'.*ldsTs.aEC(matInd(2:end))-matInd(1:end-1)'.*ldsTs.aEC(matInd(1:end-1),:);
    % loadings.aFw1yEC = matInd(2:end)'.*ldsTs.aEC(matInd(2:end))-matInd(1:end-1)'.*ldsTs.aEC(matInd(1:end-1),:);
    % loadings.bFw1yEC =  repmat(matInd(2:end)',1,size(ldsTs.bEC,2)).*ldsTs.bEC(matInd(2:end),:)-repmat(matInd(1:end-1)',1,size(ldsTs.bEC,2)).*ldsTs.bEC(matInd(1:end-1),:);
    % loadings.aFw1yEC = [0; loadings.aFw1yEC];
    % loadings.bFw1yEC =  [zeros(1,size(ldsTs.bEC,2)); loadings.bFw1yEC];
    % loadings.aFw5yEC = matInd(6:10)'.*ldsTs.aEC(matInd(6:10),:)-matInd(1:10-5)'.*ldsTs.aEC(matInd(1:10-5),:);
    % loadings.bFw5yEC =  repmat(matInd(6:10)',1,size(ldsTs.bEC,2)).*ldsTs.bEC(matInd(6:10),:)-repmat(matInd(1:10-5)',1,size(ldsTs.bEC,2)).*ldsTs.bEC(matInd(1:10-5),:);
    % loadings.aFw5yEC =  [zeros(5,1); .2*loadings.aFw5yEC; zeros(numel(matInd)-10,1) ];
    % loadings.bFw5yEC =  [zeros(5,size(loadings.bFw5yEC,2)); .2*loadings.bFw5yEC;zeros(numel(matInd)-10,size(loadings.bFw5yEC,2))];

    % Term premium
    loadings.aTP = ldsTP.a(matInd,:);
    loadings.bTP = ldsTP.b(matInd,:);
    ldsTs.aTP =loadings.aTP;
    ldsTs.bTP =loadings.bTP;
    loadings.aFw1yTP = (2:nmat)'.*ldsTs.aTP(2:end)-(1:nmat-1)'.*ldsTs.aTP(1:end-1,:);
    loadings.bFw1yTP =  repmat((2:nmat)',1,size(ldsTs.bTP,2)).*ldsTs.bTP(2:end,:)-repmat((1:nmat-1)',1,size(ldsTs.bTP,2)).*ldsTs.bTP(1:end-1,:);
    loadings.aFw1yTP = [0; loadings.aFw1yTP];
    loadings.bFw1yTP =  [zeros(1,size(loadings.bFw1yTP,2)); loadings.bFw1yTP];
    loadings.aFw5yTP = (6:10)'.*ldsTs.aTP((6:10),:)-(1:10-5)'.*ldsTs.aTP((1:10-5),:);
    loadings.bFw5yTP =  repmat((6:10)',1,size(ldsTs.bTP,2)).*ldsTs.bTP((6:10),:)-repmat((1:10-5)',1,size(ldsTs.bTP,2)).*ldsTs.bTP((1:10-5),:);
    loadings.aFw5yTP =  [zeros(5,1); .2*loadings.aFw5yTP; zeros(numel(matInd)-10,1);];
    loadings.bFw5yTP =  [zeros(5,size(loadings.bFw5yTP,2)); .2*loadings.bFw5yTP;zeros(numel(matInd)-10,size(loadings.bFw5yTP,2));];

    % loadings.aFw1yTP = matInd(2:end)'.*ldsTs.aTP(matInd(2:end))-matInd(1:end-1)'.*ldsTs.aTP(matInd(1:end-1),:);
    % loadings.bFw1yTP =  repmat(matInd(2:end)',1,size(ldsTs.bTP,2)).*ldsTs.bTP(matInd(2:end),:)-repmat(matInd(1:end-1)',1,size(ldsTs.bTP,2)).*ldsTs.bTP(matInd(1:end-1),:);
    % loadings.aFw1yTP = [0; loadings.aFw1yTP];
    % loadings.bFw1yTP =  [zeros(1,size(loadings.bFw1yTP,2)); loadings.bFw1yTP];
    % loadings.aFw5yTP = matInd(6:10)'.*ldsTs.aTP(matInd(6:10),:)-matInd(1:10-5)'.*ldsTs.aTP(matInd(1:10-5),:);
    % loadings.bFw5yTP =  repmat(matInd(6:10)',1,size(ldsTs.bTP,2)).*ldsTs.bTP(matInd(6:10),:)-repmat(matInd(1:10-5)',1,size(ldsTs.bTP,2)).*ldsTs.bTP(matInd(1:10-5),:);
    % loadings.aFw5yTP =  [zeros(5,1); .2*loadings.aFw5yTP; zeros(numel(matInd)-10,1);];
    % loadings.bFw5yTP =  [zeros(5,size(loadings.bFw5yTP,2)); .2*loadings.bFw5yTP;zeros(numel(matInd)-10,size(loadings.bFw5yTP,2));];

    % latent factors
    loadings.aLatent = ldsLat.a(matInd,:);
    loadings.bLatent = ldsLat.b(matInd,:);

    
    
    % Compare data to in-sample fit
    % yields in level
    analysis.yields_data = y(:,matInd);
    analysis.yields_fit  = (repmat(loadings.a,1,size(sp,1)) + loadings.b*sp')';
    % % spreads
    % analysis.yields_data.spr{j} = y(:,matInd) - y(:,1:options.mdl.nmat);
    % analysis.yields_fit.spr{j}  = (repmat(loadings.spr.a{j},1,size(sp,1)) + loadings.spr.b{j}*sp')';
    
    % Get EC and TP
    analysis.EC  = (repmat(loadings.aEC,1,size(sp,1)) + loadings.bEC*[riskFactors]')';
    analysis.TP  = (repmat(loadings.aTP,1,size(sp,1)) + loadings.bTP*[riskFactors]')';
    % % spreads
    % analysis.yields_data.spr = y(:,matInd) - y(:,1:options.mdl.nmat);
    % analysis.yields_fit.spr{j}  = (repmat(loadings.spr.a{j},1,size(sp,1)) + loadings.spr.b{j}*sp')';
    
    % Same but for all maturities (also maturities not observed in the
    % original dataset) ---------------------------------------------------
    
    % Selects parameters related to a particular yield curve
    matInd = (1:max(options.mdl.mat)*options.mdl.freq)+max(options.mdl.mat)*options.mdl.freq*(j-1);
    
    % Rearrange loadings for proper presentation in MATLAB output
    % yields in level
    % principal components
    loadings.aFull = ldsTs.aFull(matInd,:);
    loadings.bFull = ldsTs.bFull(matInd,:);
    % latent factors
    loadings.aLatentFull = ldsLat.aFull(matInd,:);
    loadings.bLatentFull = ldsLat.bFull(matInd,:);
    % % spreads
    % % principal components
    % loadings.spr.aFull{j} = ldsTs.aFull(matInd,:)-ldsTs.aFull(1:max(options.mdl.mat)*options.mdl.freq,:);
    % loadings.spr.bFull{j} = ldsTs.bFull(matInd,:)-ldsTs.bFull(1:max(options.mdl.mat)*options.mdl.freq,:);
    % % latent factors
    % loadings.spr.aLatentFull{j} = ldsLat.aFull(matInd,:)-ldsLat.aFull(1:max(options.mdl.mat)*options.mdl.freq,:);
    % loadings.spr.bLatentFull{j} = ldsLat.bFull(matInd,:)-ldsLat.bFull(1:max(options.mdl.mat)*options.mdl.freq,:);
    
    % In-sample fitted values (for realized risk premia)
    analysis.yields_fit_all  = (repmat(loadings.aFull,1,size(sp,1)) + loadings.bFull*sp')';
end
clear ldsLat ldsTs

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Plot of the factors
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
if options.fig.wantFigures
    figureName  = 'Factors';
    figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
    for j = 1:options.mdl.nfct % loop over the number of factors (spanned + unspanned)
        subplot(ceil(options.mdl.nfct/4),4,j)
        plot(riskFactors(:,j))
        title([options.nm.rf{j}])
        xlim([1 size(riskFactors,1)])
    end
    if options.fig.wantFiguresSaved
        %     saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
        saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
    end
    % pause(0.1)
    close all
    % pause(0.1)
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Plot of the fit of best-rated yield curve and spreads
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Fit of the yields in level ----------------------------------------------
if options.fig.wantFigures
    figureName  = ['Fit_of_yields_',options.nm.ts{1}];
    figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
    for j = 1:options.mdl.nmat
        subplot(ceil(options.mdl.nmat/3),3,j)
        plot([analysis.yields_data(:,j) analysis.yields_fit(:,j)])
        title([options.nm.mat{j}])
        if j == options.mdl.nmat
            legend('Actual','Fitted')
        end
    end
    if options.fig.wantFiguresSaved
        %     saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
        saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
    end
    % pause(0.1)
    close all
    % pause(0.1)
end
% 
% % Fit of the spreads ------------------------------------------------------
% if options.fig.wantFigures
%     for i = 2:options.mdl.nts % loop over the number of term structures-1
%         figureName  = ['Fit_of_spreads_',options.nm.ts{i}];
%         figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
%         for j = 1:options.mdl.nmat
%             subplot(ceil(options.mdl.nmat/3),3,j)
%             plot([analysis.yields_data.spr{i}(:,j) analysis.yields_fit.spr{i}(:,j)])
%             title([options.nm.mat{j}])
%             if j == options.mdl.nmat
%                 legend('Actual','Fitted')
%             end
%         end
%         if options.fig.wantFiguresSaved
%             %         saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
%             saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
%         end
%         % pause(0.1) 
%         close all
%         % pause(0.1)
%     end
% end





%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Plot of the loadings
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Loadings on the principal components ------------------------------------
if options.fig.wantFigures
    figureName  = 'A_and_B_loadings_spanned_factors';
    figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
    count = 1;
    for i = 1:options.mdl.nts % loop over the number of term structures
        subplot(options.mdl.nts*2,1,count)
        plot(options.mdl.mat'*12,loadings.a,'-o')
        set(gca,'XTick',options.mdl.mat*12)
        title([options.nm.ts{i},' level: "A" loadings'])
        count = count+1;
        subplot(options.mdl.nts*2,1,count)
        plot(options.mdl.mat'*12,loadings.b,'-o')
        set(gca,'XTick',options.mdl.mat*12)
        title([options.nm.ts{i},' level: "B" loadings'])
        count = count+1;
        % subplot(options.mdl.nts*2,2,count)
        % plot(options.mdl.mat'*12,loadings.spr.a{i},'-o')
        % set(gca,'XTick',options.mdl.mat*12)
        % title([options.nm.ts{i},' spread: "A" loadings'])
        % count = count+1;
        % subplot(options.mdl.nts*2,2,count)
        % plot(options.mdl.mat'*12,loadings.spr.b{i},'-o')
        % set(gca,'XTick',options.mdl.mat*12)
        % title([options.nm.ts{i},' spread: "B" loadings'])
        % count = count+1;
        if i == options.mdl.nts
            for j = 1:options.mdl.nsrf
                rfName{j}=[options.nm.rf{j}];
            end
            legend(rfName)
        end
    end
    clear count rfName
    if options.fig.wantFiguresSaved
        %     saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
        saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
    end
    % pause(0.1)
    close all
    % pause(0.1)
end

% % Loadings on the latent factors ------------------------------------------
% figureName  = 'A_and_B_loadings_latent_factors';
% figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
% count = 1;
% for i = 1:options.mdl.nts % loop over the number of term structures
%     subplot(options.mdl.nts*2,2,count)
%     plot(loadings.aLatentFull{i})
%     title([options.nm.ts{i},' level: "A" loadings'])
%     count = count+1;
%     subplot(options.mdl.nts*2,2,count)
%     plot(loadings.bLatentFull{i})
%     title([options.nm.ts{i},' level: "B" loadings'])
%     count = count+1;
%     subplot(options.mdl.nts*2,2,count)
%     plot(loadings.spr.aLatentFull{i})
%     title([options.nm.ts{i},' spread: "A" loadings'])
%     count = count+1;
%     subplot(options.mdl.nts*2,2,count)
%     plot(loadings.spr.bLatentFull{i})
%     title([options.nm.ts{i},' spread: "B" loadings'])
%     count = count+1;
%     if i == options.mdl.nts
%         for j = 1:options.mdl.nsrf
%             rfName{j}=[options.nm.rf{j}];
%         end
%         legend(rfName)
%     end
% end
% clear count rfName
% if options.fig.wantFiguresSaved
% %     saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
%     saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
% end
% % pause(0.1)
% close all

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Computation and plot of the market prices of risk
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% if options.marketPricesRisk.wantMarketPricesRisk
%     % Computation of the market prices of risk
%     analysis.marketPricesRisk = marketPricesRisk(loadings,in,options,sp,riskFactors);
% 
%     % Plot
%     if options.fig.wantFigures
%         figureName  = 'Market_prices_of_risk';
%         figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
%         for j = 1:options.mdl.nsrf
%             subplot(ceil(options.mdl.nsrf/2),2,j)
%             plot(analysis.marketPricesRisk(:,j))
%             title([options.nm.rf{j}])
%         end
%         if options.fig.wantFiguresSaved
%             %                 saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
%             saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
%         end
%         % pause(0.1)
%         close all
%         % pause(0.1)
%     end
% end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Computation and plot of the risk premia
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if options.riskPremia.wantRiskPremia % enter if want to compute risk premia
    
    % Computation of forecasted yields
    for i = 1:size(options.riskPremia.holdingPeriod,2)
        for j = 1:options.mdl.nts
            adjAFull = loadings.aFull;
            adjBFull = [loadings.bFull zeros(max(options.mdl.mat)*options.mdl.freq,options.mdl.nlocalunsp+(options.mdl.nurf-options.mdl.nlocalunsp)*options.mdl.nlunsp)];
            analysis.yieldforecast(:,i,j) = yieldforecast(adjAFull,adjBFull,options.mdl.ord'*in.step2Joint.c_p,options.mdl.ord'*in.step2Joint.phi_p*options.mdl.ord,options.riskPremia.holdingPeriod(i),round(options.mdl.mat*options.mdl.freq,0),riskFactors);
        end
    end
    
    % Computation of risk premia
    for i = 1:size(options.riskPremia.holdingPeriod,2)
        adjAFull_rf = loadings.aFull;
        adjBFull_rf = [loadings.bFull zeros(max(options.mdl.mat)*options.mdl.freq,options.mdl.nlocalunsp + (options.mdl.nurf-options.mdl.nlocalunsp)*options.mdl.nlunsp)];
        for j = 1:options.mdl.nts
            adjAFull = loadings.aFull;
            adjBFull = [loadings.bFull zeros(max(options.mdl.mat)*options.mdl.freq,options.mdl.nlocalunsp+(options.mdl.nurf-options.mdl.nlocalunsp)*options.mdl.nlunsp)];
            if j==1
                [analysis.riskPremia(:,:,i,j), ~, exp_price(:,:,i,j), known_price(:,:,i,j), a_rp(:,i,j), b_rp(:,:,i,j)] = riskpremia(adjAFull,adjBFull,adjAFull_rf,adjBFull_rf,options.mdl.ord'*in.step2Joint.c_p,options.mdl.ord'*in.step2Joint.phi_p*options.mdl.ord,options.riskPremia.holdingPeriod(i),options.mdl.mat*options.mdl.freq,riskFactors,options.mdl.freq,0);
            else
                [analysis.riskPremia(:,:,i,j), ~, exp_price(:,:,i,j), known_price(:,:,i,j), a_rp(:,i,j), b_rp(:,:,i,j)] = riskpremia(adjAFull,adjBFull,adjAFull_rf,adjBFull_rf,options.mdl.ord'*in.step2Joint.c_p,options.mdl.ord'*in.step2Joint.phi_p*options.mdl.ord,options.riskPremia.holdingPeriod(i),options.mdl.mat*options.mdl.freq,riskFactors,options.mdl.freq,1);
            end
        end
    end
    
    % Computation of realized risk premia
    for i = 1:size(options.riskPremia.holdingPeriod,2)
        for j = 1:options.mdl.nts
            if j==1
                analysis.realizedriskPremia(:,:,i,j) = realizedriskpremia(analysis.yields_fit_all,analysis.yields_fit_all,options.riskPremia.holdingPeriod(i),options.mdl.mat*options.mdl.freq,0,options.mdl.freq);
            else
                analysis.realizedriskPremia(:,:,i,j) = realizedriskpremia(analysis.yields_fit_all,analysis.yields_fit_all,options.riskPremia.holdingPeriod(i),options.mdl.mat*options.mdl.freq,1,options.mdl.freq);
            end
        end
    end
    
    % VAR analysis for the risk premia with "Full" loadings
    for i = 1:size(options.riskPremia.holdingPeriod,2)
        for j = 1:options.mdl.nts
            analysis.varAnalysis.riskPremia.lev{i,j} = varanalysis(options.mdl.ord'*in.step2Joint.c_p,...
                options.mdl.ord'*in.step2Joint.phi_p*options.mdl.ord,...
                options.mdl.ord'*in.step2Joint.sig_p*options.mdl.ord,a_rp(:,i,j),b_rp(:,:,i,j),...
                options.mdl.ord,options.simul.additional_shocks,...
                options.mdl.IRFHor,options.mdl.varDecompHor,options.simul.wantHistDecomp,options.simul.wantIRF,options.simul.wantVarDecomp,...
                future_paths,future_shocks,options.ind_scenarPath,options.ind_scenarShock,options.mdl,riskFactors,[]);
        end
    end
    
    % Plot
    if options.fig.wantFigures
        xaxis_values = (1:size(riskFactors,1))';
        for i = 1:size(options.riskPremia.holdingPeriod,2)
            for j = 1:options.mdl.nts % loop over the number of term structures
                figureName  = ['Risk_premia_',options.nm.ts{j},'_holding_period_',num2str(options.riskPremia.holdingPeriod(i))];
                figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
                for n = 1:options.mdl.nmat
                    subplot(ceil(options.mdl.nmat/3),3,n)
                    [haxes,hline1,hline2] = plotyy(xaxis_values,analysis.riskPremia(:,n,i,j),xaxis_values,known_price(:,n,i,j));
                    set(hline1,'Color','b')
                    set(hline2,'Color','g')
                    line('XData', xlim, 'YData', [0 0],'Color',[0.4 0.4 0.4]); % 'Color'=[0.4 0.4 0.4]=grey for line at 0
                    axes(haxes(2))
                    [y_limits] = ylim;
                    ylim([y_limits(1) 1]) % max of price = 1
                    hold on
                    hline3 = plot(exp_price(:,n,i,j),'Color','r');
                    hold off
                    set(haxes,{'ycolor'},{'k';'k'})
                    title([options.nm.mat{n}])
                    if n==options.mdl.nmat
                        legend([hline1;hline2;hline3],'Risk premium (lhs)','P of ZC','E_t[P] of ZC resid. mat.')
                    end
                    hold off
                end
                if options.fig.wantFiguresSaved
                    %                         saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
                    saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
                end
                % pause(0.1)
                close all
                % pause(0.1)
                % with realized risk premia
                figureName  = ['Risk_premia_and_realized_risk_premia_',options.nm.ts{j},'_holding_period_',num2str(options.riskPremia.holdingPeriod(i))];
                figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
                for n = 1:options.mdl.nmat
                    subplot(ceil(options.mdl.nmat/3),3,n)
                    plot(options.fig.timeline,[analysis.riskPremia(:,n,i,j) analysis.realizedriskPremia(:,n,i,j)]);
                    line('XData', xlim, 'YData', [0 0],'Color',[0.4 0.4 0.4]); % 'Color'=[0.4 0.4 0.4]=grey for line at 0
                    title([options.nm.mat{n}])
                    if n==options.mdl.nmat
                        legend('Risk premia','Realized risk premia')
                    end
                end
                if options.fig.wantFiguresSaved
                    %                         saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
                    saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
                end
                % pause(0.1)
                close all
                % pause(0.1)
            end
        end
    end
    
    if options.fig.wantFigures
        for i = 1:size(options.riskPremia.holdingPeriod,2)
            for j = 1:options.mdl.nts % loop over the number of term structures
                % Historical decompositions of risk premia
                if options.simul.wantHistDecomp
                    figureName  = ['Historical_decomposition_risk_premia_',options.nm.ts{j},'_holding_period_',num2str(options.riskPremia.holdingPeriod(i))];
                    figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
                    for n = 1:options.mdl.nmat
                        subplot(ceil(options.mdl.nmat/3),3,n)
                        area(squeeze(permute(analysis.varAnalysis.riskPremia.lev{i,j}.yieldsHistDecomp(n,:,:),[3 2 1])));
                        line('XData', xlim, 'YData', [0 0],'Color',[0.4 0.4 0.4]); % 'Color'=[0.4 0.4 0.4]=grey for line at 0
                        title([options.nm.mat{n}])
                        if n==options.mdl.nmat
                            legend(options.nm.rf)
                        end
                    end
                    if options.fig.wantFiguresSaved
                        %                         saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
                        saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
                    end
                    % pause(0.1)
                    close all
                    % pause(0.1)
                    
                    % % % Historical decompositions of risk premia according to 3 groups
                    % % figureName  = ['Historical_decomposition_risk_premia_',options.nm.ts{j},'_holding_period_',num2str(options.riskPremia.holdingPeriod(i)),'_3groups'];
                    % % figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
                    % % for n = 1:options.mdl.nmat
                    % %     subplot(ceil(options.mdl.nmat/3),3,n)
                    % %     area(squeeze(permute(analysis.varAnalysis.riskPremia.lev{i,j}.yieldsHistOriginal_3setOfFactors(n,:,:),[3 2 1])));
                    % %     line('XData', xlim, 'YData', [0 0],'Color',[0.4 0.4 0.4]); % 'Color'=[0.4 0.4 0.4]=grey for line at 0
                    % %     title([options.nm.mat{n}])
                    % %     if n==options.mdl.nmat
                    % %         legend('Country-specific factors','Common factors','Non-fundamental factors')
                    % %     end
                    % % end
                    % % if options.fig.wantFiguresSaved
                    % %     %                         saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
                    % %     saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
                    % % end
                    % % % pause(0.1)
                    % % close all
                    % % % pause(0.1)
                    
                    % % % Historical decompositions of risk premia according to 3 groups separately
                    % % for n = 1:options.mdl.nmat
                    % %     figureName  = ['Historical_decomposition_risk_premia_',options.nm.ts{j},'_holding_period_',num2str(options.riskPremia.holdingPeriod(i)),'_3groups_separately'];
                    % %     figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
                    % %     for ii=1:3
                    % %         subplot(3,1,ii)
                    % %         area(options.fig.timeline,squeeze(permute(analysis.varAnalysis.riskPremia.lev{i,j}.yieldsHistOriginal_3setOfFactors(n,ii,:),[3 2 1])));
                    % %         hold on
                    % %         plot(options.fig.timeline,analysis.riskPremia(:,n,i,j))
                    % %         line('XData', xlim, 'YData', [0 0],'Color',[0.4 0.4 0.4]); % 'Color'=[0.4 0.4 0.4]=grey for line at 0
                    % %         if ii==1
                    % %             title('Country-specific factors')
                    % %         end
                    % %         if ii==2
                    % %             title('Common factors')
                    % %         end
                    % %         if ii==3
                    % %             title('Non-fundamental factors')
                    % %         end
                    % %     end
                    % %     if options.fig.wantFiguresSaved
                    % %         %                             saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
                    % %         saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
                    % %     end
                    % %     % pause(0.1)
                    % %     close all
                    % %     % pause(0.1)
                    % % end
                end
                
                % Variance decomposition of risk premia
                if options.simul.wantVarDecomp % enter if variance decomposition is demanded
                    figureName  = ['Variance_decomposition_risk_premia_',options.nm.ts{j},'_holding_period_',num2str(options.riskPremia.holdingPeriod(i))];
                    figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
                    for n = 1:options.mdl.nmat % loop over the number of maturities
                        subplot(ceil(options.mdl.nmat/3),3,n)
                        area(squeeze(permute(analysis.varAnalysis.riskPremia.lev{i,j}.yieldsVarDecomp(n,:,:),[3 2 1])));
                        ylim([0 1])
                        title([options.nm.mat{n}])
                        if n == options.mdl.nmat
                            legend(options.nm.rf)
                        end
                    end
                    if options.fig.wantFiguresSaved
                        %                         saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
                        saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
                    end
                    % pause(0.1)
                    close all
                    % pause(0.1)
                    
                    % % % Variance decomposition of risk premia according to 3 groups
                    % % figureName  = ['Variance_decomposition_risk_premia_',options.nm.ts{j},'_holding_period_',num2str(options.riskPremia.holdingPeriod(i)),'_3groups'];
                    % % figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
                    % % for n = 1:options.mdl.nmat % loop over the number of maturities
                    % %     subplot(ceil(options.mdl.nmat/3),3,n)
                    % %     area(squeeze(permute(analysis.varAnalysis.riskPremia.lev{i,j}.yieldsVarDecomp_3setOfFactors(n,:,:),[3 2 1])));
                    % %     ylim([0 1])
                    % %     title([options.nm.mat{n}])
                    % %     if n == options.mdl.nmat
                    % %         legend('Country-specific factors','Common factors','Non-fundamental factors')
                    % %     end
                    % % end
                    % % if options.fig.wantFiguresSaved
                    % %     %                         saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
                    % %     saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
                    % % end
                    % % % pause(0.1)
                    % % close all
                    % % % pause(0.1)
                end
            end
        end
    end
    
    % IRFs risk premia
    if options.fig.wantFiguresIRF
        if options.fig.wantFiguresIRF
            for i = 1:size(options.riskPremia.holdingPeriod,2)
                for j = 1:options.mdl.nts % loop over the number of term structures
                    for nn = 1:options.mdl.nfct
                        figureName  = ['IRF_risk_premia_',options.nm.ts{j},'_holding_period_',num2str(options.riskPremia.holdingPeriod(i)),'_1_StD_shock_to_',options.nm.rf{nn}];
                        figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
                        for n = 1:options.mdl.nmat
                            subplot(ceil(options.mdl.nmat/3),3,n)
                            plot(squeeze(permute(analysis.varAnalysis.riskPremia.lev{i,j}.yieldsIRF(n,nn,:),[3 2 1]))); % see function "riskpremia.m" for details
                            line('XData', xlim, 'YData', [0 0],'Color',[0.4 0.4 0.4]); % 'Color'=[0.4 0.4 0.4]=grey for line at 0
                            title([options.nm.mat{n}])
                        end
                        if options.fig.wantFiguresSaved
                            %                                 saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
                            saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
                        end
                        % pause(0.1)
                        close all
                        % pause(0.1)
                    end
                end
            end
        end
    end
end









%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Computation and plot of EC/term premia
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%



if options.riskPremia.wantRiskPremia % enter if want to compute risk premia
    
    % VAR analysis for the EC with "Full" loadings
    for j = 1:options.mdl.nts
        analysis.varAnalysis.EC = varanalysis(options.mdl.ord'*in.step2Joint.c_p,...
            options.mdl.ord'*in.step2Joint.phi_p*options.mdl.ord,...
            options.mdl.ord'*in.step2Joint.sig_p*options.mdl.ord,loadings.aEC,loadings.bEC,...
            options.mdl.ord,options.simul.additional_shocks,...
            options.mdl.IRFHor,options.mdl.varDecompHor,options.simul.wantHistDecomp,options.simul.wantIRF,options.simul.wantVarDecomp,...
            future_paths,future_shocks,options.ind_scenarPath,options.ind_scenarShock,options.mdl,riskFactors,[]);
    end
    % VAR analysis for the EC 1yr FWD with "Full" loadings
    for j = 1:options.mdl.nts
        analysis.varAnalysis.Fw1yEC = varanalysis(options.mdl.ord'*in.step2Joint.c_p,...
            options.mdl.ord'*in.step2Joint.phi_p*options.mdl.ord,...
            options.mdl.ord'*in.step2Joint.sig_p*options.mdl.ord,loadings.aFw1yEC,loadings.bFw1yEC,...
            options.mdl.ord,options.simul.additional_shocks,...
            options.mdl.IRFHor,options.mdl.varDecompHor,options.simul.wantHistDecomp,options.simul.wantIRF,options.simul.wantVarDecomp,...
            future_paths,future_shocks,options.ind_scenarPath,options.ind_scenarShock,options.mdl,riskFactors,[]);
    end
    % VAR analysis for the EC 5yr FWD with "Full" loadings
    for j = 1:options.mdl.nts
        analysis.varAnalysis.Fw5yEC = varanalysis(options.mdl.ord'*in.step2Joint.c_p,...
            options.mdl.ord'*in.step2Joint.phi_p*options.mdl.ord,...
            options.mdl.ord'*in.step2Joint.sig_p*options.mdl.ord,loadings.aFw5yEC,loadings.bFw5yEC,...
            options.mdl.ord,options.simul.additional_shocks,...
            options.mdl.IRFHor,options.mdl.varDecompHor,options.simul.wantHistDecomp,options.simul.wantIRF,options.simul.wantVarDecomp,...
            future_paths,future_shocks,options.ind_scenarPath,options.ind_scenarShock,options.mdl,riskFactors,[]);
    end
    % VAR analysis for the TP with "Full" loadings
    for j = 1:options.mdl.nts
        analysis.varAnalysis.TP = varanalysis(options.mdl.ord'*in.step2Joint.c_p,...
            options.mdl.ord'*in.step2Joint.phi_p*options.mdl.ord,...
            options.mdl.ord'*in.step2Joint.sig_p*options.mdl.ord,loadings.aTP,loadings.bTP,...
            options.mdl.ord,options.simul.additional_shocks,...
            options.mdl.IRFHor,options.mdl.varDecompHor,options.simul.wantHistDecomp,options.simul.wantIRF,options.simul.wantVarDecomp,...
            future_paths,future_shocks,options.ind_scenarPath,options.ind_scenarShock,options.mdl,riskFactors,[]);
    end
    % VAR analysis for the TP 1yr FWD with "Full" loadings
    for j = 1:options.mdl.nts
        analysis.varAnalysis.Fw1yTP = varanalysis(options.mdl.ord'*in.step2Joint.c_p,...
            options.mdl.ord'*in.step2Joint.phi_p*options.mdl.ord,...
            options.mdl.ord'*in.step2Joint.sig_p*options.mdl.ord,loadings.aFw1yTP,loadings.bFw1yTP,...
            options.mdl.ord,options.simul.additional_shocks,...
            options.mdl.IRFHor,options.mdl.varDecompHor,options.simul.wantHistDecomp,options.simul.wantIRF,options.simul.wantVarDecomp,...
            future_paths,future_shocks,options.ind_scenarPath,options.ind_scenarShock,options.mdl,riskFactors,[]);
    end
    % VAR analysis for the TP 5yr FWD with "Full" loadings
    for j = 1:options.mdl.nts
        analysis.varAnalysis.Fw5yTP = varanalysis(options.mdl.ord'*in.step2Joint.c_p,...
            options.mdl.ord'*in.step2Joint.phi_p*options.mdl.ord,...
            options.mdl.ord'*in.step2Joint.sig_p*options.mdl.ord,loadings.aFw5yTP,loadings.bFw5yTP,...
            options.mdl.ord,options.simul.additional_shocks,...
            options.mdl.IRFHor,options.mdl.varDecompHor,options.simul.wantHistDecomp,options.simul.wantIRF,options.simul.wantVarDecomp,...
            future_paths,future_shocks,options.ind_scenarPath,options.ind_scenarShock,options.mdl,riskFactors,[]);
    end

    
    
    
    %% Plot figures EC and TP ------------------------------------------------------------
    if options.simul.wantIRF % enter if IRFs are demanded
        if options.fig.wantFiguresIRF
            
            % IRF of TP to a 1 StD shock on factors
            for k = 1:options.mdl.nts % loop over the number of term structures
                for j = 1:options.mdl.nfct % loop over the number of factors
                    figureName  = ['IRF_TP_',options.nm.ts{k},'_1_StD_shock_to_',options.nm.rf{j}];
                    figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
                    for i = 1:options.mdl.nmat % loop over the number of maturities
                        subplot(ceil(options.mdl.nmat/4),4,i)
                        plot(squeeze(analysis.varAnalysis.TP.yieldsIRF(i,j,:)))
                        line('XData', xlim, 'YData', [0 0],'Color',[0.4 0.4 0.4]); % 'Color'=[0.4 0.4 0.4]=grey for line at 0
                        title([options.nm.mat{i}])
                    end
                    if options.fig.wantFiguresSaved
                        %                         saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
                        saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
                    end
                    % pause(0.1)
                    close all
                    % pause(0.1)
                end
                % IRF of EC to a 1 StD shock on factors
                for j = 1:options.mdl.nfct % loop over the number of factors
                    figureName  = ['IRF_EC_',options.nm.ts{k},'_1_StD_shock_to_',options.nm.rf{j}];
                    figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
                    for i = 1:options.mdl.nmat % loop over the number of maturities
                        subplot(ceil(options.mdl.nmat/4),4,i)
                        plot(squeeze(analysis.varAnalysis.EC.yieldsIRF(i,j,:)))
                        line('XData', xlim, 'YData', [0 0],'Color',[0.4 0.4 0.4]); % 'Color'=[0.4 0.4 0.4]=grey for line at 0
                        title([options.nm.mat{i}])
                    end
                    if options.fig.wantFiguresSaved
                        %                         saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
                        saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
                    end
                    % pause(0.1)
                    close all
                    % pause(0.1)
                end
            end
            
            
        end
    end
    
   % Historical decompositions 
    if options.simul.wantHistDecomp % enter if variance decomposition is demanded
        for k = 1:options.mdl.nts % loop over the number of term structures
            % Historical decompositions EC
            figureName  = ['Historical_decomposition_EC_',options.nm.ts{k}];
            figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
            for j = 1:options.mdl.nmat % loop over the number of maturities
                subplot(ceil(options.mdl.nmat/2),2,j)
                area(permute(analysis.varAnalysis.EC.yieldsHistDecomp(j,:,:),[3 2 1]))
                if j == options.mdl.nmat
                    legend(options.nm.rf)
                end
                title([options.nm.mat{j}])
            end
            if options.fig.wantFiguresSaved
                %                 saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
                saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
            end
            % pause(0.1)
            close all
            % pause(0.1)
            % Historical decompositions TP
            figureName  = ['Historical_decomposition_TP_',options.nm.ts{k}];
            figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
            for j = 1:options.mdl.nmat % loop over the number of maturities
                subplot(ceil(options.mdl.nmat/2),2,j)
                area(permute(analysis.varAnalysis.TP.yieldsHistDecomp(j,:,:),[3 2 1]))
                if j == options.mdl.nmat
                    legend(options.nm.rf)
                end
                title([options.nm.mat{j}])
            end
            if options.fig.wantFiguresSaved
                %                 saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
                saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
            end
            % pause(0.1)
            close all
            % pause(0.1)
        end
    end
    
    % Variance decompositions
    if options.simul.wantVarDecomp % enter if variance decomposition is demanded
         % Variance decompositions EC
        for k = 1:options.mdl.nts % loop over the number of term structures
            figureName  = ['Variance_decomposition_EC_',options.nm.ts{k}];
            figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
            for j = 1:options.mdl.nmat % loop over the number of maturities
                subplot(ceil(options.mdl.nmat/2),2,j)
                area(permute(analysis.varAnalysis.EC.yieldsVarDecomp(j,:,:),[3 2 1]))
                ylim([0 1])
                title([options.nm.mat{j}])
                if j == options.mdl.nmat
                    legend(options.nm.rf)
                end
            end
            if options.fig.wantFiguresSaved
                %                 saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
                saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
            end
            % pause(0.1)
            close all
            % pause(0.1)
             % Variance decompositions TP
            figureName  = ['Variance_decomposition_TP_',options.nm.ts{k}];
            figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
            for j = 1:options.mdl.nmat % loop over the number of maturities
                subplot(ceil(options.mdl.nmat/2),2,j)
                area(permute(analysis.varAnalysis.TP.yieldsVarDecomp(j,:,:),[3 2 1]))
                ylim([0 1])
                title([options.nm.mat{j}])
                if j == options.mdl.nmat
                    legend(options.nm.rf)
                end
            end
            if options.fig.wantFiguresSaved
                %                 saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
                saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
            end
            % pause(0.1)
            close all
            % pause(0.1)
        end
    end
    
    
    
    
    
   %% Plot figures FWD EC and TP ------------------------------------------------------------
    if options.simul.wantIRF % enter if IRFs are demanded
        if options.fig.wantFiguresIRF
            
            % IRF of 1yr FWD TP to a 1 StD shock on factors
            for k = 1:options.mdl.nts % loop over the number of term structures
                for j = 1:options.mdl.nfct % loop over the number of factors
                    figureName  = ['IRF_FWD1YR_TP_',options.nm.ts{k},'_1_StD_shock_to_',options.nm.rf{j}];
                    figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
                    for i = 1:options.mdl.nmat % loop over the number of maturities
                        subplot(ceil(options.mdl.nmat/4),4,i)
                        plot(squeeze(analysis.varAnalysis.Fw1yTP.yieldsIRF(i,j,:)))
                        line('XData', xlim, 'YData', [0 0],'Color',[0.4 0.4 0.4]); % 'Color'=[0.4 0.4 0.4]=grey for line at 0
                        title([options.nm.mat{i}])
                    end
                    if options.fig.wantFiguresSaved
                        %                         saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
                        saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
                    end
                    % pause(0.1)
                    close all
                    % pause(0.1)
                end
                 % IRF of 1yr FWD EC to a 1 StD shock on factors
                for j = 1:options.mdl.nfct % loop over the number of factors
                    figureName  = ['IRF_FWD1YR_EC_',options.nm.ts{k},'_1_StD_shock_to_',options.nm.rf{j}];
                    figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
                    for i = 1:options.mdl.nmat % loop over the number of maturities
                        subplot(ceil(options.mdl.nmat/4),4,i)
                        plot(squeeze(analysis.varAnalysis.Fw1yEC.yieldsIRF(i,j,:)))
                        line('XData', xlim, 'YData', [0 0],'Color',[0.4 0.4 0.4]); % 'Color'=[0.4 0.4 0.4]=grey for line at 0
                        title([options.nm.mat{i}])
                    end
                    if options.fig.wantFiguresSaved
                        %                         saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
                        saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
                    end
                    % pause(0.1)
                    close all
                    % pause(0.1)
                end
            end
            
            
        end
    end
    
    % Historical decomposition of 1yr FWD EC
    if options.simul.wantHistDecomp % enter if variance decomposition is demanded
        for k = 1:options.mdl.nts % loop over the number of term structures
            
            figureName  = ['Historical_decomposition_FWD1YR_EC_',options.nm.ts{k}];
            figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
            for j = 1:options.mdl.nmat % loop over the number of maturities
                subplot(ceil(options.mdl.nmat/2),2,j)
                area(permute(analysis.varAnalysis.Fw1yEC.yieldsHistDecomp(j,:,:),[3 2 1]))
                if j == options.mdl.nmat
                    legend(options.nm.rf)
                end
                title([options.nm.mat{j}])
            end
            if options.fig.wantFiguresSaved
                %                 saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
                saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
            end
            % pause(0.1)
            close all
            % pause(0.1)
            % Historical decomposition of 1yr FWD TP
            figureName  = ['Historical_decomposition_FWD1YR_TP_',options.nm.ts{k}];
            figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
            for j = 1:options.mdl.nmat % loop over the number of maturities
                subplot(ceil(options.mdl.nmat/2),2,j)
                area(permute(analysis.varAnalysis.Fw1yTP.yieldsHistDecomp(j,:,:),[3 2 1]))
                if j == options.mdl.nmat
                    legend(options.nm.rf)
                end
                title([options.nm.mat{j}])
            end
            if options.fig.wantFiguresSaved
                %                 saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
                saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
            end
            % pause(0.1)
            close all
            % pause(0.1)
        end
    end
   
    % Variance decomposition of 1yr FWD EC
    if options.simul.wantVarDecomp % enter if variance decomposition is demanded
        for k = 1:options.mdl.nts % loop over the number of term structures
            figureName  = ['Variance_decomposition_FWD1YR_EC_',options.nm.ts{k}];
            figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
            for j = 1:options.mdl.nmat % loop over the number of maturities
                subplot(ceil(options.mdl.nmat/2),2,j)
                area(permute(analysis.varAnalysis.Fw1yEC.yieldsVarDecomp(j,:,:),[3 2 1]))
                ylim([0 1])
                title([options.nm.mat{j}])
                if j == options.mdl.nmat
                    legend(options.nm.rf)
                end
            end
            if options.fig.wantFiguresSaved
                %                 saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
                saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
            end
            % pause(0.1)
            close all
            % pause(0.1)
             % Variance decomposition of 1yr FWD TP
            figureName  = ['Variance_decomposition_FWD1YR_TP_',options.nm.ts{k}];
            figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
            for j = 1:options.mdl.nmat % loop over the number of maturities
                subplot(ceil(options.mdl.nmat/2),2,j)
                area(permute(analysis.varAnalysis.Fw1yTP.yieldsVarDecomp(j,:,:),[3 2 1]))
                ylim([0 1])
                title([options.nm.mat{j}])
                if j == options.mdl.nmat
                    legend(options.nm.rf)
                end
            end
            if options.fig.wantFiguresSaved
                %                 saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
                saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
            end
            % pause(0.1)
            close all
            % pause(0.1)
        end
    end
    
    
    
    if options.simul.wantIRF % enter if IRFs are demanded
        if options.fig.wantFiguresIRF
            
            % IRF of 5yr FWD TP to a 1 StD shock on factors
            for k = 1:options.mdl.nts % loop over the number of term structures
                for j = 1:options.mdl.nfct % loop over the number of factors
                    figureName  = ['IRF_FWD5YR_TP_',options.nm.ts{k},'_1_StD_shock_to_',options.nm.rf{j}];
                    figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
                    for i = 1:options.mdl.nmat % loop over the number of maturities
                        subplot(ceil(options.mdl.nmat/4),4,i)
                        plot(squeeze(analysis.varAnalysis.Fw5yTP.yieldsIRF(i,j,:)))
                        line('XData', xlim, 'YData', [0 0],'Color',[0.4 0.4 0.4]); % 'Color'=[0.4 0.4 0.4]=grey for line at 0
                        title([options.nm.mat{i}])
                    end
                    if options.fig.wantFiguresSaved
                        %                         saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
                        saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
                    end
                    % pause(0.1)
                    close all
                    % pause(0.1)
                end
                 % IRF of 5yr FWD EC to a 1 StD shock on factors
                for j = 1:options.mdl.nfct % loop over the number of factors
                    figureName  = ['IRF_FWD5YR_EC_',options.nm.ts{k},'_1_StD_shock_to_',options.nm.rf{j}];
                    figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
                    for i = 1:options.mdl.nmat % loop over the number of maturities
                        subplot(ceil(options.mdl.nmat/4),4,i)
                        plot(squeeze(analysis.varAnalysis.Fw5yEC.yieldsIRF(i,j,:)))
                        line('XData', xlim, 'YData', [0 0],'Color',[0.4 0.4 0.4]); % 'Color'=[0.4 0.4 0.4]=grey for line at 0
                        title([options.nm.mat{i}])
                    end
                    if options.fig.wantFiguresSaved
                        %                         saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
                        saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
                    end
                    % pause(0.1)
                    close all
                    % pause(0.1)
                end
            end
            
            
        end
    end
    
    % Historical decomposition of 5yr FWD EC
    if options.simul.wantHistDecomp % enter if variance decomposition is demanded
        for k = 1:options.mdl.nts % loop over the number of term structures
            
            figureName  = ['Historical_decomposition_FWD5YR_EC_',options.nm.ts{k}];
            figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
            for j = 1:options.mdl.nmat % loop over the number of maturities
                subplot(ceil(options.mdl.nmat/2),2,j)
                area(permute(analysis.varAnalysis.Fw5yEC.yieldsHistDecomp(j,:,:),[3 2 1]))
                if j == options.mdl.nmat
                    legend(options.nm.rf)
                end
                title([options.nm.mat{j}])
            end
            if options.fig.wantFiguresSaved
                %                 saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
                saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
            end
            % pause(0.1)
            close all
            % pause(0.1)
            % Historical decomposition of 5yr FWD TP
            figureName  = ['Historical_decomposition_FWD5YR_TP_',options.nm.ts{k}];
            figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
            for j = 1:options.mdl.nmat % loop over the number of maturities
                subplot(ceil(options.mdl.nmat/2),2,j)
                area(permute(analysis.varAnalysis.Fw5yTP.yieldsHistDecomp(j,:,:),[3 2 1]))
                if j == options.mdl.nmat
                    legend(options.nm.rf)
                end
                title([options.nm.mat{j}])
            end
            if options.fig.wantFiguresSaved
                %                 saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
                saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
            end
            % pause(0.1)
            close all
            % pause(0.1)
        end
    end
   
    % Variance decomposition of 5yr FWD EC
    if options.simul.wantVarDecomp % enter if variance decomposition is demanded
        for k = 1:options.mdl.nts % loop over the number of term structures
            figureName  = ['Variance_decomposition_FWD5YR_EC_',options.nm.ts{k}];
            figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
            for j = 1:options.mdl.nmat % loop over the number of maturities
                subplot(ceil(options.mdl.nmat/2),2,j)
                area(permute(analysis.varAnalysis.Fw5yEC.yieldsVarDecomp(j,:,:),[3 2 1]))
                ylim([0 1])
                title([options.nm.mat{j}])
                if j == options.mdl.nmat
                    legend(options.nm.rf)
                end
            end
            if options.fig.wantFiguresSaved
                %                 saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
                saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
            end
            % pause(0.1)
            close all
            % pause(0.1)
             % Variance decomposition of 1yr FWD TP
            figureName  = ['Variance_decomposition_FWD5YR_TP_',options.nm.ts{k}];
            figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
            for j = 1:options.mdl.nmat % loop over the number of maturities
                subplot(ceil(options.mdl.nmat/2),2,j)
                area(permute(analysis.varAnalysis.Fw5yTP.yieldsVarDecomp(j,:,:),[3 2 1]))
                ylim([0 1])
                title([options.nm.mat{j}])
                if j == options.mdl.nmat
                    legend(options.nm.rf)
                end
            end
            if options.fig.wantFiguresSaved
                %                 saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
                saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
            end
            % pause(0.1)
            close all
            % pause(0.1)
        end
    end

    
    
    
end 


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% VAR Analysis
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Perform the analysis ----------------------------------------------------
for j = 1:options.mdl.nts
    % Yields in level
    adjA = loadings.a;
    adjB = [loadings.b zeros(options.mdl.nmat,options.mdl.nlocalunsp+(options.mdl.nurf-options.mdl.nlocalunsp)*options.mdl.nlunsp)];
    adjAFw1y = loadings.aFw1y;
    adjBFw1y = [loadings.bFw1y zeros(options.mdl.nmat,options.mdl.nlocalunsp+(options.mdl.nurf-options.mdl.nlocalunsp)*options.mdl.nlunsp)];
    adjAFw5y = loadings.aFw5y;
    adjBFw5y = [loadings.bFw5y zeros(options.mdl.nmat,options.mdl.nlocalunsp+(options.mdl.nurf-options.mdl.nlocalunsp)*options.mdl.nlunsp)];
    % Changing the ordering of variables in an SVAR(1) model can be done by
    % pre-multiplying by a rotation matrix R containing only one 1 per
    % column: R*X_t+1 = R*A + R*B*X_t + R*sigma*eps_t+1, where sigma is NOT
    % lower triangular. Using the formula: I=R^(-1)*R=R'*R, we have:
    % Y_t+1 = R*X_t+1 = R*A + R*B*R'*Y_t + R*sigma*R'*eta_t+1,
    % where R*sigma*R' is lower triangular. So, you need to undo the
    % rotation by adequately multiplying again by R or R' to recover the
    % initial ordering (before Choleski).
    analysis.varAnalysis.Fw1y = varanalysis(options.mdl.ord'*in.step2Joint.c_p,...
        options.mdl.ord'*in.step2Joint.phi_p*options.mdl.ord,...
        options.mdl.ord'*in.step2Joint.sig_p*options.mdl.ord,adjAFw1y,adjBFw1y,...
        options.mdl.ord,options.simul.additional_shocks,...
        options.mdl.IRFHor,options.mdl.varDecompHor,options.simul.wantHistDecomp,options.simul.wantIRF,options.simul.wantVarDecomp,...
        future_paths,future_shocks,options.ind_scenarPath,options.ind_scenarShock,options.mdl,riskFactors,[]);
    analysis.varAnalysis.Fw5y = varanalysis(options.mdl.ord'*in.step2Joint.c_p,...
        options.mdl.ord'*in.step2Joint.phi_p*options.mdl.ord,...
        options.mdl.ord'*in.step2Joint.sig_p*options.mdl.ord,adjAFw5y,adjBFw5y,...
        options.mdl.ord,options.simul.additional_shocks,...
        options.mdl.IRFHor,options.mdl.varDecompHor,options.simul.wantHistDecomp,options.simul.wantIRF,options.simul.wantVarDecomp,...
        future_paths,future_shocks,options.ind_scenarPath,options.ind_scenarShock,options.mdl,riskFactors,[]);
    analysis.varAnalysis.lev = varanalysis(options.mdl.ord'*in.step2Joint.c_p,...
        options.mdl.ord'*in.step2Joint.phi_p*options.mdl.ord,...
        options.mdl.ord'*in.step2Joint.sig_p*options.mdl.ord,adjA,adjB,...
        options.mdl.ord,options.simul.additional_shocks,...
        options.mdl.IRFHor,options.mdl.varDecompHor,options.simul.wantHistDecomp,options.simul.wantIRF,options.simul.wantVarDecomp,...
        future_paths,future_shocks,options.ind_scenarPath,options.ind_scenarShock,options.mdl,riskFactors,[]);
    
    % % Spreads
    % if j>1
    %     adjA = loadings.spr.a{j};
    %     adjB = [loadings.spr.b{j} zeros(options.mdl.nmat,options.mdl.nlocalunsp+(options.mdl.nurf-options.mdl.nlocalunsp)*options.mdl.nlunsp)];
    %     analysis.varAnalysis.spr{j} = varanalysis(options.mdl.ord'*in.step2Joint.c_p,...
    %         options.mdl.ord'*in.step2Joint.phi_p*options.mdl.ord,...
    %         options.mdl.ord'*in.step2Joint.sig_p*options.mdl.ord,adjA,adjB,...
    %         options.mdl.ord,options.simul.additional_shocks,...
    %         options.mdl.IRFHor,options.mdl.varDecompHor,options.simul.wantHistDecomp,options.simul.wantIRF,options.simul.wantVarDecomp,...
    %         future_paths,future_shocks,options.ind_scenarPath,options.ind_scenarShock,options.mdl,riskFactors,[]);
    % end
end





% Plot figures ------------------------------------------------------------
if options.simul.wantIRF % enter if IRFs are demanded
    if options.fig.wantFiguresIRF
        % IRF of risk factors to a 1 StD shock on other factors
        for j = 1:options.mdl.nfct % loop over the number of factors
            figureName  = ['IRF_factors_1_StD_shock_to_',options.nm.rf{j}];
            figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
            for i = 1:options.mdl.nfct % loop over the number of factors
                subplot(ceil(options.mdl.nfct/4),4,i)
                plot(squeeze(analysis.varAnalysis.lev.riskFactorsIRF(i,j,:)))
                line('XData', xlim, 'YData', [0 0],'Color',[0.4 0.4 0.4]); % 'Color'=[0.4 0.4 0.4]=grey for line at 0
                title([options.nm.rf{i}])
            end
            if options.fig.wantFiguresSaved
                %                 saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
                saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
            end
            % pause(0.1)
            close all
            % pause(0.1)
        end

        % IRF of risk factors to additional shocks on other factors
        if isempty(options.simul.additional_shocks)==0 % enter if the matrix of additional shocks is not empty
            for j = 1:size(options.simul.additional_shocks,2) % loop over the number of additional shocks
                figureName  = ['IRF_factors_additional_shock_#',num2str(j)];
                figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
                for i = 1:options.mdl.nfct % loop over the number of factors
                    subplot(ceil(options.mdl.nfct/4),4,i)
                    plot(squeeze(analysis.varAnalysis.lev.riskFactorsIRF_add(i,j,:)))
                    line('XData', xlim, 'YData', [0 0],'Color',[0.4 0.4 0.4]); % 'Color'=[0.4 0.4 0.4]=grey for line at 0
                    title([options.nm.rf{i}])
                end
                if options.fig.wantFiguresSaved
                    %                     saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
                    saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
                end
                % pause(0.1)
                close all
                % pause(0.1)
            end
        end
        % IRF of yields to a 1 StD shock on factors
        for k = 1:options.mdl.nts % loop over the number of term structures
            if k == 1
                for j = 1:options.mdl.nfct % loop over the number of factors
                    figureName  = ['IRF_yields_',options.nm.ts{k},'_1_StD_shock_to_',options.nm.rf{j}];
                    figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
                    for i = 1:options.mdl.nmat % loop over the number of maturities
                        subplot(ceil(options.mdl.nmat/4),4,i)
                        plot(squeeze(analysis.varAnalysis.lev.yieldsIRF(i,j,:)))
                        line('XData', xlim, 'YData', [0 0],'Color',[0.4 0.4 0.4]); % 'Color'=[0.4 0.4 0.4]=grey for line at 0
                        title([options.nm.mat{i}])
                    end
                    if options.fig.wantFiguresSaved
                        %                         saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
                        saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
                    end
                    % pause(0.1)
                    close all
                    % pause(0.1)
                end



                for j = 1:options.mdl.nfct % loop over the number of factors
                    figureName  = ['IRF_Fw1y_',options.nm.ts{k},'_1_StD_shock_to_',options.nm.rf{j}];
                    figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
                    for i = 1:options.mdl.nmat % loop over the number of maturities
                        subplot(ceil(options.mdl.nmat/4),4,i)
                        plot(squeeze(analysis.varAnalysis.Fw1y.yieldsIRF(i,j,:)))
                        line('XData', xlim, 'YData', [0 0],'Color',[0.4 0.4 0.4]); % 'Color'=[0.4 0.4 0.4]=grey for line at 0
                        title([options.nm.mat{i}])
                    end
                    if options.fig.wantFiguresSaved
                        %                         saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
                        saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
                    end
                    % pause(0.1)
                    close all
                    % pause(0.1)
                end

                for j = 1:options.mdl.nfct % loop over the number of factors
                    figureName  = ['IRF_Fw5y_',options.nm.ts{k},'_1_StD_shock_to_',options.nm.rf{j}];
                    figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
                    for i = 1:options.mdl.nmat % loop over the number of maturities
                        subplot(ceil(options.mdl.nmat/4),4,i)
                        plot(squeeze(analysis.varAnalysis.Fw5y.yieldsIRF(i,j,:)))
                        line('XData', xlim, 'YData', [0 0],'Color',[0.4 0.4 0.4]); % 'Color'=[0.4 0.4 0.4]=grey for line at 0
                        title([options.nm.mat{i}])
                    end
                    if options.fig.wantFiguresSaved
                        %                         saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
                        saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
                    end
                    % pause(0.1)
                    close all
                    % pause(0.1)
                end



            end
            % if k>1
            %     for j = 1:options.mdl.nfct % loop over the number of factors
            %         figureName  = ['IRF_spreads_',options.nm.ts{k},'_1_StD_shock_to_',options.nm.rf{j}];
            %         figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
            %         for i = 1:options.mdl.nmat % loop over the number of maturities
            %             subplot(ceil(options.mdl.nmat/4),4,i)
            %             plot(squeeze(analysis.varAnalysis.spr{k}.yieldsIRF(i,j,:)))
            %             line('XData', xlim, 'YData', [0 0],'Color',[0.4 0.4 0.4]); % 'Color'=[0.4 0.4 0.4]=grey for line at 0
            %             title([options.nm.mat{i}])
            %         end
            %         if options.fig.wantFiguresSaved
            %             %                         saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
            %             saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
            %         end
            %         % pause(0.1)
            %         close all
            %         % pause(0.1)
            %     end
            % end
        end
        
        % IRF of yields to additional shocks on factors
        if isempty(options.simul.additional_shocks)==0 % enter if the matrix of additional shocks is not empty
            for k = 1:options.mdl.nts % loop over the number of term structures
                if k == 1
                    for j = 1:size(options.simul.additional_shocks,2) % loop over the number of additional shocks
                        figureName  = ['IRF_yields_',options.nm.ts{k},'_additional_shock_#',num2str(j)];
                        figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
                        for i = 1:options.mdl.nmat % loop over the number of maturities
                            subplot(ceil(options.mdl.nmat/4),4,i)
                            plot(squeeze(analysis.varAnalysis.lev.yieldsIRF_add(i,j,:)))
                            line('XData', xlim, 'YData', [0 0],'Color',[0.4 0.4 0.4]); % 'Color'=[0.4 0.4 0.4]=grey for line at 0
                            title([options.nm.mat{i}])
                        end
                        if options.fig.wantFiguresSaved
                            %                             saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
                            saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
                        end
                        % pause(0.1)
                        close all
                        % pause(0.1)
                    end
                end
                % if k>1
                %     for j = 1:size(options.simul.additional_shocks,2) % loop over the number of additional shocks
                %         figureName  = ['IRF_spreads_',options.nm.ts{k},'_additional_shock_#',num2str(j)];
                %         figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
                %         for i = 1:options.mdl.nmat % loop over the number of maturities
                %             subplot(ceil(options.mdl.nmat/4),4,i)
                %             plot(squeeze(analysis.varAnalysis.spr{k}.yieldsIRF_add(i,j,:)))
                %             line('XData', xlim, 'YData', [0 0],'Color',[0.4 0.4 0.4]); % 'Color'=[0.4 0.4 0.4]=grey for line at 0
                %             title([options.nm.mat{i}])
                %         end
                %         if options.fig.wantFiguresSaved
                %             %                             saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
                %             saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
                %         end
                %         % pause(0.1)
                %         close all
                %         % pause(0.1)
                %     end
                % end
            end
        end
        
    end
end

if options.fig.wantFigures
    % Plot of the structural shocks (factors)
    figureName  = 'Factors_structural_shocks';
    figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
    for i = 1:options.mdl.nfct % loop over the number of factors
        subplot(ceil(options.mdl.nfct/4),4,i)
        plot(squeeze(analysis.varAnalysis.lev.structural_shocks_factors(:,i)))
        title([options.nm.rf{i}])
    end
    if options.fig.wantFiguresSaved
        %             saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
        saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
    end
    % pause(0.1)
    close all
    % pause(0.1)
    
    % Historical decomposition of risk factors
    if options.simul.wantHistDecomp % enter if variance decomposition is demanded
        figureName  = 'Historical_decomposition_factors';
        figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
        for j = 1:options.mdl.nfct % loop over the number of factors
            subplot(ceil(options.mdl.nfct/4),4,j)
            area(permute(analysis.varAnalysis.lev.riskFactorsHistOriginal(j,:,:),[3 2 1]))
            title([options.nm.rf{j}])
            if j == options.mdl.nfct
                legend(options.nm.rf)
            end
        end
        if options.fig.wantFiguresSaved
            %         saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
            saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
        end
        % pause(0.1)
        close all
        % pause(0.1)
    end
    
    % Historical decomposition of yields
    if options.simul.wantHistDecomp % enter if variance decomposition is demanded
        for k = 1:options.mdl.nts % loop over the number of term structures
            if k == 1
                figureName  = ['Historical_decomposition_yields_',options.nm.ts{k}];
                figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
                for j = 1:options.mdl.nmat % loop over the number of maturities
                    subplot(ceil(options.mdl.nmat/2),2,j)
                    area(permute(analysis.varAnalysis.lev.yieldsHistDecomp(j,:,:),[3 2 1]))
                    if j == options.mdl.nmat
                        legend(options.nm.rf)
                    end
                    title([options.nm.mat{j}])
                end
                if options.fig.wantFiguresSaved
                    %                 saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
                    saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
                end
                % pause(0.1)
                close all
                % pause(0.1)



                figureName  = ['Historical_decomposition_Fw1y_',options.nm.ts{k}];
                figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
                for j = 1:options.mdl.nmat % loop over the number of maturities
                    subplot(ceil(options.mdl.nmat/2),2,j)
                    area(permute(analysis.varAnalysis.Fw1y.yieldsHistDecomp(j,:,:),[3 2 1]))
                    if j == options.mdl.nmat
                        legend(options.nm.rf)
                    end
                    title([options.nm.mat{j}])
                end
                if options.fig.wantFiguresSaved
                    %                 saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
                    saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
                end
                % pause(0.1)
                close all
                % pause(0.1)



                figureName  = ['Historical_decomposition_Fw5y_',options.nm.ts{k}];
                figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
                for j = 1:options.mdl.nmat % loop over the number of maturities
                    subplot(ceil(options.mdl.nmat/2),2,j)
                    area(permute(analysis.varAnalysis.Fw5y.yieldsHistDecomp(j,:,:),[3 2 1]))
                    if j == options.mdl.nmat
                        legend(options.nm.rf)
                    end
                    title([options.nm.mat{j}])
                end
                if options.fig.wantFiguresSaved
                    %                 saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
                    saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
                end
                % pause(0.1)
                close all
                % pause(0.1)
            end
            % if k>1
            %     figureName  = ['Historical_decomposition_spreads_',options.nm.ts{k}];
            %     figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
            %     for j = 1:options.mdl.nmat % loop over the number of maturities
            %         subplot(ceil(options.mdl.nmat/2),2,j)
            %         area(permute(analysis.varAnalysis.spr{k}.yieldsHistDecomp(j,:,:),[3 2 1]))
            %         title([options.nm.mat{j}])
            %         if j == options.mdl.nmat
            %             legend(options.nm.rf)
            %         end
            %     end
            %     if options.fig.wantFiguresSaved
            %         %                 saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
            %         saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
            %     end
            %     % pause(0.1)
            %     close all
            %     % pause(0.1)
            % end
        end
    end
    
    % % % Historical decomposition of risk factors according to 3 groups
    % % if options.simul.wantHistDecomp % enter if variance decomposition is demanded
    % %     figureName  = 'Historical_decomposition_factors_3groups';
    % %     figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
    % %     for j = 1:options.mdl.nfct % loop over the number of factors
    % %         subplot(ceil(options.mdl.nfct/4),4,j)
    % %         area(permute(analysis.varAnalysis.lev{1}.riskFactorsHistOriginal_3setOfFactors(j,:,:),[3 2 1]))
    % %         if j == options.mdl.nfct
    % %             legend('Country-specific factors','Common factors','Non-fundamental factors')
    % %         end
    % %         title([options.nm.rf{j}])
    % %     end
    % %     if options.fig.wantFiguresSaved
    % %         %         saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
    % %         saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
    % %     end
    % %     % pause(0.1)
    % %     close all
    % %     % pause(0.1)
    % % end
    
    % % % Historical decomposition of yields according to 3 groups
    % % if options.simul.wantHistDecomp % enter if variance decomposition is demanded
    % %     for k = 1:options.mdl.nts % loop over the number of term structures
    % %         if k == 1
    % %             figureName  = ['Historical_decomposition_yields_',options.nm.ts{k},'_3groups'];
    % %             figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
    % %             for j = 1:options.mdl.nmat % loop over the number of maturities
    % %                 subplot(ceil(options.mdl.nmat/2),2,j)
    % %                 area(permute(analysis.varAnalysis.lev{k}.yieldsHistOriginal_3setOfFactors(j,:,:),[3 2 1]))
    % %                 if j == options.mdl.nmat
    % %                     legend('Country-specific factors','Common factors','Non-fundamental factors')
    % %                 end
    % %                 title([options.nm.mat{j}])
    % %             end
    % %             if options.fig.wantFiguresSaved
    % %                 %                 saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
    % %                 saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
    % %             end
    % %             % pause(0.1)
    % %             close all
    % %             % pause(0.1)
    % %         end
    % %         if k>1
    % %             figureName  = ['Historical_decomposition_spreads_',options.nm.ts{k},'_3groups'];
    % %             figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
    % %             for j = 1:options.mdl.nmat % loop over the number of maturities
    % %                 subplot(ceil(options.mdl.nmat/2),2,j)
    % %                 area(permute(analysis.varAnalysis.spr{k}.yieldsHistOriginal_3setOfFactors(j,:,:),[3 2 1]))
    % %                 title([options.nm.mat{j}])
    % %                 if j == options.mdl.nmat
    % %                     legend('Country-specific factors','Common factors','Non-fundamental factors')
    % %                 end
    % %             end
    % %             if options.fig.wantFiguresSaved
    % %                 %                 saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
    % %                 saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
    % %             end
    % %             % pause(0.1)
    % %             close all
    % %             % pause(0.1)
    % %         end
    % %     end
    % % end
    
    % Variance decomposition of risk factors
    if options.simul.wantVarDecomp % enter if variance decomposition is demanded
        figureName  = 'Variance_decomposition_factors';
        figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
        for j = 1:options.mdl.nfct % loop over the number of factors
            subplot(ceil(options.mdl.nfct/4),4,j)
            area(permute(analysis.varAnalysis.lev.riskFactorsVarDecomp(j,:,:),[3 2 1]))
            ylim([0 1])
            title([options.nm.rf{j}])
            if j == options.mdl.nfct
                legend(options.nm.rf)
            end
        end
        if options.fig.wantFiguresSaved
            %         saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
            saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
        end
        % pause(0.1)
        close all
        % pause(0.1)
    end
    
    % % % Variance decomposition of risk factors according to 3 groups
    % % if options.simul.wantVarDecomp % enter if variance decomposition is demanded
    % %     figureName  = 'Variance_decomposition_factors_3groups';
    % %     figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
    % %     for j = 1:options.mdl.nfct % loop over the number of factors
    % %         subplot(ceil(options.mdl.nfct/4),4,j)
    % %         area(permute(analysis.varAnalysis.lev{1}.riskFactorsVarDecomp_3setOfFactors(j,:,:),[3 2 1]))
    % %         ylim([0 1])
    % %         title([options.nm.rf{j}])
    % %         if j == options.mdl.nfct
    % %             legend('Country-specific factors','Common factors','Non-fundamental factors')
    % %         end
    % %     end
    % %     if options.fig.wantFiguresSaved
    % %         %         saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
    % %         saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
    % %     end
    % %     % pause(0.1)
    % %     close all
    % %     % pause(0.1)
    % % end
    
    % Variance decomposition of yields
    if options.simul.wantVarDecomp % enter if variance decomposition is demanded
        for k = 1:options.mdl.nts % loop over the number of term structures
            if k == 1
                figureName  = ['Variance_decomposition_yields_',options.nm.ts{k}];
                figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
                for j = 1:options.mdl.nmat % loop over the number of maturities
                    subplot(ceil(options.mdl.nmat/2),2,j)
                    area(permute(analysis.varAnalysis.lev.yieldsVarDecomp(j,:,:),[3 2 1]))
                    ylim([0 1])
                    title([options.nm.mat{j}])
                    if j == options.mdl.nmat
                        legend(options.nm.rf)
                    end
                end
                if options.fig.wantFiguresSaved
                    %                 saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
                    saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
                end
                % pause(0.1)
                close all
                % pause(0.1)
            
            
                figureName  = ['Variance_decomposition_Fw1y_',options.nm.ts{k}];
                figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
                for j = 1:options.mdl.nmat % loop over the number of maturities
                    subplot(ceil(options.mdl.nmat/2),2,j)
                    area(permute(analysis.varAnalysis.Fw1y.yieldsVarDecomp(j,:,:),[3 2 1]))
                    ylim([0 1])
                    title([options.nm.mat{j}])
                    if j == options.mdl.nmat
                        legend(options.nm.rf)
                    end
                end
                if options.fig.wantFiguresSaved
                    %                 saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
                    saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
                end
                % pause(0.1)
                close all
                % pause(0.1)

                figureName  = ['Variance_decomposition_Fw5y_',options.nm.ts{k}];
                figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
                for j = 1:options.mdl.nmat % loop over the number of maturities
                    subplot(ceil(options.mdl.nmat/2),2,j)
                    area(permute(analysis.varAnalysis.Fw5y.yieldsVarDecomp(j,:,:),[3 2 1]))
                    ylim([0 1])
                    title([options.nm.mat{j}])
                    if j == options.mdl.nmat
                        legend(options.nm.rf)
                    end
                end
                if options.fig.wantFiguresSaved
                    %                 saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
                    saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
                end
                % pause(0.1)
                close all
                % pause(0.1)

            
            end
            % if k>1
            %     figureName  = ['Variance_decomposition_spreads_',options.nm.ts{k}];
            %     figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
            %     for j = 1:options.mdl.nmat % loop over the number of maturities
            %         subplot(ceil(options.mdl.nmat/2),2,j)
            %         area(permute(analysis.varAnalysis.spr{k}.yieldsVarDecomp(j,:,:),[3 2 1]))
            %         ylim([0 1])
            %         title([options.nm.mat{j}])
            %         if j == options.mdl.nmat
            %             legend(options.nm.rf)
            %         end
            %     end
            %     if options.fig.wantFiguresSaved
            %         %                 saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
            %         saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
            %     end
            %     % pause(0.1)
            %     close all
            %     % pause(0.1)
            % end
        end
    end
    
    % Scenario analysis: path is given
    if isempty(future_paths)==0 % enter if not empty
        % Figure for factors (scenario analysis, path given)
        figureName  = 'Conditional_forecasts_path_factors';
        figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
        for j = 1:options.mdl.nfct % loop over the number of factors (spanned + unspanned)
            subplot(ceil(size(riskFactors,2)/3),3,j)
            plot(riskFactors(:,j))
            hold on
            plot([inf*ones(options.ind_scenarPath-2,1); riskFactors(options.ind_scenarPath-1,j); analysis.varAnalysis.lev.scenarPath_conditional_forecasts(:,j)],'Color','k')
            hold on
            plot([inf*ones(options.ind_scenarPath-2,1); riskFactors(options.ind_scenarPath-1,j); analysis.varAnalysis.lev.Unconditional_forecasts(:,j)],'Color','r')
            title([options.nm.rf{j}])
            if j == options.mdl.nfct
                legend('Data','Conditional forecasts','Unconditional forecasts')
            end
            hold off
        end
        if options.fig.wantFiguresSaved
            %     saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
            saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
        end
        % pause(0.1)
        close all
        % pause(0.1)
        
        % Figure for yields (scenario analysis, path given)
        for i = 1:options.mdl.nts
            matInd = (1:options.mdl.nmat)+options.mdl.nmat*(i-1); % selects yields of a particular yield curve
            yi = y(:,matInd);
            if i == 1 % yields of best rated term structure
                figureName  = ['Conditional_forecasts_path_yields_',options.nm.ts{1}];
                figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
                for j = 1:options.mdl.nmat % loop over the number of factors (spanned + unspanned)
                    subplot(ceil(options.mdl.nmat/4),4,j)
                    plot(yi(:,j))
                    hold on
                    plot([inf*ones(options.ind_scenarPath-2,1); yi(options.ind_scenarPath-1,j); analysis.varAnalysis.lev.scenarPath_conditional_forecasts_yields(:,j)],'Color','k')
                    hold on
                    plot([inf*ones(options.ind_scenarPath-2,1); yi(options.ind_scenarPath-1,j); analysis.varAnalysis.lev.Unconditional_forecasts_yields(:,j)],'Color','r')
                    title([options.nm.mat{j}])
                    if j == options.mdl.nmat
                        legend('Data','Conditional forecasts','Unconditional forecasts')
                    end
                    hold off
                end
                if options.fig.wantFiguresSaved
                    %            saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
                    saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
                end
                % pause(0.1)
                close all
                % pause(0.1)
                % 3D surface plot
                figureName  = ['Conditional_forecasts_path_yields_3D_',options.nm.ts{1}];
                figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
                surf(yi(:,matInd))
                hold on
                surf([inf*ones(options.ind_scenarPath-2,options.mdl.nmat); yi(options.ind_scenarPath-1,matInd); analysis.varAnalysis.lev.scenarPath_conditional_forecasts_yields],'EdgeColor','g')
                hold on
                surf([inf*ones(options.ind_scenarPath-2,options.mdl.nmat); yi(options.ind_scenarPath-1,matInd); analysis.varAnalysis.lev.Unconditional_forecasts_yields],'EdgeColor','r')
                set(gca,'Ydir','reverse','XTickLabel',options.nm.mat)
                xlabel('Maturities')
                ylabel('Months')
                legend('Black edges: data','Green edges: conditional forecasts','Red edges: unconditional forecasts')
                hold off
                if options.fig.wantFiguresSaved
                    %                     saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
                    saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
                end
                % pause(0.1)
                close all
                % pause(0.1)
            end
            % if i>1 % spreads
            %     figureName  = ['Conditional_forecasts_path_spreads_',options.nm.ts{i}];
            %     figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
            %     for j = 1:options.mdl.nmat % loop over the number of factors (spanned + unspanned)
            %         subplot(ceil(options.mdl.nmat/4),4,j)
            %         plot(yi(:,j)-y(:,j))
            %         hold on
            %         plot([inf*ones(options.ind_scenarPath-2,1); yi(options.ind_scenarPath-1,j)-y(options.ind_scenarPath-1,j); analysis.varAnalysis.spr{i}.scenarPath_conditional_forecasts_yields(:,j)],'Color','k')
            %         hold on
            %         plot([inf*ones(options.ind_scenarPath-2,1); yi(options.ind_scenarPath-1,j)-y(options.ind_scenarPath-1,j); analysis.varAnalysis.spr{i}.Unconditional_forecasts_yields(:,j)],'Color','r')
            %         title([options.nm.mat{j}])
            %         if j == options.mdl.nmat
            %             legend('Data','Conditional forecasts','Unconditional forecasts')
            %         end
            %         hold off
            %     end
            %     if options.fig.wantFiguresSaved
            %         %            saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
            %         saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
            %     end
            %     % pause(0.1)
            %     close all
            %     % pause(0.1)
            %     % 3D surface plot
            %     figureName  = ['Conditional_forecasts_path_spreads_3D_',options.nm.ts{i}];
            %     figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
            %     surf(yi-y(:,1:options.mdl.nmat))
            %     hold on
            %     surf([inf*ones(options.ind_scenarPath-2,options.mdl.nmat); yi(options.ind_scenarPath-1,:)-y(options.ind_scenarPath-1,1:options.mdl.nmat); analysis.varAnalysis.spr{i}.scenarPath_conditional_forecasts_yields],'EdgeColor','g')
            %     hold on
            %     surf([inf*ones(options.ind_scenarPath-2,options.mdl.nmat); yi(options.ind_scenarPath-1,:)-y(options.ind_scenarPath-1,1:options.mdl.nmat); analysis.varAnalysis.spr{i}.Unconditional_forecasts_yields],'EdgeColor','r')
            %     set(gca,'Ydir','reverse','XTickLabel',options.nm.mat)
            %     xlabel('Maturities')
            %     ylabel('Months')
            %     legend('Black edges: data','Green edges: conditional forecasts','Red edges: unconditional forecasts')
            %     hold off
            %     if options.fig.wantFiguresSaved
            %         %                     saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
            %         saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
            %     end
            %     % pause(0.1)
            %     close all
            %     % pause(0.1)
            % end
        end
    end
    
    % Scenario analysis: shocks are given
    if isempty(future_shocks)==0 % enter if not empty
        % Figure for factors (scenario analysis, shocks given)
        figureName  = 'Conditional_forecasts_shocks_factors';
        figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
        for j = 1:options.mdl.nfct % loop over the number of factors (spanned + unspanned)
            subplot(ceil(size(riskFactors,2)/3),3,j)
            plot(riskFactors(:,j))
            hold on
            plot([inf*ones(options.ind_scenarShock-2,1); riskFactors(options.ind_scenarShock-1,j); analysis.varAnalysis.lev.scenarShock_conditional_forecasts(:,j)],'Color','k')
            hold on
            plot([inf*ones(options.ind_scenarShock-2,1); riskFactors(options.ind_scenarShock-1,j); analysis.varAnalysis.lev.Unconditional_forecasts(:,j)],'Color','r')
            title([options.nm.rf{j}])
            if j == options.mdl.nfct
                legend('Data','Conditional forecasts','Unconditional forecasts')
            end
            hold off
        end
        if options.fig.wantFiguresSaved
            %     saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
            saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
        end
        % pause(0.1)
        close all
        % pause(0.1)
        
        % Figure for yields (scenario analysis, shocks given)
        for i = 1:options.mdl.nts
            matInd = (1:options.mdl.nmat)+options.mdl.nmat*(i-1); % selects yields of a particular yield curve
            yi = y(:,matInd);
            if i == 1 % yields of best rated term structure
                figureName  = ['Conditional_forecasts_shocks_yields_',options.nm.ts{1}];
                figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
                for j = 1:options.mdl.nmat % loop over the number of factors (spanned + unspanned)
                    subplot(ceil(options.mdl.nmat/4),4,j)
                    plot(yi(:,j))
                    hold on
                    plot([inf*ones(options.ind_scenarShock-2,1); yi(options.ind_scenarShock-1,j); analysis.varAnalysis.lev.scenarShock_conditional_forecasts_yields(:,j)],'Color','k')
                    hold on
                    plot([inf*ones(options.ind_scenarShock-2,1); yi(options.ind_scenarShock-1,j); analysis.varAnalysis.lev.Unconditional_forecasts_yields(:,j)],'Color','r')
                    title([options.nm.mat{j}])
                    if j == options.mdl.nmat
                        legend('Data','Conditional forecasts','Unconditional forecasts')
                    end
                    hold off
                end
                if options.fig.wantFiguresSaved
                    %            saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
                    saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
                end
                % pause(0.1)
                close all
                % pause(0.1)
                % 3D surface plot
                figureName  = ['Conditional_forecasts_shocks_yields_3D_',options.nm.ts{1}];
                figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
                surf(yi(:,matInd))
                hold on
                surf([inf*ones(options.ind_scenarShock-2,options.mdl.nmat); yi(options.ind_scenarShock-1,matInd); analysis.varAnalysis.lev.scenarShock_conditional_forecasts_yields],'EdgeColor','g')
                hold on
                surf([inf*ones(options.ind_scenarShock-2,options.mdl.nmat); yi(options.ind_scenarShock-1,matInd); analysis.varAnalysis.lev.Unconditional_forecasts_yields],'EdgeColor','r')
                set(gca,'Ydir','reverse','XTickLabel',options.nm.mat)
                xlabel('Maturities')
                ylabel('Months')
                legend('Black edges: data','Green edges: conditional forecasts','Red edges: unconditional forecasts')
                hold off
                if options.fig.wantFiguresSaved
                    %                     saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
                    saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
                end
                % pause(0.1)
                close all
                % pause(0.1)
            end
            % if i>1 % spreads
            %     figureName  = ['Conditional_forecasts_shocks_spreads_',options.nm.ts{i}];
            %     figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
            %     for j = 1:options.mdl.nmat % loop over the number of factors (spanned + unspanned)
            %         subplot(ceil(options.mdl.nmat/4),4,j)
            %         plot(yi(:,j)-y(:,j))
            %         hold on
            %         plot([inf*ones(options.ind_scenarShock-2,1); yi(options.ind_scenarShock-1,j)-y(options.ind_scenarShock-1,j); analysis.varAnalysis.spr{i}.scenarShock_conditional_forecasts_yields(:,j)],'Color','k')
            %         hold on
            %         plot([inf*ones(options.ind_scenarShock-2,1); yi(options.ind_scenarShock-1,j)-y(options.ind_scenarShock-1,j); analysis.varAnalysis.spr{i}.Unconditional_forecasts_yields(:,j)],'Color','r')
            %         title([options.nm.mat{j}])
            %         if j == options.mdl.nmat
            %             legend('Data','Conditional forecasts','Unconditional forecasts')
            %         end
            %         hold off
            %     end
            %     if options.fig.wantFiguresSaved
            %         %            saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
            %         saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
            %     end
            %     % pause(0.1)
            %     close all
            %     % pause(0.1)
            %     % 3D surface plot
            %     figureName  = ['Conditional_forecasts_shocks_spreads_3D_',options.nm.ts{i}];
            %     figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
            %     surf(yi-y(:,1:options.mdl.nmat))
            %     hold on
            %     surf([inf*ones(options.ind_scenarShock-2,options.mdl.nmat); yi(options.ind_scenarShock-1,:)-y(options.ind_scenarShock-1,1:options.mdl.nmat); analysis.varAnalysis.spr{i}.scenarShock_conditional_forecasts_yields],'EdgeColor','g')
            %     hold on
            %     surf([inf*ones(options.ind_scenarShock-2,options.mdl.nmat); yi(options.ind_scenarShock-1,:)-y(options.ind_scenarShock-1,1:options.mdl.nmat); analysis.varAnalysis.spr{i}.Unconditional_forecasts_yields],'EdgeColor','r')
            %     set(gca,'Ydir','reverse','XTickLabel',options.nm.mat)
            %     xlabel('Maturities')
            %     ylabel('Months')
            %     legend('Black edges: data','Green edges: conditional forecasts','Red edges: unconditional forecasts')
            %     hold off
            %     if options.fig.wantFiguresSaved
            %         %                     saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.bmp'])
            %         saveas(figure2save,[options.fig.figureDirectory,'/',figureName,'.fig'])
            %     end
            %     % pause(0.1)
            %     close all
            %     % pause(0.1)
            % end
        end
    end
end
