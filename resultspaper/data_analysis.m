% data analysis
%% TO DO
% the order of the variables: we need to be able to put the ILS factors as last
% Clean previous output
% cointegrationvar(longrun) adjust the state variables and
% make sure you can set options via the main file
clear
clc
close all
cd ../
tEnd = 224;
country{1} = 'EA';
country{2} = 'US';
for  jCountry = 1:2
    for jLags = [3]
        %     profile on
        clearvars -except jLags jCountry country dataGraphs tEnd
        %     allLags = [0 1 3 6 9 13];
        clc
        close all
        % Turn off all warnings
        warning('off','all');
        
        % Change format of printed figures
        format bank; % choose: 'bank' to display only 2 figures after the coma
        
        % Enable underscores in names of factors on graphics
        set(0,'DefaulttextInterpreter','none')


        % Indicate path to file containing functions
        addpath(genpath('directories'))
        options.dataYieldsDirectory = [pwd,'/data/'];
        options.dataUnspFactorsDirectory = [pwd,'/data/'];
        % Options names (options.nm) ----------------------------------------------
        % term structures
        % The best-rated (or riskfree) yields should be ordered first
        
        options.nm.ts{1} = country{jCountry} ;
        load('dataILS_all.mat')
        options.mdl.mat                           = [1	2	3	4	5	6	7	8	9	10  12  15 20 25 30];           % must correspond to the names in original yield data file
        for j=1:numel(options.mdl.mat)
            matSelect(j,:) = (data.(options.nm.ts{1}).maturities==options.mdl.mat(j));
        end
        dataZCYields(:,:,1) =  data.(options.nm.ts{1}).month.ils(1:tEnd,sum(matSelect,1)>0)/100;
        dates = data.(options.nm.ts{1}).month.timestr; 
        clear matSelect data
        load data_macro
        
        options.mdl.n_small_macro                 = 3;
        options.mdl.n_extra_macro                 = 2;
        options.mdl.nsrf_bestRating               = 3;                   % number of spanned risk factors (here, principal components) to be extracted from the term structure of bonds with the best rating
        dataGraphs{jCountry}.unsp(:,1+options.mdl.n_extra_macro) = 12*((data_macro.(options.nm.ts{1})(13:tEnd+12,5))-data_macro.(options.nm.ts{1})(12:tEnd+12-1,5))./(data_macro.(options.nm.ts{1})(12:tEnd+12-1,5));
        dataGraphs{jCountry}.unsp(:,2+options.mdl.n_extra_macro) = 12*((data_macro.(options.nm.ts{1})(13:tEnd+12,4))-data_macro.(options.nm.ts{1})(12:tEnd+12-1,4))./(data_macro.(options.nm.ts{1})(12:tEnd+12-1,4));
        dataGraphs{jCountry}.unsp(:,2+options.mdl.n_extra_macro) = dataGraphs{jCountry}.unsp(:,2+options.mdl.n_extra_macro) - mean(dataGraphs{jCountry}.unsp(:,2+options.mdl.n_extra_macro));
        dataGraphs{jCountry}.unsp(:,3+options.mdl.n_extra_macro) = data_macro.(options.nm.ts{1})(13:tEnd+12,3)/100;


        options.nm.rf{1} = 'Level';
        options.nm.rf{2} = 'Slope';
        options.nm.rf{3} = 'Curvature';
        
        options.nm.rf{1+options.mdl.nsrf_bestRating+options.mdl.n_extra_macro} = 'Inflation';
        options.nm.rf{2+options.mdl.nsrf_bestRating+options.mdl.n_extra_macro} = 'Real Activity';
        options.nm.rf{3+options.mdl.nsrf_bestRating+options.mdl.n_extra_macro} = 'One-year rate';
        options.nm.rf{4+options.mdl.nsrf_bestRating+options.mdl.n_extra_macro} = 'Long-run inflation';
        options.nm.rf{5+options.mdl.nsrf_bestRating+options.mdl.n_extra_macro} = 'Long-run real rate';
        
        dataGraphs{jCountry}.unsp(:,1) = (data_macro.(options.nm.ts{1})(13:tEnd+12,10))/100;
        options.nm.rf{1+options.mdl.nsrf_bestRating} = 'Global Activity';
        roil = data_macro.(options.nm.ts{1})(:,6)./data_macro.(options.nm.ts{1})(:,5);
        dataGraphs{jCountry}.unsp(:,2) = log(roil(13:tEnd+12,:))-mean(log(roil(13:tEnd+12,:)));
        options.nm.rf{2+options.mdl.nsrf_bestRating} = 'Oil';
 
        
        clear data_macro
        

        load surveys_RRate
        q2m                             = kron(surveys_RRate.(options.nm.ts{1}).SPF_RR(52:end,3:end),[NaN;NaN;1]);
        q2m(1:2,:)= [];        
        dataGraphs{jCountry}.inflexp    = q2m(4:end,1:2)/100; %convert to decimal
        dataGraphs{jCountry}.inflexp    = dataGraphs{jCountry}.inflexp(1:tEnd,:); %convert to decimal
        NaNInd                          = 1-isnan(dataGraphs{jCountry}.inflexp); 
        natural_rate_month              = q2m(4:end,3); %convert to decimal
        natural_rate_month              = natural_rate_month(1:tEnd,1); %convert to decimal
        cf_lr_infl                      = q2m(4:end,4); %convert to decimal
        cf_lr_infl                      = cf_lr_infl(1:tEnd,end)/100;
        cf_lr_i                         = q2m(4:end,5); %convert to decimal
        cf_lr_i                         = cf_lr_i(1:tEnd,1); %convert to decimal 
        dataGraphs{jCountry}.unsp                       = [dataGraphs{jCountry}.unsp dataGraphs{jCountry}.inflexp(:,end) natural_rate_month(1:size(dataGraphs{jCountry}.inflexp(:,end,1)),:)/100;];  % Add long run inflation and real rate to unspanned
        dataGraphs{jCountry}.inflexp_cf                 = ((12-surveys_RRate.(options.nm.ts{1}).CF.inflation(:,2)).*surveys_RRate.(options.nm.ts{1}).CF.inflation(:,3) + (surveys_RRate.(options.nm.ts{1}).CF.inflation(:,2)).*surveys_RRate.(options.nm.ts{1}).CF.inflation(:,4))/1200;
        dataGraphs{jCountry}.inflexp_cf                 = dataGraphs{jCountry}.inflexp_cf(1:size(dataGraphs{jCountry}.inflexp(:,end,1)),:);
        dataGraphs{jCountry}.cf_ip                      = surveys_RRate.(options.nm.ts{1}).CF.ip_wa(:,3);
        dataGraphs{jCountry}.cf_ip                      = dataGraphs{jCountry}.cf_ip(1:size(dataGraphs{jCountry}.inflexp(:,end,1)),:)/100;
        dataGraphs{jCountry}.cf_ip                       = (dataGraphs{jCountry}.cf_ip  - mean(dataGraphs{jCountry}.cf_ip));
        dataGraphs{jCountry}.cf_lr_infl                 = cf_lr_infl(1:size(dataGraphs{jCountry}.inflexp(:,end,1)),end); 
        dataGraphs{jCountry}.cf_lr_i                    = cf_lr_i(1:size(dataGraphs{jCountry}.inflexp(:,end,1)),end)/100;
        dataGraphs{jCountry}.natural_rate               = natural_rate_month(1:size(dataGraphs{jCountry}.inflexp(:,end,1)),end)/100;
        dataGraphs{jCountry}.ratesexp_cf(:,1)           = (108/117 * surveys_RRate.(options.nm.ts{1}).CF.rates(1:size(dataGraphs{jCountry}.inflexp(:,end,1)),4) + 9/117 *surveys_RRate.(options.nm.ts{1}).CF.rates(1:size(dataGraphs{jCountry}.inflexp(:,end,1)),6))/100;
        clear surveys_RRate q2m natural_rate_month  j
        options.mdl.nmat                          = numel(options.mdl.mat);
        options.mdl.nlspUnsp                      = 1;                  % number lags for spanned risk factors
        options.mdl.nlsp                          = 1;                  % number lags for spanned risk factors
        options.mdl.nlunsp                        = jLags;                 % number lags for unspanned risk factors
        options.mdl.nsrf_otherRatings             = 0;                  % number of spanned risk factors (here, principal components) to be extracted from EACH additional term structure of bonds that have other (less good) ratings
        options.mdl.zero_restrictions               = 1;
        options.mdl.intercept                       = 0;
        options.mdl.common_factors                = [1 2 3];          % cannot be empty. indicate common factors
        options.mdl.country_specific_factors      = [3 4 5];
        options.mdl.non_fundamental_factors       = [6 7];            % cannot be empty. indicate non-fundamental factors
        options.mdl.rho_1                         = ones(1,options.mdl.nsrf_bestRating);          % each line of options.mdl.rho_1 corresponds to the "rho_1" (see above) of a term structure. For each line, there must be ones before zeros. E.g.: [1 1 0 0] but not [1 1 0 1].
        options.mdl.nst   = 2;
        
        options.mdl.freq                          = 12;                 % frequency: number of observations per year (used to scale down rho_0 and rho_1 for annualised rates)
        options.mdl.IRFHor                        = 120;                 % impulse response functions horizon for graphs
        options.mdl.varDecompHor                  = 120;                 % variance decomposition horizon for graphs
        options.mdl.zeroRestrictions              = 0;                  % 0: no zero restrictions; 1: zero restrictions so that country-specific variables do not enter in equations of common and non-fundamental factors; 2: idem as 1 and cross-coefficients of principal components from same dataset is 0
        if options.mdl.zeroRestrictions==2 %   ????
            options.mdl.PC                         = [1:options.mdl.nsrf_bestRating];              % indicate PCs of OIS rates
        end
        display(' ')
        display('%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%')
        display('Data work and options settings')
        display('%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%')
        
        % Load original yield data and collect maturities names -------------------
        options.mdl.nts  = length(options.nm.ts); % number of term structures
        for i = 1: size(options.mdl.mat,2)
            options.nm.mat{i} = [num2str(options.mdl.mat(i)),'yr'];
        end
        clear yield_nature Yields
        
        %
        
        
        
        % y(:,2) = y(:,2) - mean(y(:,2));
        
        % Collect unspanned factor names (stored in vector "options.nm.rf" after
        % names of spanned factors)
        options.mdl.nsrf = options.mdl.nsrf_bestRating+options.mdl.nsrf_otherRatings*(options.mdl.nts-1); % total number of spanned risk factors
        
        % Load data for scenario analysis -----------------------------------------
        % Future paths given
        
        % Future structural shocks given
        
        options.dates = []; % collect dates
        clear txtTempUnsp dataTemp txtTemp
        
        % Minor preliminary work --------------------------------------------------
        options.mdl.nmat = length(options.mdl.mat);           % number of maturities
        options.mdl.nurf = size(dataGraphs{jCountry}.unsp,2);                 % number of unspanned risk factors
        options.mdl.nfct = options.mdl.nsrf+options.mdl.nurf; % total number of factors (spanned plus unspanned)
        options.mdl.nstationaryurf = options.mdl.nurf-options.mdl.nst; % total number of factors (spanned plus unspanned)
        
       
        % Data restructuring ------------------------------------------------------
        % Put data on zero-coupon yields in the same matrix
        dataGraphs{jCountry}.ylds = -999*ones(size(dataZCYields,1),options.mdl.nmat*options.mdl.nts);
        for i = 1:options.mdl.nts
            dataGraphs{jCountry}.ylds(:,1+(i-1)*options.mdl.nmat:i*options.mdl.nmat) = dataZCYields(:,:,i);
            if i == 1
                options.mdl.rho_0(i,1) = mean(dataZCYields(:,1,i));
            else
                options.mdl.rho_0(i,1) = mean(dataZCYields(:,1,i))-options.mdl.rho_0(i-1,1);
            end
            
        end
        clear i
        [aPC, bPC, cPC] = pca(dataGraphs{jCountry}.ylds); 
        bPC = dataZCYields*aPC; 
        % Display some summary statistics of zero-coupon yields -------------------
        mat = [1 5 10 15]; 
        Summary_stats_pca = cell(1+4,8);
        Summary_stats = cell(1+numel(mat),7);
        Summary_stats_pca(1,:) = {'Maturities','Mean','StD','Skew','Kurt','Autocorr1','Autocorr3','VarianceExplained'};
        Summary_stats(1,:) = {'Maturities','Mean','StD','Skew','Kurt','Autocorr1','Autocorr3'};
        Summary_stats_pca(2:end,1) = num2cell([1:4]');
        Summary_stats(2:end,1) = num2cell(options.mdl.mat(mat)');
        for n=1:options.mdl.nts 
            Summary_stats(2:end,2) = num2cell(mean(dataZCYields(:,mat,n),1)');
            Summary_stats(2:end,3) = num2cell(std(dataZCYields(:,mat,n),0,1)');
            Summary_stats(2:end,4) = num2cell(skewness(dataZCYields(:,mat,n),0,1)');
            Summary_stats(2:end,5) = num2cell(kurtosis(dataZCYields(:,mat,n),0,1)');
            Summary_stats(2:end,6) = num2cell(diag(corr([dataZCYields(2:end,mat,n),dataZCYields(1:end-1,mat,n)]),numel(mat)));
            Summary_stats(2:end,7) = num2cell(diag(corr([dataZCYields(4:end,mat,n),dataZCYields(1:end-3,mat,n)]),numel(mat)));
            display(' ')
            fprintf('Summary statistics of zero-coupon yields for "%s":\n',options.nm.ts{n})
            disp(Summary_stats)
            Summary_stats_pca(2:end,2) = num2cell(mean(bPC(:,1:4,n),1)');
            Summary_stats_pca(2:end,3) = num2cell(std(bPC(:,1:4,n),0,1)');
            Summary_stats_pca(2:end,4) = num2cell(skewness(bPC(:,1:4,n),0,1)');
            Summary_stats_pca(2:end,5) = num2cell(kurtosis(bPC(:,1:4,n),0,1)');
            Summary_stats_pca(2:end,6) = num2cell(diag(corr([bPC(2:end,1:4,n),bPC(1:end-1,1:4,n)]),4));
            Summary_stats_pca(2:end,7) = num2cell(diag(corr([bPC(4:end,1:4,n),bPC(1:end-3,1:4,n)]),4));
            Summary_stats_pca(2:end,8) = num2cell(cPC(1:4)/sum(cPC)');
        end 
 
        clear n
        dataGraphs{jCountry}.Summary_stats = Summary_stats; 
        dataGraphs{jCountry}.Summary_stats_pca = Summary_stats_pca;
        % Construction of portfolios W --------------------------------------------
        W             = PCs_porfolio_weights(dataGraphs{jCountry}.ylds,options.mdl.nmat,options.mdl.nsrf_bestRating,options.mdl.nsrf_otherRatings);
        options.mdl.w = W;
        dataGraphs{jCountry}.W = W;
        dataGraphs{jCountry}.sp       =  dataGraphs{jCountry}.ylds*options.mdl.w'; % compute P_t
        whichstats = {'tstat','rsquare'};
        for j = 1 : options.mdl.nmat
            stats{j} = regstats(dataGraphs{jCountry}.ylds(:,j),[dataGraphs{jCountry}.sp(:,1:options.mdl.nsrf_bestRating)],'linear',whichstats);
            %     stats1{j} = regstats(dataGraphs{jCountry}.ylds(:,j),[dataGraphs{jCountry}.ylds(:,1) dataGraphs{jCountry}.ylds(:,10)-dataGraphs{jCountry}.ylds(:,1)],'linear',whichstats);
        end
        % hold off 
        
        
    end  
end 

nLags = jLags; 
% Time line for historical decompositions
xlimLow = 2005; 
xlimHigh = 2023; 
timeline = 2005+(nLags-1)/12:1/12:2005+(nLags-1-1)/12+size(dataGraphs{1, 1}.ylds,1)/12;
%% Figure 1 
Figure1 = figure('Position',get(0,'ScreenSize'));
subplot1= subplot(3,2,1,'Parent',Figure1);

%         plot(timeline,dataGraphs{1, 1}.ylds(:,[1 5 10 15]),'LineStyle','--','LineWidth',3,'Color','b');
plot(dates,dataGraphs{1, 1}.ylds(:,[1 5 10 15]),'LineWidth',2);
title('(A) ILS rates EA','FontWeight','bold','FontSize',20);
set(subplot1,'FontSize',20);
% xlim([xlimLow xlimHigh])
legend({'1-year','5-year','10-year','30-year'}, 'Location','northwest',...
    'Orientation','horizontal','FontSize',20,'EdgeColor',[1 1 1]);
hold on,
subplot2= subplot(3,2,2,'Parent',Figure1);
plot(dates,dataGraphs{1, 2}.ylds(:,[1 5 10 15]),'LineWidth',2);
title('(B) ILS rates US','FontWeight','bold','FontSize',20);
set(subplot2,'FontSize',20);
ylim([min(min(dataGraphs{1, 2}.ylds(:,[1 5 10 15])))-.01 max(max(dataGraphs{1, 2}.ylds(:,[1 5 10 15])))+.01])
% xlim([xlimLow xlimHigh])
legend({'1-year','5-year','10-year','30-year'}, 'Location','southeast',...
    'Orientation','horizontal','FontSize',20,'EdgeColor',[1 1 1]);

hold on,
subplot3= subplot(3,2,3,'Parent',Figure1);
yyaxis left
plot(dates,dataGraphs{1, 1}.sp(:,1)-mean(dataGraphs{1, 1}.sp(:,1)),'LineWidth',2);
yyaxis right
plot(dates,dataGraphs{1, 1}.sp(:,2:3)-mean(dataGraphs{1, 1}.sp(:,2:3)),'LineWidth',2);
title('(C) PCs EA','FontWeight','bold','FontSize',20);
set(subplot3,'FontSize',20);
% xlim([xlimLow xlimHigh])
legend({'PC1','PC2','PC3'}, 'Location','northeast',...
    'Orientation','horizontal','FontSize',20,'EdgeColor',[1 1 1]);
hold on,
subplot4= subplot(3,2,4,'Parent',Figure1);
yyaxis left
plot(dates,dataGraphs{1, 2}.sp(:,1)-mean(dataGraphs{1, 2}.sp(:,1)),'LineWidth',2);
yyaxis right
plot(dates,dataGraphs{1, 2}.sp(:,2:3)-mean(dataGraphs{1, 2}.sp(:,2:3)),'LineWidth',2);
title('(D) PCs US','FontWeight','bold','FontSize',20);
set(subplot4,'FontSize',20);
% xlim([xlimLow xlimHigh])
legend({'PC1','PC2','PC3'}, 'Location','northeast',...
    'Orientation','horizontal','FontSize',20,'EdgeColor',[1 1 1]);


hold on,
subplot5= subplot(3,2,5,'Parent',Figure1);
plot(1:size(dataGraphs{1, 1}.W,2),dataGraphs{1, 1}.W,'LineWidth',2);
title('(E) loadings PCs EA','FontWeight','bold','FontSize',20);
set(subplot5,'FontSize',20,'XTick',[1 5 10 15],'XTickLabel',...
    {'1-Year','5-Year','10-Year','30-Year'});
legend({'PC1','PC2','PC3'}, 'Location','southeast',...
    'Orientation','horizontal','FontSize',20,'EdgeColor',[1 1 1]);
hold on,
subplot6= subplot(3,2,6,'Parent',Figure1);
plot(1:size(dataGraphs{1, 2}.W,2),dataGraphs{1, 2}.W,'LineWidth',2);
title('(F) loadings PCs US','FontWeight','bold','FontSize',20);
set(subplot6,'FontSize',20,'XTick',[1 5 10 15],'XTickLabel',...
    {'1-Year','5-Year','10-Year','30-Year'});
legend({'PC1','PC2','PC3'}, 'Location','southeast',...
    'Orientation','horizontal','FontSize',20,'EdgeColor',[1 1 1]);
hold off


%% Figure 2

Figure2 = figure('Position',get(0,'ScreenSize'));
subplot1= subplot(3,3,1,'Parent',Figure2);

%         plot(timeline,dataGraphs{1, 1}.ylds(:,[1 5 10 15]),'LineStyle','--','LineWidth',3,'Color','b');
infl = [dataGraphs{1, 1}.unsp(:,3) dataGraphs{1, 2}.unsp(:,3)]; 
plot(dates,infl,'LineWidth',2);
title('(A) MoM inlation ','FontWeight','bold','FontSize',20);
set(subplot1,'FontSize',20);
% xlim([xlimLow xlimHigh])
legend({'EA','US'},'Location','northwest','Orientation','horizontal','FontSize',20,'EdgeColor',[1 1 1]);


hold on,
subplot2= subplot(3,3,2,'Parent',Figure2);
ip = [dataGraphs{1, 1}.unsp(:,4) dataGraphs{1, 2}.unsp(:,4)]; 
plot(dates,ip,'LineWidth',2);
title('(B) MoM industrial production' ,'FontWeight','bold','FontSize',20);
set(subplot2,'FontSize',20);
% xlim([xlimLow xlimHigh])
legend({'EA','US'},'Location','northwest','Orientation','horizontal','FontSize',20,'EdgeColor',[1 1 1]);

hold on,
subplot3= subplot(3,3,3,'Parent',Figure2);
policy = [dataGraphs{1, 1}.unsp(:,5) dataGraphs{1, 2}.unsp(:,5)]; 
plot(dates,policy,'LineWidth',2);
title('(C) 1-year risk free rate','FontWeight','bold','FontSize',20);
set(subplot3,'FontSize',20);
% xlim([xlimLow xlimHigh])
legend({'EA','US'},'Location','northeast','Orientation','horizontal','FontSize',20,'EdgeColor',[1 1 1]);


hold on,
subplot4= subplot(3,3,4,'Parent',Figure2);
forecasstInfl = [dataGraphs{1, 1}.inflexp_cf dataGraphs{1, 2}.inflexp_cf]; 
plot(dates(NaNInd(:,2)>0),forecasstInfl(NaNInd(:,2)>0,:),'LineWidth',2);
title('(D) 1-year CE inflation','FontWeight','bold','FontSize',20);
set(subplot4,'FontSize',20);
% xlim([xlimLow xlimHigh])
legend({'EA','US'},'Location','northwest','Orientation','horizontal','FontSize',20,'EdgeColor',[1 1 1]);


hold on,
subplot5= subplot(3,3,5,'Parent',Figure2);
forecasstInfl = [dataGraphs{1, 1}.inflexp(:,1) dataGraphs{1, 2}.inflexp(:,1) ]; 
plot(dates(NaNInd(:,2)>0),forecasstInfl(NaNInd(:,2)>0,:),'LineWidth',2);
title('(E) medium-term SPF inflation','FontWeight','bold','FontSize',20);
set(subplot5,'FontSize',20);
% xlim([xlimLow xlimHigh])
legend({'EA','US'},'Location','northwest','Orientation','horizontal','FontSize',20,'EdgeColor',[1 1 1]);


hold on,
subplot6= subplot(3,3,6,'Parent',Figure2);
forecasstInfl = [dataGraphs{1, 1}.inflexp(:,2) dataGraphs{1, 1}.cf_lr_infl]; 
yyaxis left
plot(dates(NaNInd(:,2)>0),forecasstInfl(NaNInd(:,2)>0,:),'LineWidth',2);
forecasstInfl = [dataGraphs{1, 2}.inflexp(:,2) dataGraphs{1, 2}.cf_lr_infl]; 
yyaxis right
plot(dates(NaNInd(:,2)>0,:),forecasstInfl(NaNInd(:,2)>0,:),'LineWidth',2);
title('(F) long-term inflation forecasts','FontWeight','bold','FontSize',20);
set(subplot6,'FontSize',20);
% xlim([xlimLow xlimHigh])
legend({'EA SPF','EA CF','US SPF','US CF'},'Location','northwest','Orientation','horizontal','FontSize',20,'EdgeColor',[1 1 1]);


hold on,
subplot7= subplot(3,3,7,'Parent',Figure2);
natural_rate = [dataGraphs{1, 1}.natural_rate dataGraphs{1, 2}.natural_rate]; 
plot(dates(NaNInd(:,2)>0,:),natural_rate(NaNInd(:,2)>0,:),'LineWidth',2);
title('(G) real rate','FontWeight','bold','FontSize',20);
set(subplot7,'FontSize',20);
% xlim([xlimLow xlimHigh])
legend({'EA','US'},'Location','northeast','Orientation','horizontal','FontSize',20,'EdgeColor',[1 1 1]);
 

hold on,
subplot8= subplot(3,3,8,'Parent',Figure2);
ratesexp_cf = [dataGraphs{1, 1}.ratesexp_cf dataGraphs{1, 2}.ratesexp_cf ]; 
plot(dates,ratesexp_cf,'LineWidth',2);
title('(H) 1-year interest rate CE forecast','FontWeight','bold','FontSize',20);
set(subplot8,'FontSize',20);
% xlim([xlimLow xlimHigh])
legend({'EA','US'},'Location','northeast','Orientation','horizontal','FontSize',20,'EdgeColor',[1 1 1]);

hold on,
subplot9= subplot(3,3,9,'Parent',Figure2);
cf_ip = [dataGraphs{1, 1}.cf_ip(:,1) dataGraphs{1, 2}.cf_ip(:,1) ]; 
plot(dates,cf_ip,'LineWidth',2);
title('(I)  IP CE forecast','FontWeight','bold','FontSize',20);
set(subplot9,'FontSize',20);
% xlim([xlimLow xlimHigh])
legend({'EA','US'},'Location','northwest','Orientation','horizontal','FontSize',20,'EdgeColor',[1 1 1]);
%         legend({'1% E.B.','5% E.B.','33% E.B.','Median','Two-year SPF','Five-year SPF'},...
%             'Position',[0.350026328886739 0.497750354941449 0.351875 0.0446590379537098],...
%             'Orientation','horizontal','FontSize',20,'TextColor','k');



