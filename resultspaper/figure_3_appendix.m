clear
clc
close all
cd ../
addpath(genpath('directories'))
addpath(genpath('cointegration'));
models(3) = 30; 
models(5) = 2;
options.nm.ts{1} = 'US';
options.nm.ts{2} = 'EA';
%options.nm.ts{3} = 'UK';
date = 'August2023_Kilian_levels_new_order';
priors_type = 'Tight'; %'normal';
options.mdl.nsrf_bestRating = [3];
options.mdl.n_extra_macro = [2];
options.mdl.nlunsp = [3];
options.mdl.tv_full_estimate =0;
options.mdl.block_order = 'macro_first'; % 'pc_first' , 'macro_first'

for j = 1:numel(options.mdl.nsrf_bestRating)
    for jj = 1:numel(options.mdl.n_extra_macro)
        for jjj = 1:numel(options.nm.ts)
            for jjjj = 1:numel(options.mdl.nlunsp)
                options.modelname = ['International',num2str(models(5)),'Priors',priors_type,'MaxMat',num2str(models(3)),'Lags',num2str(options.mdl.nlunsp)];

                options.est.resultsDirectory = [pwd,['/estimation/',date,'/',options.nm.ts{jjj},'/',options.modelname]]; % directory where to store the estimation results
                options.fig.figureDirectory  = options.est.resultsDirectory; %[options.est.resultsDirectory,['/',options.nm.ts{1}]]; % directory where to save figures
                load([options.est.resultsDirectory,'/',options.nm.ts{jjj},'.mat'])
                mu = out.step1VAR.coint.prms.mu(1:end-2,1);
                phi = out.step1VAR.coint.prms.phi(1:end-2,1:end-2);
                out.step1VAR.coint.prms.mu_lr = inv(eye(size(mu,1))-phi)*mu;
                out.analysis.varAnalysis.ILS.lev=out.analysis.varAnalysis.lev;
                out.analysis.ILS.lev = out.analysis.yields_fit.lev;
                out.analysis.varAnalysis.RP.lev = out.analysis.varAnalysis.riskPremia.lev;
                all_output.(options.nm.ts{jjj}).(options.modelname) = out;
            end
        end
    end
end
clear mu phi


options.fig.timeline = out.options.fig.timeline-1/12;
% clearvars -except all_output options
load([[pwd,['/estimation_latent/EA/','latent']],'/','EA','.mat'])
all_output.EA.latent = out;
load([[pwd,['/estimation_latent/US/','latent']],'/','US','.mat'])
all_output.US.latent = out;


load([[pwd,['/estimation_latent/EA/','latent']],'/','EA_sub','.mat'])
all_output.EA.latent_sub = out;
load([[pwd,['/estimation_latent/US/','latent']],'/','US_sub','.mat'])
all_output.US.latent_sub = out;



%% US Expected Component
titlesYear = {'2Y','10Y','30Y'};
titles1 = {'1: ','2: ','3: ','4: '};
% titlesA = {'A: US 2Yr EC and ILR','E: EA 2Yr EC and ILR',...
%     'B: US 2Yr stochastic comp.','F: EA 2Yr stochastic comp.',...
%     'C: US 2Yr deterministic comp.','G: EA 2Yr deterministic comp.',...
%     'D: US 2Yr deterministic comp. (Latent)','H: EA 2Yr deterministic comp. (Latent)'};
titlesA = {'A: US 10Yr EC and ILR','E: EA 10Yr EC and ILR',...
    'B: US 10-Year stochastic comp.','F: EA 10Yr stochastic comp.',...
    'A: US 10-Year deterministic comp.','C: EA 10-Year deterministic comp.',...
    'B: US 10-Year deterministic comp. (Latent)','D: EA 10-Year deterministic comp. (Latent)'};
titles = {'PCs','Global','Macro Local','Long run'};

% lset.style = {'-','--','-'};
% lset.color = {'k','r'};
lset.style = {'-','-'};
lset.color = {'k','r'};
% figure2save = figure('Name',graphsTitle,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
seriesSelection{1} = [1 2 3];
seriesSelection{2} = [4 5];
seriesSelection{3} = [6 7 8];
seriesSelection{4} = [9 10];
options.mdl.n_extra_macro = 2;
matSelection{1} = 10;
matSelection{2} = 10;
matSelection{3} = 15;
innov{1} = {'EC','IRP','ILS'};
% innov{2} = {'ILS','EC','TP'};
% innov{3} = {'EC','\Sigma(PCs)','\Sigma(Gl.)','\Sigma(Loc.)','\Sigma(LR)'};
% innov{4} = {'TP','\Sigma(PCs)','\Sigma(Gl.)','\Sigma(Loc.)','\Sigma(LR)'};
% innov{1} = {'PCs','Gl.','Loc.','LR'};
innov{2} = {'\Delta ILS','\Delta EC','\Delta TP'};
innov{3} = {'\mu_{ILS}','\mu_{EC,Lat}','\mu_{TP,Lat}','\mu_{EC}','\mu_{TP}'};
innov{4} = innov{1};
ylbl{1} ={'ILS'};
ylbl{2} ={'ILS'};
ylbl{3} ={'EC'};
ylbl{4} ={'TP'};
PositionLegend(1,:) = [0.139062872909917 0.507132665077477 0.138125 0.021398002853067];
PositionLegend(2,:) = [0.355937872909917 0.507132665077477 0.11375 0.021398002853067];
PositionLegend(3,:) = [0.507031622909917 0.507132665077477 0.2228125 0.021398002853067];
PositionLegend(4,:) = [0.763437872909917 0.507132665077477 0.12 0.021398002853067];
facecolors= [.95 .95 .95;.80 .80 .8;
    0.60 0.60 0.60;
    0.45 0.45 0.45;];
Country = {'EA','US'};
DecType = {'ILS','ILS','EC','TP'};
nDec = size(DecType,2);
graphsTitle =  ['HistoricalDecompositionILS'];
figure2save = figure('Name',graphsTitle,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
nMat = 1;
nCountries = 1;
for jCountry = 1:nCountries
    for jDecType = 1:nDec
        for jjjjj = 1:nMat
            for jjj=1:1%numel(options.nm.ts)
                for jj = 1:numel(options.mdl.n_extra_macro)
                    for j=1:numel(options.mdl.nsrf_bestRating)
                        %                         subplot1 = subplot(nCountries,nDec,jDecType+(jCountry-1)*nDec,'Parent',figure2save);
                        jjjj = 1;
                        subplot1 = subplot(2,2,3,'Parent',figure2save);
                        modelname = ['International',num2str(models(5)),'Priors',priors_type,'MaxMat',num2str(models(3)),'Lags',num2str(options.mdl.nlunsp)];

                        
                        hold on

                        yyy = all_output.(options.nm.ts{jCountry}).(modelname).analysis.varAnalysis.TP.lev{1, 1}.yieldsHistDetComp(matSelection{jjjjj},:,:);
                        
                        yyy = permute(yyy,[3 2 1]);
                        x = 2005 + (options.mdl.nlunsp(jjjj))/12 : 1/12: 2005 + (options.mdl.nlunsp(jjjj)-1)/12+ size(yyy',2)/12;
                        yyyLat = all_output.(options.nm.ts{jCountry}).latent.analysis.varAnalysis.EC.lev{1, 1}.yieldsHistDetComp(matSelection{jjjjj},:,:);
                        yyyLat = permute(yyyLat,[3 2 1]);
                        yyyLatEC = sum(yyyLat(options.mdl.nlunsp:end,:),3);
                        yyyLat = all_output.(options.nm.ts{jCountry}).latent.analysis.varAnalysis.TP.lev{1, 1}.yieldsHistDetComp(matSelection{jjjjj},:,:);
                        yyyLat = permute(yyyLat,[3 2 1]);
                        yyyLatTP = sum(yyyLat(options.mdl.nlunsp:end,:),3);
                        plot(x',sum(yyyLatEC,2)','LineWidth',3,'LineStyle','-','Color','b')
                        hold on
                        plot(x',sum(yyyLatTP,2)','LineWidth',3,'LineStyle','-','Color','k')
                        hold on
                        plot(x',sum(yyyLatTP+yyyLatEC,2)','LineWidth',3,'LineStyle','-','Color','r')
                        
                        yyyLat = all_output.(options.nm.ts{jCountry}).latent_sub.analysis.varAnalysis.EC.lev{1, 1}.yieldsHistDetComp(matSelection{jjjjj},:,:);
                        yyyLat = permute(yyyLat,[3 2 1]);
                        yyyLatEC = sum(yyyLat(options.mdl.nlunsp:end,:),3);
                        yyyLat = all_output.(options.nm.ts{jCountry}).latent_sub.analysis.varAnalysis.TP.lev{1, 1}.yieldsHistDetComp(matSelection{jjjjj},:,:);
                        yyyLat = permute(yyyLat,[3 2 1]);
                        yyyLatTP = sum(yyyLat(options.mdl.nlunsp:end,:),3);
                        plot(x',[sum(yyyLatEC,2)' NaN(1,size(x,2)-size(yyyLatEC,1))],'LineWidth',3,'LineStyle',':','Color','b')
                        hold on
                        plot(x',[sum(yyyLatTP,2)' NaN(1,size(x,2)-size(yyyLatEC,1))],'LineWidth',3,'LineStyle',':','Color','k')
                        hold on
                        plot(x',[sum(yyyLatTP+yyyLatEC,2)' NaN(1,size(x,2)-size(yyyLatEC,1))],'LineWidth',3,'LineStyle',':','Color','r')



                        title([titlesA{7}],'FontSize',20);
                        set(subplot1,'FontSize',20);
                        xlim([2005+options.mdl.nlunsp(jjjj)/12, 2023+7/12])
%                         plot(x',sum(yyy,2)','LineWidth',4,'LineStyle','-','Color','b')
                        hold on
                        %                             clear yyy jYyy
                        legend(innov{1},'Orientation','horizontal','Location','best', 'FontSize',30)

                        hold off
                        subplot1 = subplot(2,2,1,'Parent',figure2save);
                        
                        hold on
                        
                        yyy = all_output.(options.nm.ts{jCountry}).(modelname).analysis.varAnalysis.EC.lev{1, 1}.yieldsHistDetComp(matSelection{jjjjj},:,:); %yieldsHistDecomp
                        yyy = permute(yyy,[3 2 1]);
                        jYyy = sum(yyy,2);
                        yyy = all_output.(options.nm.ts{jCountry}).(modelname).analysis.varAnalysis.TP.lev{1, 1}.yieldsHistDetComp(matSelection{jjjjj},:,:);
                        
                        yyy = permute(yyy,[3 2 1]);
                        jYyy = [jYyy sum(yyy,2)];
                        yyyDC = jYyy; 
                        yyy = jYyy;
                        x = 2005 + (options.mdl.nlunsp(jjjj))/12 : 1/12: 2005 + (options.mdl.nlunsp(jjjj)-1)/12+ size(yyy',2)/12;
                        
                        plot(x',yyy(:,1)','LineWidth',3,'LineStyle','-','Color','b')
                        hold on
                        plot(x',yyy(:,2)','LineWidth',3,'LineStyle','-','Color','k')
                        hold on
                        plot(x',sum(yyy,2)','LineWidth',3,'LineStyle','-','Color','r')
%                         ContribChart(yyy,x','area',facecolors)
                        hold on

                        title([titlesA{5}],'FontSize',20);
                        set(subplot1,'FontSize',20);
                        xlim([2005+options.mdl.nlunsp(jjjj)/12, 2023+7/12])
                        hold on
                        %                             clear yyy jYyy
                        legend(innov{1},'Orientation','horizontal','Location','best', 'FontSize',30)
                        
                        yyy = all_output.(options.nm.ts{jCountry}).(modelname).analysis.varAnalysis.EC.lev{1, 1}.yieldsHistDecomp(matSelection{jjjjj},:,:); %yieldsHistDecomp
                        yyy = permute(yyy,[3 2 1]);
                        jYyy = sum(yyy,2);
                        yyy = all_output.(options.nm.ts{jCountry}).(modelname).analysis.varAnalysis.TP.lev{1, 1}.yieldsHistDecomp(matSelection{jjjjj},:,:);
                        yyy = permute(yyy,[3 2 1]);
                        jYyy = [jYyy sum(yyy,2)];
                        yyySC = jYyy; 
                        yyy = jYyy;
                         decomposition.(options.nm.ts{jCountry}) = [yyyDC(:,1)+yyySC(:,1) yyyDC(:,2)+yyySC(:,2)]; 

                    
                    end 
                    
                end
%                 plot(x',sum(yyy,2)','LineWidth',4,'LineStyle','-','Color','r')
                legend(innov{1},'Orientation','horizontal','Location','best', 'FontSize',30)
                
            end
        end
        hold off
    end 
end   
for jCountry = 2
    for jDecType = 1:nDec
        for jjjjj = 1:nMat            
            for jjj=1:1%numel(options.nm.ts)
                for jj = 1:numel(options.mdl.n_extra_macro)
                    for j=1:numel(options.mdl.nsrf_bestRating)
                        %                         subplot1 = subplot(nCountries,nDec,jDecType+(jCountry-1)*nDec,'Parent',figure2save);
                        jjjj = 1;
                        subplot1 = subplot(2,2,4,'Parent',figure2save);
                        
                        
                        hold on

                        yyy = all_output.(options.nm.ts{jCountry}).(modelname).analysis.varAnalysis.TP.lev{1, 1}.yieldsHistDetComp(matSelection{jjjjj},:,:);
                        
                        yyy = permute(yyy,[3 2 1]);
                        x = 2005 + (options.mdl.nlunsp(jjjj))/12 : 1/12: 2005 + (options.mdl.nlunsp(jjjj)-1)/12+ size(yyy',2)/12;
                        yyyLat = all_output.(options.nm.ts{jCountry}).latent.analysis.varAnalysis.EC.lev{1, 1}.yieldsHistDetComp(matSelection{jjjjj},:,:);
                        yyyLat = permute(yyyLat,[3 2 1]);
                        yyyLatEC = sum(yyyLat(options.mdl.nlunsp:end,:),3);
                        yyyLat = all_output.(options.nm.ts{jCountry}).latent.analysis.varAnalysis.TP.lev{1, 1}.yieldsHistDetComp(matSelection{jjjjj},:,:);
                        yyyLat = permute(yyyLat,[3 2 1]);
                        yyyLatTP = sum(yyyLat(options.mdl.nlunsp:end,:),3);
                        plot(x',sum(yyyLatEC,2)','LineWidth',3,'LineStyle','-','Color','b')
                        hold on
                        plot(x',sum(yyyLatTP,2)','LineWidth',3,'LineStyle','-','Color','k')
                        hold on
                        plot(x',sum(yyyLatTP+yyyLatEC,2)','LineWidth',3,'LineStyle','-','Color','r')
                                                yyyLat = all_output.(options.nm.ts{jCountry}).latent_sub.analysis.varAnalysis.EC.lev{1, 1}.yieldsHistDetComp(matSelection{jjjjj},:,:);
                        yyyLat = permute(yyyLat,[3 2 1]);
                        yyyLatEC = sum(yyyLat(options.mdl.nlunsp:end,:),3);
                        yyyLat = all_output.(options.nm.ts{jCountry}).latent_sub.analysis.varAnalysis.TP.lev{1, 1}.yieldsHistDetComp(matSelection{jjjjj},:,:);
                        yyyLat = permute(yyyLat,[3 2 1]);
                        yyyLatTP = sum(yyyLat(options.mdl.nlunsp:end,:),3);
                        plot(x',[sum(yyyLatEC,2)' NaN(1,size(x,2)-size(yyyLatEC,1))],'LineWidth',3,'LineStyle',':','Color','b')
                        hold on
                        plot(x',[sum(yyyLatTP,2)' NaN(1,size(x,2)-size(yyyLatEC,1))],'LineWidth',3,'LineStyle',':','Color','k')
                        hold on
                        plot(x',[sum(yyyLatTP+yyyLatEC,2)' NaN(1,size(x,2)-size(yyyLatEC,1))],'LineWidth',3,'LineStyle',':','Color','r')

                        title([titlesA{8}],'FontSize',20);
                        set(subplot1,'FontSize',20);
                        xlim([2005+options.mdl.nlunsp(jjjj)/12, 2023+7/12])
%                         plot(x',sum(yyy,2)','LineWidth',4,'LineStyle','-','Color','b')
                        hold on
                        %                             clear yyy jYyy
                        legend(innov{1},'Orientation','horizontal','Location','best', 'FontSize',30)

                        hold off
                        subplot1 = subplot(2,2,2,'Parent',figure2save);
                        
                        hold on
                        
                        yyy = all_output.(options.nm.ts{jCountry}).(modelname).analysis.varAnalysis.EC.lev{1, 1}.yieldsHistDetComp(matSelection{jjjjj},:,:); %yieldsHistDecomp
                        yyy = permute(yyy,[3 2 1]);
                        jYyy = sum(yyy,2);

                        yyy = all_output.(options.nm.ts{jCountry}).(modelname).analysis.varAnalysis.TP.lev{1, 1}.yieldsHistDetComp(matSelection{jjjjj},:,:);
                        yyy = permute(yyy,[3 2 1]);
                        jYyy = [jYyy sum(yyy,2)];
                        yyyDC = jYyy; 
                        yyy = jYyy;
                        x = 2005 + (options.mdl.nlunsp(jjjj))/12 : 1/12: 2005 + (options.mdl.nlunsp(jjjj)-1)/12+ size(yyy',2)/12;
                        
                        plot(x',yyy(:,1)','LineWidth',3,'LineStyle','-','Color','b')
                        hold on
                        plot(x',yyy(:,2)','LineWidth',3,'LineStyle','-','Color','k')
                        hold on
                        plot(x',sum(yyy,2)','LineWidth',3,'LineStyle','-','Color','r')
%                         ContribChart(yyy,x','area',facecolors)
                        hold on

                        title([titlesA{6}],'FontSize',20);
                        set(subplot1,'FontSize',20);
                        xlim([2005+options.mdl.nlunsp(jjjj)/12, 2023+7/12])
                        hold on
                        legend(innov{1},'Orientation','horizontal','Location','best', 'FontSize',30)

                        
                        yyy = all_output.(options.nm.ts{jCountry}).(modelname).analysis.varAnalysis.EC.lev{1, 1}.yieldsHistDecomp(matSelection{jjjjj},:,:); %yieldsHistDecomp
                        
                        yyy = permute(yyy,[3 2 1]);
                        jYyy = sum(yyy,2);
                        yyy = all_output.(options.nm.ts{jCountry}).(modelname).analysis.varAnalysis.TP.lev{1, 1}.yieldsHistDecomp(matSelection{jjjjj},:,:);
                        
                        yyy = permute(yyy,[3 2 1]);
                        jYyy = [jYyy sum(yyy,2)];
                        yyySC = jYyy;
                        yyy = jYyy;
                        decomposition.(options.nm.ts{jCountry}) = [yyyDC(:,1)+yyySC(:,1) yyyDC(:,2)+yyySC(:,2)]; 

                    
                    end 
                    
                end
%                 plot(x',sum(yyy,2)','LineWidth',4,'LineStyle','-','Color','r')
                legend(innov{1},'Orientation','horizontal','Location','best', 'FontSize',30)
                
            end
        hold off
    end
    end
end
% close all
x = x -1/12;  
year = floor(x');
month = round(12*((x' - floor(x'))+1/12));
T = array2table([ decomposition.EA decomposition.US]);

%T.Properties.VariableNames{2} = 'Month'; 

T.Properties.VariableNames{1} = 'EA EC'; 
T.Properties.VariableNames{2} = 'EA TP'; 
T.Properties.VariableNames{3} = 'US EC'; 
T.Properties.VariableNames{4} = 'US TP';
date = datetime(year,month,1);
T = addvars(T,date,'Before','EA EC');
T.Properties.VariableNames{1} = 'Date'; 
S = summary(T); 
for j = 1:4
    correl(j) = corr(T{2:end,j+1},T{1:end-1,j+1});
end
for j = 1:4
    correl_pre_ukraine(j) = corr(T{2:202,j+1},T{1:202-1,j+1});
end
summary = [min(T{:,2:end}); max(T{:,2:end}); mean(T{:,2:end}); std(T{:,2:end}); correl; ...
    min(T{1:202,2:end}); max(T{1:202,2:end}); mean(T{1:202,2:end}); std(T{1:202,2:end}); 
    correl_pre_ukraine];

summary = array2table(summary);
summary.Properties.VariableNames{1} = 'EA EC'; 
summary.Properties.VariableNames{2} = 'EA TP'; 
summary.Properties.VariableNames{3} = 'US EC'; 
summary.Properties.VariableNames{4} = 'US TP';
rows = {'min';'max';'mean';'std';'autocorr';'min_sub';'max_sub';'mean_sub';'std_sub';'autocorr_sub'}; 
summary = addvars(summary,rows,'Before','EA EC');