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
modelname = ['International',num2str(models(5)),'Priors',priors_type,'MaxMat',num2str(models(3)),'Lags',num2str(options.mdl.nlunsp)];

%% US Expected Component
titlesYear = {'2Y','10Y','30Y'};
titles1 = {'1: ','2: ','3: ','4: '};
 titlesA = {'A: ILS Level','B: Expected component','C: Inflation risk premia' ,'D: Forward risk premia'};
% titlesA = {'A: US 10Yr ILS','B: US 10Yr ILS','C: EC US 10Yr ILS','D: TP US 10Yr ILS'};
titles = {'PCs','Global','Macro Local','Long run'};

% lset.style = {':','--','-'};
% lset.color = {'k','r'};
lset.style = {':','-'};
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
innov{1} = {'\Sigma_{All}','\Sigma_{PCs}','\Sigma_{Gl}','\Sigma_{Loc}','\Sigma_{LR}'};
% innov{2} = {'ILS','EC','TP'};
% innov{3} = {'EC','\Sigma(PCs)','\Sigma(Gl.)','\Sigma(Loc.)','\Sigma(LR)'};
% innov{4} = {'TP','\Sigma(PCs)','\Sigma(Gl.)','\Sigma(Loc.)','\Sigma(LR)'};
% innov{1} = {'PCs','Gl.','Loc.','LR'};
innov{2} = innov{1}; 
innov{3} = innov{1};
innov{4} = innov{1};
ylbl{4} ={'RP'}; 
ylbl{2} ={'ILS'}; 
ylbl{2} ={'EC'}; 
ylbl{3} ={'TP'}; 
PositionLegend(1,:) = [0.139062872909917 0.507132665077477 0.138125 0.021398002853067];
PositionLegend(2,:) = [0.355937872909917 0.507132665077477 0.11375 0.021398002853067];
PositionLegend(3,:) = [0.507031622909917 0.507132665077477 0.2228125 0.021398002853067];
PositionLegend(4,:) = [0.763437872909917 0.507132665077477 0.12 0.021398002853067];
facecolors= [.95 .95 .95;.80 .80 .8;
    0.60 0.60 0.60;
    0.45 0.45 0.45;];

facecolors= [1 1 0;
    0 1 1;
    0 1 0;
    1 0 0;];

% Country = {'EA','US'};
% DecType = {'ILS','ILS','EC','TP'};
DecType = {'ILS','EC','TP'};
nDec = size(DecType,2);
graphsTitle =  ['USHistoricalDecompositionILS'];
figure2save = figure('Name',graphsTitle,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
nMat = 1;
nCountries = 1;
yyy_EA = []; 
yyy_US = []; 
yyy_EA_All1 = []; 
US_all_sh_start = []; 
yyy_EA_All2 = []; 
US_all_sh_end = []; 
delta1 = [37 42 109 115 119 175 178 185 195 199 203]; 
delta2 = [43 49 115 119 124 178 183 192 198 203 212]; 
delta1EA = [37 42 109 116 119 175 178 185 191 199 207]; 
delta2EA = [42 49 116 119 123 178 183 190 199 203 212]; 
delta1   = delta1+(6-options.mdl.nlunsp);
delta2   = delta2+(6-options.mdl.nlunsp);
delta1EA   = delta1EA+(6-options.mdl.nlunsp);
delta2EA   = delta2EA+(6-options.mdl.nlunsp);
for jCountry = 1:nCountries 
    for jDecType = 1:nDec
        for jjjjj = 1:nMat
            for jjj=1:1%numel(options.nm.ts)
                for jj = 1:numel(options.mdl.n_extra_macro)
                    for j=1:numel(options.mdl.nsrf_bestRating)
%                         subplot1 = subplot(nCountries,nDec,jDecType+(jCountry-1)*nDec,'Parent',figure2save);
                        subplot1 = subplot(nDec,1,jDecType+(jCountry-1)*nDec,'Parent',figure2save);
                        for jjjj = 1:numel(options.mdl.nlunsp)
%                             if jDecType == 4
%                                 matSelection{1} = 1;
%                             end
                            hold on
                                yyy = all_output.(options.nm.ts{jCountry}).(modelname).analysis.varAnalysis.(DecType{jDecType}).lev{1, 1}.yieldsHistDecomp(matSelection{jjjjj},:,:);
                                % yyy = all_output.(options.nm.ts{jCountry}).(modelname).analysis.varAnalysis.(DecType{jDecType}).lev{1, 1}.yieldsHistOriginal(matSelection{jjjjj},:,:);
                                % yieldsHistOriginal
                                yyy = permute(yyy,[3 2 1]);
                                jYyy = [];  
                                for jSeriesSelection = 1:size(seriesSelection,2)
                                    jYyy = [jYyy sum(yyy(:,seriesSelection{jSeriesSelection}),2)]; 
                                end   
                            x = 2005 + (options.mdl.nlunsp(jjjj)-1)/12 : 1/12: 2005 + (options.mdl.nlunsp(jjjj)-1)/12+ (size(yyy',2)-1)/12;
%                                 yyy_US1 = [yyy_US x'  sum(jYyy,2) yyy];
                            sum_sh =sum(jYyy,2); 
                            if jDecType == 1
                                usTotalChanges = sum_sh; 
                            end

                           US_all_sh_start = [US_all_sh_start; x(delta1)'  sum_sh(delta1,:) yyy(delta1,:)];
                           US_all_sh_end = [US_all_sh_end; x(delta2)'  sum_sh(delta2,:) yyy(delta2,:)];
                                yyy = jYyy;   
%                                 yyy_US = [yyy_US jYyy];  
%                             end 
%                             yyy = yyy - yyy(1,:);
                           yyy_US = [yyy_US x'  sum(jYyy,2) jYyy]; 
                           
                           plot(x',sum(yyy,2)','LineWidth',2,'LineStyle','-','Color','k')
                            ContribChart(yyy,x','bars',facecolors)
                            hold on
                            title([titlesA{jDecType}],'FontSize',20);
                            set(subplot1,'FontSize',36);
                            xlim([2005+3/12, 2023+7/12])
%                             clear yyy jYyy
                        end
                    end
                end
                

                plot(x',sum(yyy,2)','LineWidth',3,'LineStyle','-','Color','k')

                if jDecType ==3
                    legend(innov{jDecType},'Orientation','horizontal','Location','best', 'FontSize',20)
                end
            end
        end
        hold off 
    end 
end

startPoint = floor(US_all_sh_start(:,1))+((US_all_sh_start(:,1)-floor(US_all_sh_start(:,1)))*12+1)/100; 
endPoint = floor(US_all_sh_end(:,1))+((US_all_sh_end(:,1)-floor(US_all_sh_end(:,1)))*12+1)/100; 

yyy_US_Diff_All = [startPoint ...
    endPoint 10000*(US_all_sh_end(:,2)-US_all_sh_start(:,2)) sum(10000*(US_all_sh_end(:,3:5)-US_all_sh_start(:,3:5)),2) 10000*US_all_sh_end(:,6:end)-10000*US_all_sh_start(:,6:end)]; 
us_decomposition = array2table(yyy_US_Diff_All); 

us_decomposition.Properties.VariableNames{1} = 'begin'; 
us_decomposition.Properties.VariableNames{2} = 'end'; 
us_decomposition.Properties.VariableNames{3} = 'total change'; 
us_decomposition.Properties.VariableNames{4} = 'PCs';
us_decomposition.Properties.VariableNames{5} = 'kilian';  
us_decomposition.Properties.VariableNames{6} = 'oil';  
us_decomposition.Properties.VariableNames{7} = 'cpi';  
us_decomposition.Properties.VariableNames{8} = 'ip';  
us_decomposition.Properties.VariableNames{9} = 'i';  
us_decomposition.Properties.VariableNames{10} = 'pi star';  
us_decomposition.Properties.VariableNames{11} = 'r star'; 

 %  matSelection{1} = 1°;  
 titlesA = {'A: ILS Level','B: Expected component','C: Inflation risk premia' ,'D: Forward risk premia'};
nDec = size(DecType,2);
graphsTitle =  ['EAHistoricalDecompositionILS'];
figure2save = figure('Name',graphsTitle,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
nMat = 1;
nCountries = 1;
for jCountry = 2 
    for jDecType = 1:nDec
        for jjjjj = 1:nMat
            for jjj=1:1%numel(options.nm.ts)
                for jj = 1:numel(options.mdl.n_extra_macro)
                    for j=1:numel(options.mdl.nsrf_bestRating)
%                         subplot1 = subplot(nCountries,nDec,jDecType+(jCountry-1)*nDec,'Parent',figure2save);
                        subplot1 = subplot(nDec,1,jDecType+(jCountry-2)*nDec,'Parent',figure2save);
                        for jjjj = 1:numel(options.mdl.nlunsp)
%                             if jDecType == 4
%                                 matSelection{1} = 1;
%                             end
                            hold on 

                                yyy = all_output.(options.nm.ts{jCountry}).(modelname).analysis.varAnalysis.(DecType{jDecType}).lev{1, 1}.yieldsHistDecomp(matSelection{jjjjj},:,:);
                                % yyy = all_output.(options.nm.ts{jCountry}).(modelname).analysis.varAnalysis.(DecType{jDecType}).lev{1, 1}.yieldsHistOriginal(matSelection{jjjjj},:,:);
                                
                                yyy = permute(yyy,[3 2 1]);
                                jYyy = [];  
                                for jSeriesSelection = 1:size(seriesSelection,2)
                                    jYyy = [jYyy sum(yyy(:,seriesSelection{jSeriesSelection}),2)]; 
                                end  
                              
                                %                             end
                                %                             yyy = yyy - yyy(1,:);
                                x = 2005 + (options.mdl.nlunsp(jjjj)-1)/12 : 1/12: 2005 + (options.mdl.nlunsp(jjjj)-1)/12+ (size(yyy',2)-1)/12;
                                sum_sh =sum(jYyy,2);
                                if jDecType == 1
                                    eaTotalChanges = sum_sh;
                                end
                                yyy_EA_All1 = [yyy_EA_All1; x(delta1EA)'  sum_sh(delta1EA,:) yyy(delta1EA,:)];
                                yyy_EA_All2 = [yyy_EA_All2; x(delta2EA)'  sum_sh(delta2EA,:) yyy(delta2EA,:)];
                                yyy = jYyy;
                                yyy_EA = [yyy_EA x'  sum(jYyy,2) jYyy];
                                plot(x',sum(yyy,2)','LineWidth',3,'LineStyle','-','Color','k')
                                ContribChart(yyy,x','bars',facecolors)
                                hold on
                                title([titlesA{jDecType}],'FontSize',16);
                                set(subplot1,'FontSize',36);
                            xlim([2005+3/12, 2023+7/12])
%                             clear yyy jYyy
                        end
                    end
                end

                plot(x',sum(yyy,2)','LineWidth',3,'LineStyle','-','Color','k')
%                 set(subplot1,'YColor','r');
                if jDecType ==3
%                     legend(innov{jjj},'Orientation','horizontal','Position',PositionLegend(jjj,:), 'FontSize',18)
                    legend(innov{jDecType},'Orientation','horizontal','Location','best', 'FontSize',20)
                end
            end
        end
        hold off 
    end  
end    


startPoint = floor(yyy_EA_All1(:,1))+((yyy_EA_All1(:,1)-floor(yyy_EA_All1(:,1)))*12+1)/100; 
endPoint = floor(yyy_EA_All2(:,1))+((yyy_EA_All2(:,1)-floor(yyy_EA_All2(:,1)))*12+1)/100; 

yyy_EA_Diff_All = [startPoint ...
    endPoint 10000*(yyy_EA_All2(:,2)-yyy_EA_All1(:,2)) sum(10000*(yyy_EA_All2(:,3:5)-yyy_EA_All1(:,3:5)),2) 10000*yyy_EA_All2(:,6:end)-10000*yyy_EA_All1(:,6:end)]; 
ea_decomposition = array2table(yyy_EA_Diff_All); 
ea_decomposition.Properties.VariableNames{1} = 'begin'; 
ea_decomposition.Properties.VariableNames{2} = 'end'; 
ea_decomposition.Properties.VariableNames{3} = 'total change'; 
ea_decomposition.Properties.VariableNames{4} = 'PCs';
ea_decomposition.Properties.VariableNames{5} = 'kilian';  
ea_decomposition.Properties.VariableNames{6} = 'oil';  
ea_decomposition.Properties.VariableNames{7} = 'cpi';  
ea_decomposition.Properties.VariableNames{8} = 'ip';  
ea_decomposition.Properties.VariableNames{9} = 'i';  
ea_decomposition.Properties.VariableNames{10} = 'pi star';  
ea_decomposition.Properties.VariableNames{11} = 'r star'; 
totchanges = array2table([floor(x)'  (x'-floor(x)')*12+1  eaTotalChanges  usTotalChanges]);  
totchanges.Properties.VariableNames{1} = 'year'; 
totchanges.Properties.VariableNames{2} = 'month'; 
totchanges.Properties.VariableNames{3} = 'ea'; 
totchanges.Properties.VariableNames{4} = 'us'; 
return
