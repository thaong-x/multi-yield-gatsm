clear
close all
clc
cd ../
countries = {'US';'EA'};
nCountries = size(countries,1); 
graphTitles = {' 1-Year';'  1-Year in 1-Year';'  1-Year in 4-Year';'  5-Year in 5-Year'};
decName = {'lev1y';'fwd1y1y';'fwd1y4y';'fwd5y5y'};
nHdMat = size(graphTitles,1); 
decType = {'lev';'EC';'TP'};
nHdType = size(decType,1); 

variables = {'lev','EC','TP';
    'Fw1y','Fw1yEC','Fw1yTP';
    'Fw1y','Fw1yEC','Fw1yTP';
    'Fw5y','Fw5yEC','Fw5yTP'};
maturities = [1;2;5;10];
% horizons = [3 12 24];
jM = [1:numel(maturities)];
shockName = {'Level', 'Slope', 'Curvature','Oil supply','Economic act.','Consumption dem.','Inventory dem.'};

% modelName = '/estimationLenzaPrimiceriStrictPriors';
modelName = '/estimationLenzaPrimiceriStrictPriorsErrorInventory';

% modelName = '/estimationLenzaPrimiceri';
directoryFigures = [pwd,'/figures/',modelName,'/'];
mkdir(directoryFigures)

Shocks{4} =  'Oil supply';
Shocks{5} =  'Economic act.';
Shocks{6} =  'Consumption dem.';
Shocks{7} =  'Inventory dem.';

graphsTitle{1} = 'HP_3M';
graphsTitle{2} = 'HP_12M';

for v1 = 1:nCountries
    load([pwd,modelName,'/',countries{v1},'.mat'])
    inAll{v1} = out;
    for j = 1:nHdMat
        for jj = 1:nHdType
            hd.(countries{v1}).(decName{j}).(decType{jj}) = ...
                inAll{v1}.analysis.varAnalysis.(variables{j,jj}).yieldsHistDecomp;
        end
    end
end 
hd.periods.gfc      = [32:61]; 
hd.periods.oilGlut  = [109:133]; 
hd.periods.covid    = [181:193]; 
hd.periods.ukraine  = [205:224]; 
periods = fieldnames(hd.periods); 
% return
nPeriods = size(periods,1); 
timeline =  out.options.fig.timeline;
% options.fig.timeline = out.options.fig.timeline-1/12;
% nHdMat
% nHdType
facecolors= [.95 .95 .95;
    .00 1 .0;
    0.00 0.60 0.0;
    1 1 0;
    .80 .8 .0;
    0.0 0.0 1;
    1 .0 .00;
    .0 .0 .0;];
innov = {'\Sigma_{PCs}','\Sigma_{q}','\Sigma_{g}','\Sigma_{p}','\Sigma_{i}'};

for jCountry = 1:nCountries
    for jPeriod = 1:nPeriods
        jSubPlot = 1;
        graphsTitle =  [countries{jCountry},periods{jPeriod}];
        % graphsTitle =  ['HistoricalDecompositionILSEA'];
        figure2save = figure('Name',graphsTitle,'Color',[1 1 1],'Position',get(0,'ScreenSize'));

        for jDecMat = 1:nHdMat
            for jHdType = 1:nHdType
                yyy  = ...
                    hd.(countries{jCountry}).(decName{jDecMat}).(decType{jHdType})(maturities(jDecMat),:,:);
                yyy  = permute(yyy,[3,2,1]);
                yyy = yyy(hd.periods.(periods{jPeriod}),:);
                yyy = yyy - repmat(yyy(1,:),size(yyy,1),1);
                yyy = [sum(yyy(:,1:3),2) yyy(:,4:end)];
                subplot1 = subplot(nHdMat,nHdType,jSubPlot,'Parent',figure2save);

                plot(timeline(hd.periods.(periods{jPeriod}))',sum(yyy,2)','LineWidth',2,'LineStyle','-','Color','r')
                ContribChart(yyy,timeline(hd.periods.(periods{jPeriod}))','bars',facecolors)
                if (jDecMat == nHdMat) && (jHdType ==nHdType)
                    legend(innov,'Orientation','horizontal','Location','best','FontSize',25)
                end
                jSubPlot = jSubPlot+1;
            end
        end
    end
end

return
% graphsTitle =  ['HistoricalDecompositionILSUS'];
% % graphsTitle =  ['HistoricalDecompositionILSEA'];
% figure2save = figure('Name',graphsTitle,'Color',[1 1 1],'Position',get(0,'ScreenSize'));



%             for jjj=1:1%numel(options.nm.ts)
%                 for jj = 1:numel(options.mdl.n_extra_macro)
%                     for j=1:numel(options.mdl.nsrf_bestRating)
% %                         subplot1 = subplot(nCountries,nDec,jDecType+(jCountry-1)*nDec,'Parent',figure2save);
%                         subplot1 = subplot(4,3,subplot_nr(jDecType),'Parent',figure2save);
%                         for jjjj = 1:numel(options.mdl.nlunsp)
%                             hold on
%                                 yyy = all_output.(options.nm.ts{jCountry}).(...
%                                     [options.mdl.block_order,'_pc',num2str(options.mdl.nsrf_bestRating(j)...
%                                     ),'_extra_factors',num2str(options.mdl.n_extra_macro(jj)...
%                                     ),'_lags',num2str(options.mdl.nlunsp(jjjj))]).analysis.varAnalysis.(DecType{jDecType}).lev{1, 1}.yieldsHistDecomp(matSelection{jjjjj},:,:);
% 
%                                 yyy = permute(yyy,[3 2 1]);
%                                 jYyy = [];  
%                                 for jSeriesSelection = 1:size(seriesSelection,2)
%                                     jYyy = [jYyy sum(yyy(:,seriesSelection{jSeriesSelection}),2)]; 
%                                 end  
%                             x = 2005 + (options.mdl.nlunsp(jjjj))/12 : 1/12: 2005 + (options.mdl.nlunsp(jjjj)-1)/12+ size(yyy',2)/12;
%                                 yyy = jYyy(timeselection,:);  
%                                 yyy = yyy - yyy(1,:); 
%                             x = x(timeselection);  
%                             plot(x',sum(yyy,2)','LineWidth',2,'LineStyle','-','Color','r')
%                             ContribChart(yyy,x','bars',facecolors)
%                             hold on 
%                             title([titlesA1{jDecType}],'FontSize',20);
%                             set(subplot1,'FontSize',20);
%                             xlim([x(1), x(end)+1/12])
% %                             ylim([-.01 0.003])
% %                             clear yyy jYyy
%                         end
%                     end
%                 end
%                 plot(x',sum(yyy,2)','LineWidth',2,'LineStyle','-','Color','r')
%                 if jDecType ==3
%                     legend(innov{jDecType},'Orientation','horizontal','Location','best','FontSize',25)
%                 end
%             end
%         end
%         hold off 
%     end 
% end     



clearvars -except all_output options

% return

%% US Expected Component
titlesYear = {'2Y','10Y','30Y'};
titles1 = {'1: ','2: ','3: ','4: '};
% titlesA1 = {'A1: US 2Yr ILS oil glut','B1: EC US 2Yr ILS oil glut','C1: TP US 2Yr ILS oil glut'};
% titlesA2 = {'A2: US 2Yr ILS Covid-19','B1: EC US 2Yr ILS Covid-19','C1: TP US 2Yr ILS Covid-19'};
titlesA1 = {'A1: ILS level GFC','B1: EC GFC','C1: IRP GFC','D1: FRP GFC'};
titlesA2 = {'A2: ILS level oil glut','B2: EC oil glut','C2: IRP oil glut','D2: FRP oil glut'};
titlesA3 = {'A3: ILS level Covid-19','B3: EC Covid-19','C3: IRP Covid-19','D3: FRP Covid-19'};
titlesA1 = {'ILS GFC','EC GFC','IRP GFC','FRP GFC'};
titlesA2 = {'ILS oil glut','EC oil glut','IRP oil glut','FRP oil glut'};
titlesA3 = {'ILS Covid-19','EC Covid-19','IRP Covid-19','FRP Covid-19'};
% titlesA = {'A: US 10Yr ILS','B: US 10Yr ILS','C: EC US 10Yr ILS','D: TP US 10Yr ILS'};
titles = {'PCs','Global1','Global2','Macro Local1','Macro Local2','Macro Local3','Long run1','Long run2'};

% lset.style = {':','--','-'};
% lset.color = {'k','r'};
lset.style = {':','-'};
lset.color = {'k','r'};
% figure2save = figure('Name',graphsTitle,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
seriesSelection{1} = [1 2 3];
seriesSelection{2} = [4];
seriesSelection{3} = [5];
seriesSelection{4} = [6];
seriesSelection{5} = [7];
seriesSelection{6} = [8];
seriesSelection{7} = [9];
seriesSelection{8} = [10];
% seriesSelection{2} = [4 5];
% seriesSelection{3} = [6 7 8];
% seriesSelection{4} = [9 10];
options.mdl.n_extra_macro = 2;
matSelection{1} = 10;
matSelection{2} = 10;
matSelection{3} = 15;
innov{1} = {'\Sigma_{All}','\Sigma_{PCs}','\Sigma_{Gl}','\Sigma_{Loc}','\Sigma_{LR}'};
innov{1} = {'\Sigma_{All}','\Sigma_{PCs}','\Deltap^{o}','g^{w}','\pi','g','i','\pi^{*}','r^{*}'};


innov{2} = innov{1}; 
innov{3} = innov{1};
innov{4} = innov{1};
ylbl{1} ={'RP'}; 
ylbl{2} ={'ILS'}; 
ylbl{2} ={'EC'}; 
ylbl{3} ={'TP'}; 
PositionLegend(1,:) = [0.139062872909917 0.507132665077477 0.138125 0.021398002853067];
PositionLegend(2,:) = [0.355937872909917 0.507132665077477 0.11375 0.021398002853067];
PositionLegend(3,:) = [0.507031622909917 0.507132665077477 0.2228125 0.021398002853067];
PositionLegend(4,:) = [0.763437872909917 0.507132665077477 0.12 0.021398002853067];
% facecolors= [.95 .95 .95;.80 .80 .8;
%     0.60 0.60 0.60;
%     0.45 0.45 0.45;];
facecolors= [.95 .95 .95;
      .00 1 .0;
    0.00 0.60 0.0;
    1 1 0;
    .80 .8 .0;
    0.0 0.0 1;
    1 .0 .00;
    .0 .0 .0;];
% DecType = {'ILS','ILS','EC','TP'};
DecType = {'ILS','EC','TP','FWTP'};
nDec = size(DecType,2);
graphsTitle =  ['HistoricalDecompositionILSUS'];
% graphsTitle =  ['HistoricalDecompositionILSEA'];
figure2save = figure('Name',graphsTitle,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
nMat = 1;
Country = 1;

 timeselection = [26:50]; 
subplot_nr = [1 4 7 10];
for jCountry = Country 
    for jDecType = 1:nDec 
        for jjjjj = 1:nMat
            for jjj=1:1%numel(options.nm.ts)
                for jj = 1:numel(options.mdl.n_extra_macro)
                    for j=1:numel(options.mdl.nsrf_bestRating)
%                         subplot1 = subplot(nCountries,nDec,jDecType+(jCountry-1)*nDec,'Parent',figure2save);
                        subplot1 = subplot(4,3,subplot_nr(jDecType),'Parent',figure2save);
                        for jjjj = 1:numel(options.mdl.nlunsp)
                            hold on
                                yyy = all_output.(options.nm.ts{jCountry}).(...
                                    [options.mdl.block_order,'_pc',num2str(options.mdl.nsrf_bestRating(j)...
                                    ),'_extra_factors',num2str(options.mdl.n_extra_macro(jj)...
                                    ),'_lags',num2str(options.mdl.nlunsp(jjjj))]).analysis.varAnalysis.(DecType{jDecType}).lev{1, 1}.yieldsHistDecomp(matSelection{jjjjj},:,:);
                                
                                yyy = permute(yyy,[3 2 1]);
                                jYyy = [];  
                                for jSeriesSelection = 1:size(seriesSelection,2)
                                    jYyy = [jYyy sum(yyy(:,seriesSelection{jSeriesSelection}),2)]; 
                                end  
                            x = 2005 + (options.mdl.nlunsp(jjjj))/12 : 1/12: 2005 + (options.mdl.nlunsp(jjjj)-1)/12+ size(yyy',2)/12;
                                yyy = jYyy(timeselection,:);  
                                yyy = yyy - yyy(1,:); 
                            x = x(timeselection);  
                            plot(x',sum(yyy,2)','LineWidth',2,'LineStyle','-','Color','r')
                            ContribChart(yyy,x','bars',facecolors)
                            hold on 
                            title([titlesA1{jDecType}],'FontSize',20);
                            set(subplot1,'FontSize',20);
                            xlim([x(1), x(end)+1/12])
%                             ylim([-.01 0.003])
%                             clear yyy jYyy
                        end
                    end
                end
                plot(x',sum(yyy,2)','LineWidth',2,'LineStyle','-','Color','r')
                if jDecType ==3
                    legend(innov{jDecType},'Orientation','horizontal','Location','best','FontSize',25)
                end
            end
        end
        hold off 
    end 
end     

 
timeselection = [109:129]; 
 subplot_nr = [2 5 8 11];
for jCountry = Country 
    for jDecType = 1:nDec
        for jjjjj = 1:nMat
            for jjj=1:1%numel(options.nm.ts)
                for jj = 1:numel(options.mdl.n_extra_macro)
                    for j=1:numel(options.mdl.nsrf_bestRating)
%                         subplot1 = subplot(nCountries,nDec,jDecType+(jCountry-1)*nDec,'Parent',figure2save);
                        subplot1 = subplot(4,3,subplot_nr(jDecType),'Parent',figure2save);
                        for jjjj = 1:numel(options.mdl.nlunsp)
                            hold on
                                yyy = all_output.(options.nm.ts{jCountry}).(...
                                    [options.mdl.block_order,'_pc',num2str(options.mdl.nsrf_bestRating(j)...
                                    ),'_extra_factors',num2str(options.mdl.n_extra_macro(jj)...
                                    ),'_lags',num2str(options.mdl.nlunsp(jjjj))]).analysis.varAnalysis.(DecType{jDecType}).lev{1, 1}.yieldsHistDecomp(matSelection{jjjjj},:,:);
                                 
                                yyy = permute(yyy,[3 2 1]);
                                jYyy = [];  
                                for jSeriesSelection = 1:size(seriesSelection,2)
                                    jYyy = [jYyy sum(yyy(:,seriesSelection{jSeriesSelection}),2)]; 
                                end  
                            x = 2005 + (options.mdl.nlunsp(jjjj))/12 : 1/12: 2005 + (options.mdl.nlunsp(jjjj)-1)/12+ size(yyy',2)/12;
                                yyy = jYyy(timeselection,:);  
                                yyy = yyy - yyy(1,:); 
                            x = x(timeselection);   
                            plot(x',sum(yyy,2)','LineWidth',2,'LineStyle','-','Color','r')
                            ContribChart(yyy,x','bars',facecolors)
                            hold on
                            title([titlesA2{jDecType}],'FontSize',20);
                            set(subplot1,'FontSize',20);
                            xlim([x(1), x(end)+1/12])
%                             ylim([-0.01, .01]) 
%                             clear yyy jYyy
                        end
                    end 
                end
                plot(x',sum(yyy,2)','LineWidth',2,'LineStyle','-','Color','r')
                if jDecType ==3
                    legend(innov{jDecType},'Orientation','horizontal','Location','best','FontSize',25)
                end
            end
        end
        hold off 
    end 
end     

timeselection = [177:202]; 
 subplot_nr = [3 6 9 12];
for jCountry = Country 
    for jDecType = 1:nDec
        for jjjjj = 1:nMat
            for jjj=1:1%numel(options.nm.ts)
                for jj = 1:numel(options.mdl.n_extra_macro)
                    for j=1:numel(options.mdl.nsrf_bestRating)
%                         subplot1 = subplot(nCountries,nDec,jDecType+(jCountry-1)*nDec,'Parent',figure2save);
                        subplot1 = subplot(4,3,subplot_nr(jDecType),'Parent',figure2save);
                        for jjjj = 1:numel(options.mdl.nlunsp)
                            hold on
                                yyy = all_output.(options.nm.ts{jCountry}).(...
                                    [options.mdl.block_order,'_pc',num2str(options.mdl.nsrf_bestRating(j)...
                                    ),'_extra_factors',num2str(options.mdl.n_extra_macro(jj)...
                                    ),'_lags',num2str(options.mdl.nlunsp(jjjj))]).analysis.varAnalysis.(DecType{jDecType}).lev{1, 1}.yieldsHistDecomp(matSelection{jjjjj},:,:);
                                
                                yyy = permute(yyy,[3 2 1]);
                                jYyy = [];  
                                for jSeriesSelection = 1:size(seriesSelection,2)
                                    jYyy = [jYyy sum(yyy(:,seriesSelection{jSeriesSelection}),2)]; 
                                end 
                            x = 2005 + (options.mdl.nlunsp(jjjj))/12 : 1/12: 2005 + (options.mdl.nlunsp(jjjj)-1)/12+ size(yyy',2)/12;
                                yyy = jYyy(timeselection,:);  
                                yyy = yyy - yyy(1,:);  
                            x = x(timeselection);   
                            plot(x',sum(yyy,2)','LineWidth',2,'LineStyle','-','Color','r')
                            ContribChart(yyy,x','bars',facecolors)
                            hold on
                            title([titlesA3{jDecType}],'FontSize',20);
                            set(subplot1,'FontSize',20); 
                            xlim([x(1), x(end)+1/12])
%                             ylim([-0.01, .01])
%                             clear yyy jYyy
                        end 
                    end
                end
                plot(x',sum(yyy,2)','LineWidth',2,'LineStyle','-','Color','r')
                if jDecType ==3
                    legend(innov{jDecType},'Orientation','horizontal','Location','best','FontSize',25)
                end
            end
        end
        hold off 
    end 
end     
return
% titlesA1 = {'A1: EA 2Yr ILS oil glut','B1: EC EA 2Yr ILS oil glut','C1: TP EA 2Yr ILS oil glut'};
% titlesA2 = {'A2: EA 2Yr ILS Covid-19','B1: EC EA 2Yr ILS Covid-19','C1: TP EA 2Yr ILS Covid-19'};
 
   
nDec = size(DecType,2);
graphsTitle =  ['HistoricalDecompositionILSEA'];
figure2save = figure('Name',graphsTitle,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
nMat = 1;
timeselection = [111:129];
 subplot_nr = [1 3 5 7];
for jCountry = 2 
    for jDecType = 1:nDec
        for jjjjj = 1:nMat
            for jjj=1:1%numel(options.nm.ts)
                for jj = 1:numel(options.mdl.n_extra_macro)
                    for j=1:numel(options.mdl.nsrf_bestRating)
%                         subplot1 = subplot(nCountries,nDec,jDecType+(jCountry-1)*nDec,'Parent',figure2save);
                        subplot1 = subplot(4,2,subplot_nr(jDecType),'Parent',figure2save);
                        for jjjj = 1:numel(options.mdl.nlunsp)

                            hold on

                                yyy = all_output.(options.nm.ts{jCountry}).(...
                                    [options.mdl.block_order,'_pc',num2str(options.mdl.nsrf_bestRating(j)...
                                    ),'_extra_factors',num2str(options.mdl.n_extra_macro(jj)...
                                    ),'_lags',num2str(options.mdl.nlunsp(jjjj))]).analysis.varAnalysis.(DecType{jDecType}).lev{1, 1}.yieldsHistDecomp(matSelection{jjjjj},:,:);
                                
                                yyy = permute(yyy,[3 2 1]);
                                jYyy = [];  
                                for jSeriesSelection = 1:size(seriesSelection,2)
                                    jYyy = [jYyy sum(yyy(:,seriesSelection{jSeriesSelection}),2)]; 
                                end
                            x = 2005 + (options.mdl.nlunsp(jjjj))/12 : 1/12: 2005 + (options.mdl.nlunsp(jjjj)-1)/12+ size(yyy',2)/12;
                                yyy = jYyy(timeselection,:);  
                                yyy = yyy - yyy(1,:);
                            x = x(timeselection);                              plot(x',sum(yyy,2)','LineWidth',2,'LineStyle','-','Color','r')
                            ContribChart(yyy,x','bars',facecolors)
                            hold on
                            title([titlesA1{jDecType}],'FontSize',20);
                            set(subplot1,'FontSize',20);
                            xlim([x(1), x(end)+1/12])
%                              ylim([-.01 0.002])
%                             clear yyy jYyy
                        end
                    end
                end

                plot(x',sum(yyy,2)','LineWidth',2,'LineStyle','-','Color','r')
%                 set(subplot1,'YColor','r');
                if jDecType ==3
%                     legend(innov{jjj},'Orientation','horizontal','Position',PositionLegend(jjj,:),'FontSize',25)
                    legend(innov{jDecType},'Orientation','horizontal','Location','best','FontSize',25)
                end
            end
        end
        hold off 
    end 
end    

nMat = 1;
nCountries = 1;
timeselection = [177:202]; 
 subplot_nr = [2 4 6 8];
for jCountry = 2 
    for jDecType = 1:nDec
        for jjjjj = 1:nMat
            for jjj=1:1%numel(options.nm.ts)
                for jj = 1:numel(options.mdl.n_extra_macro)
                    for j=1:numel(options.mdl.nsrf_bestRating)
%                         subplot1 = subplot(nCountries,nDec,jDecType+(jCountry-1)*nDec,'Parent',figure2save);
                        subplot1 = subplot(4,2,subplot_nr(jDecType),'Parent',figure2save);
                        for jjjj = 1:numel(options.mdl.nlunsp)

                            hold on

                                yyy = all_output.(options.nm.ts{jCountry}).(...
                                    [options.mdl.block_order,'_pc',num2str(options.mdl.nsrf_bestRating(j)...
                                    ),'_extra_factors',num2str(options.mdl.n_extra_macro(jj)...
                                    ),'_lags',num2str(options.mdl.nlunsp(jjjj))]).analysis.varAnalysis.(DecType{jDecType}).lev{1, 1}.yieldsHistDecomp(matSelection{jjjjj},:,:);
                                
                                yyy = permute(yyy,[3 2 1]);
                                jYyy = [];  
                                for jSeriesSelection = 1:size(seriesSelection,2)
                                    jYyy = [jYyy sum(yyy(:,seriesSelection{jSeriesSelection}),2)]; 
                                end
                            x = 2005 + (options.mdl.nlunsp(jjjj))/12 : 1/12: 2005 + (options.mdl.nlunsp(jjjj)-1)/12+ size(yyy',2)/12;
                                yyy = jYyy(timeselection,:);  
                                yyy = yyy - yyy(1,:);
                            x = x(timeselection);                              plot(x',sum(yyy,2)','LineWidth',2,'LineStyle','-','Color','r')
                            ContribChart(yyy,x','bars',facecolors)
                            hold on
                            title([titlesA2{jDecType}],'FontSize',20);
                            set(subplot1,'FontSize',20);
                            xlim([x(1), x(end)+1/12])
%                              ylim([-.005 0.02])
%                             clear yyy jYyy
                        end
                    end
                end

                plot(x',sum(yyy,2)','LineWidth',2,'LineStyle','-','Color','r')
%                 set(subplot1,'YColor','r');
                if jDecType ==3
%                     legend(innov{jjj},'Orientation','horizontal','Position',PositionLegend(jjj,:),'FontSize',25)
                    legend(innov{jDecType},'Orientation','horizontal','Location','best','FontSize',25)
                end
            end
        end
        hold off 
    end 
end   

return
