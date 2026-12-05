clear
clc
close all
cd ../
addpath(genpath('directories'))
% options.est.resultsDirectory = [pwd,'/estimation20231106/No_Block_Bootstraap_RPOptimalPC_0'];
options.est.resultsDirectory = [pwd,'/estimation/'];
c{1} = 'US';
c{2} = 'EA';
load([options.est.resultsDirectory,'/',c{1},'.mat'])
US = out; 
load([options.est.resultsDirectory,'/',c{2},'.mat'])
EA = out; 
clear out options 
% get the series needed 

hd.EA.lev.fwd1y1y = squeeze(EA.analysis.varAnalysis.Fw1y.yieldsHistDecomp(2,:,:))'; 
hd.US.lev.fwd1y1y = squeeze(US.analysis.varAnalysis.Fw1y.yieldsHistDecomp(2,:,:))'; 
hd.EA.lev.fwd1y4y = squeeze(EA.analysis.varAnalysis.Fw1y.yieldsHistDecomp(5,:,:))'; 
hd.US.lev.fwd1y4y = squeeze(US.analysis.varAnalysis.Fw1y.yieldsHistDecomp(5,:,:))'; 

hd.EA.lev.fwd5y1y = squeeze(EA.analysis.varAnalysis.Fw5y.yieldsHistDecomp(6,:,:))'; 
hd.US.lev.fwd5y1y = squeeze(US.analysis.varAnalysis.Fw5y.yieldsHistDecomp(6,:,:))'; 
hd.EA.lev.fwd5y5y = squeeze(EA.analysis.varAnalysis.Fw5y.yieldsHistDecomp(10,:,:))'; 
hd.US.lev.fwd5y5y = squeeze(US.analysis.varAnalysis.Fw5y.yieldsHistDecomp(10,:,:))'; 

hd.EA.ec.fwd1y1y = squeeze(EA.analysis.varAnalysis.Fw1yEC.yieldsHistDecomp(2,:,:))'; 
hd.US.ec.fwd1y1y = squeeze(US.analysis.varAnalysis.Fw1yEC.yieldsHistDecomp(2,:,:))'; 
hd.EA.ec.fwd1y4y = squeeze(EA.analysis.varAnalysis.Fw1yEC.yieldsHistDecomp(6,:,:))'; 
hd.US.ec.fwd1y4y = squeeze(US.analysis.varAnalysis.Fw1yEC.yieldsHistDecomp(6,:,:))'; 

hd.EA.ec.fwd5y1y = squeeze(EA.analysis.varAnalysis.Fw5yEC.yieldsHistDecomp(6,:,:))';
hd.US.ec.fwd5y1y = squeeze(US.analysis.varAnalysis.Fw5yEC.yieldsHistDecomp(6,:,:))';
hd.EA.ec.fwd5y5y = squeeze(EA.analysis.varAnalysis.Fw5yEC.yieldsHistDecomp(10,:,:))';
hd.US.ec.fwd5y5y = squeeze(US.analysis.varAnalysis.Fw5yEC.yieldsHistDecomp(10,:,:))';

hd.EA.tp.fwd1y1y = squeeze(EA.analysis.varAnalysis.Fw1yTP.yieldsHistDecomp(2,:,:))'; 
hd.US.tp.fwd1y1y = squeeze(US.analysis.varAnalysis.Fw1yTP.yieldsHistDecomp(2,:,:))'; 
hd.EA.tp.fwd1y4y = squeeze(EA.analysis.varAnalysis.Fw1yTP.yieldsHistDecomp(6,:,:))'; 
hd.US.tp.fwd1y4y = squeeze(US.analysis.varAnalysis.Fw1yTP.yieldsHistDecomp(6,:,:))'; 

hd.EA.tp.fwd5y1y = squeeze(EA.analysis.varAnalysis.Fw5yTP.yieldsHistDecomp(6,:,:))';
hd.US.tp.fwd5y1y = squeeze(US.analysis.varAnalysis.Fw5yTP.yieldsHistDecomp(6,:,:))';
hd.EA.tp.fwd5y5y = squeeze(EA.analysis.varAnalysis.Fw5yTP.yieldsHistDecomp(10,:,:))';
hd.US.tp.fwd5y5y = squeeze(US.analysis.varAnalysis.Fw5yTP.yieldsHistDecomp(10,:,:))';
  

%% historica decompositions, full
nC = 2;         % Countries
nFwd = 4;       % Number of Forward rates/country
nSub = 3;       % Number of Sublplots/Forward rates/country
fwdName = {'fwd1y1y','fwd1y4y','fwd5y1y','fwd5y5y'}; 
subName = {'lev','ec','tp'};
facecolors= [.95 .95 .95;
      .00 1 .0;
    0.00 0.60 0.0;
    1 1 0;
    .80 .8 .0;
    0.0 0.0 1;
    1 .0 .00;
    .0 .0 .0;];
x = EA.data.dates;
innov = {'PCs', 'Supply', 'Demand', 'Speculation', 'Inventory'}; 
% for j = 1:nC
%     for jj = 1:nFwd
%         graphsTitle =  [c{j},fwdName{jj}];
%         figure2save = figure('Name',graphsTitle,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
%         for jjj = 1:nSub
%             subplot1 = subplot(3,1,jjj,'Parent',figure2save);
%             y = hd.(c{j}).(subName{jjj}).(fwdName{jj}); 
%             plot(x',sum(y,2)','LineWidth',2,'LineStyle','-','Color','r')
%             ContribChart([sum(y(:,1:3),2) y(:,4:end)],x','bars',facecolors)
%         end
%     end
% end 
subsample = find((x== (2014))):find((x== (2016))); 
%% Subsamples
for j = 1:nC
    for jj = 1:nFwd
        graphsTitle =  [c{j},fwdName{jj}];
        figure2save = figure('Name',graphsTitle,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
        for jjj = 1:nSub
            subplot1 = subplot(3,1,jjj,'Parent',figure2save);
            y = hd.(c{j}).(subName{jjj}).(fwdName{jj}); 
            yy = y(subsample,:); 
            yy = yy-repmat(y(subsample(1)-1,:),size(yy,1),1); 
            plot(x(subsample)',sum(yy,2)','LineWidth',2,'LineStyle','-','Color','r')
            ContribChart([sum(yy(:,1:3),2) yy(:,4:end)],x(subsample)','bars',facecolors)
        end
        legend(innov,'Orientation','horizontal','Location','best', 'FontSize',18)

    end
end 

return

x = x -1/12;  
year = floor(x');
month = round(12*((x' - floor(x'))+1/12));
T = array2table(100*[quant.EA.EC(:,1) decomposition.EA(:,1) quant.EA.EC(:,2) ...
    quant.EA.TP(:,1) decomposition.EA(:,2) quant.EA.TP(:,2)  ...
    quant.US.EC(:,1) decomposition.US(:,1) quant.US.EC(:,2) ...
    quant.US.TP(:,1) decomposition.US(:,2) quant.US.TP(:,2)]);
%T.Properties.VariableNames{2} = 'Month'; 

T.Properties.VariableNames{1} = 'EA EC 2.5'; 
T.Properties.VariableNames{2} = 'EA EC'; 
T.Properties.VariableNames{3} = 'EA EC 97.5'; 
T.Properties.VariableNames{4} = 'EA TP 2.5'; 
T.Properties.VariableNames{5} = 'EA TP'; 
T.Properties.VariableNames{6} = 'EA TP 97.5'; 
T.Properties.VariableNames{6+1} = 'US EC 2.5'; 
T.Properties.VariableNames{6+2} = 'US EC'; 
T.Properties.VariableNames{6+3} = 'US EC 97.5'; 
T.Properties.VariableNames{6+4} = 'US TP 2.5'; 
T.Properties.VariableNames{6+5} = 'US TP'; 
T.Properties.VariableNames{6+6} = 'US TP 97.5'; 
date = datetime(year,month,1);
T = addvars(T,date,'Before','EA EC 2.5');
T.Properties.VariableNames{1} = 'Date'; 
S = summary(T); 
for j = 1:4
    correl(j) = corr(T{2:end,j+1},T{1:end-1,j+1});
end





