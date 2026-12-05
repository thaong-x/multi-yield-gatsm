%% Preliminary analysis
% load dataILS_all_adj
clear 
clc
close all
options.modelname = ['No_Block_Bootstraap_','RPOptimal','PC_',num2str(0)];

options.est.resultsDirectory = [pwd,['/estimation_precovid/',options.modelname]];
load(fullfile([options.est.resultsDirectory],'ea.mat'))
load data_macro 
HCPI = data_macro.EA(:,5);
% HCPI_mom = (HCPI(4:end,:) - HCPI(1:end-3,:))./HCPI(1:end-3,:);
HCPI_mom = (log(HCPI(2:end,:)) - log(HCPI(1:end-1,:)));% take the month on month inflation;

HCPI_mom = HCPI_mom(3:end,:); % lag the inflation to take into account of the lagged inexation

% take BH errors
[t, n] = size(out.data.ylds); 
ils = out.data.ylds; 
pc = out.data.sp; 
bh_shocks = out.BH.err(end-t+1:end,:);  
diff_ils = diff(ils);
for j = 2:10
    fwd(:,j-1) = j*ils(:,j) - (j-1)*ils(:,j-1);
end 
fwd(:,10) = 2*ils(:,10) - ils(:,5); 
diff_fwd = diff(fwd); 
diff_ils_mean = mean(diff(ils),2); 
e_returns_1_month = diff_ils - repmat(HCPI_mom(1:size(diff_ils,1),:),1,size(diff_ils,2)); 
corr_analysis_diff_lag = corr([diff_ils,bh_shocks(1:end-1,:),pc(1:end-1,:)]);
corr_analysis_diff_contemp = corr([diff_ils,bh_shocks(2:end,:),pc(2:end,:)]);
e_returns_1year = nanmean(out.analysis.realizedriskPremia,2); 
corr_analysis_e_returns_1_year = corr([e_returns_1year(1:end-12,:),bh_shocks(1:end-12,:),pc(1:end-12,:)]);
corr_analysis_e_returns_1_month = corr([e_returns_1_month,bh_shocks(2:end,:),pc(2:end,:)]);

%% excess returns analysis
% whichstats = {'tstat','adjrsquare'};
out_er_1_month = fRegExRet(e_returns_1_month,[pc(1:end-1,:),bh_shocks(2:end,:)]);
out_diff_ils = fRegExRet(diff_ils,[pc(1:end-1,:),bh_shocks(2:end,:)]);
out_diff_fwd = fRegExRet(diff_fwd,[pc(1:end-1,:),bh_shocks(2:end,:)]);
%outLag = fRegExRet(e_returns_1_month,[pc(1:end-1,:),bh_shocks(1:end-1,:)]);
figure2save = figure('Name',['Diff-1-month'],'Color',[1 1 1],'Position',get(0,'ScreenSize'));
subplot1 = subplot(3,1,1,'Parent',figure2save);
plot(out_diff_ils.adjRSquared.hp1(:,3),'LineStyle','none','LineWidth',3,'Color','k','Marker','hexagram','Color',[0 0 0],'MarkerSize',10,'Parent',subplot1)
set(subplot1,'FontSize',30,'XTickLabel',...
    {'','2-year','4-year','6-year','8-year','10-year','15-year','30 year'});
hold on
plot(out_diff_ils.adjRSquared.hp1(:,end),'LineStyle','none','LineWidth',3,'Color','k','Marker','diamond','Color',[1 0 0],'MarkerSize',10,'Parent',subplot1) 
set(subplot1,'FontSize',30);
title('Changes in ILS rates');
legend({'Only PC','PC and Oil shocks'},'Location','best',...
        'Orientation','horizontal','FontSize',30,'TextColor','blue')
hold off
subplot2 = subplot(3,1,2,'Parent',figure2save);
plot(out_er_1_month.adjRSquared.hp1(:,3),'LineStyle','none','LineWidth',3,'Color','k','Marker','hexagram','Color',[0 0 0],'MarkerSize',10,'Parent',subplot2)
hold on
plot(out_er_1_month.adjRSquared.hp1(:,end),'LineStyle','none','LineWidth',3,'Color','k','Marker','diamond','Color',[1 0 0],'MarkerSize',10,'Parent',subplot2) 
set(subplot2,'FontSize',30,'XTickLabel',...
    {'','2-year','4-year','6-year','8-year','10-year','15-year','30 year'});
title('Realised excess returns');
legend({'Only PC','PC and Oil shocks'},'Location','best',...
        'Orientation','horizontal','FontSize',30,'TextColor','blue')
hold off
subplot3 = subplot(3,1,3,'Parent',figure2save);
plot(out_diff_fwd.adjRSquared.hp1(:,3),'LineStyle','none','LineWidth',3,'Color','k','Marker','hexagram','Color',[0 0 0],'MarkerSize',10,'Parent',subplot3)
hold on
plot(out_diff_fwd.adjRSquared.hp1(:,end),'LineStyle','none','LineWidth',3,'Color','k','Marker','diamond','Color',[1 0 0],'MarkerSize',10,'Parent',subplot3) 
% set(subplot2,'FontSize',30,'XTickLabel',...
%     {'','2-year','4-year','6-year','8-year','10-year','15-year','30 year'});
title('Realised excess returns');
legend({'Only PC','PC and Oil shocks'},'Location','best',...
        'Orientation','horizontal','FontSize',30,'TextColor','blue')
hold off


