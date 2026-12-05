%% Data analysys
clear
close all
clc

tempData    = load([pwd,'/data/','dataFile.mat']);
countries = fieldnames(tempData.countries);
selectedCountries = [1,2,4,5,6,7,10,11,12,14,15,16,17,18,19];
for j=1:numel(selectedCountries) 
    countriesNew{j,1} = countries{selectedCountries(j),1}; 
end
countries = countriesNew;

clear countriesNew selectedCountries
dataDirectory =  [pwd,'/estimation/FullSample/OT_STO_3YCF0/'];
load commodities 
commodities = log(commodities); 
    
for cc = 1:size(countries,1)
    load([dataDirectory,countries{cc,1},'.mat']);
    [t,c] = hpfilter(log(mean(out.data.oil.price,2)),14400);
    
    %The Review of Economics and Statistics > List of Issues > Volume 100 , No. 5 > Why You Should Never Use the Hodrick-Prescott Filter
    meanprice =log(mean(out.data.oil.price,2));
    hamiltonFilter = regstats(meanprice(13:end,:),meanprice(5:end-8,:));
    h = 12;
    p = 6; 
    [data.comm.trends] = diff(movavg(log(commodities),'linear',12));
    [data.comm.news] = diff(log(commodities)) - data.comm.trends;
    hamiltonFilterComm1 = regstats(commodities(1+h:end,4),commodities(1+(h-p):end-p,4));
    hamiltonFilterComm2 = regstats(commodities(1+h:end,5),commodities(1+(h-p):end-p,5));
    hamiltonFilterComm3 = regstats(commodities(1+h:end,4),commodities(1+(h-p):end-p,4));
%     commodities = log(commodities);
%     hamiltonFilterComm1 = regstats((commodities(1+h:end,4)),(commodities(5:end-(h-4),4)));
%     hamiltonFilterComm2 = regstats(commodities(1+h:end,2),commodities(5:end-(h-4),2));
%     hamiltonFilterComm3 = regstats(commodities(1+h:end,3),commodities(5:end-(h-4),3));
    indicator = size(data.comm.trends,1) -  size(out.data.sp,1);
    [data.comm.trends] =data.comm.trends(indicator+1:end,:);
    [data.comm.news] = data.comm.news(indicator+1:end,:);
    indicator = size(hamiltonFilterComm1.yhat,1) -  size(out.data.sp,1);
    hamiltonFilterComm1.yhat = hamiltonFilterComm1.yhat(indicator+1:end,:);
    hamiltonFilterComm2.yhat = hamiltonFilterComm2.yhat(indicator+1:end,:);
    hamiltonFilterComm3.yhat = hamiltonFilterComm3.yhat(indicator+1:end,:);
    hamiltonFilterComm1.r = hamiltonFilterComm1.r(indicator+1:end,:);
    hamiltonFilterComm2.r = hamiltonFilterComm2.r(indicator+1:end,:);
    hamiltonFilterComm3.r = hamiltonFilterComm3.r(indicator+1:end,:);
    

    [data.oil.trends] = diff(movavg(log(out.data.oil.price),'linear',12));
    [data.oil.news] = diff(log(out.data.oil.price)) - data.oil.trends;
    indicator = size(data.oil.trends,1) -  size(out.data.sp,1); 
    if indicator == 0
        data.oil.trends = data.oil.trends(indicator+1:end,:);
        data.oil.news   = data.oil.news(indicator+1:end,:);
    elseif indicator < 0
        data.oil.trends = [0*data.oil.trends(1,:); data.oil.trends];
        data.oil.news   = [0*data.oil.news(1,:); data.oil.news];
    else
        data.oil.trends = data.oil.trends(indicator+1:end,:);
        data.oil.news   = data.oil.news(indicator+1:end,:);
    end
    %     out.analysis.realizedriskPremia
    %     out.analysis.yields_data.lev{1,1};
    %     out.data.sp
    [reg.dataUsed.(countries{cc,1})]        = fRegExRet(out.analysis.realizedriskPremia,[out.data.sp out.data.unsp]);
    [reg.HP.(countries{cc,1})]              = fRegExRet(out.analysis.realizedriskPremia,[out.data.sp c t]);
    [reg.hamiltonFilter.(countries{cc,1})]  =  fRegExRet(out.analysis.realizedriskPremia(13:end,:,:),[out.data.sp(13:end,:) hamiltonFilter.r hamiltonFilter.yhat]);
    [reg.m12.varMean.(countries{cc,1})]     = fRegExRet(out.analysis.realizedriskPremia(13:end,:,:),[out.data.sp(13:end,:,:) mean(data.oil.trends(13:end,:,:),2) mean(data.oil.news(13:end,:,:),2)]);
    
    [reg.m12.var1.(countries{cc,1})]        = fRegExRet(out.analysis.realizedriskPremia,[out.data.sp data.oil.trends(:,1) data.oil.news(:,1)]);
    [reg.m12.var2.(countries{cc,1})]        = fRegExRet(out.analysis.realizedriskPremia,[out.data.sp data.oil.trends(:,1) data.oil.news(:,1)]);
    [reg.m12.var3.(countries{cc,1})]        = fRegExRet(out.analysis.realizedriskPremia,[out.data.sp data.oil.trends(:,1) data.oil.news(:,1)]);
    [reg.m12.var4.(countries{cc,1})]        = fRegExRet(out.analysis.realizedriskPremia,[out.data.sp data.oil.trends(:,1) data.oil.news(:,1)]);
    [reg.m12.var5.(countries{cc,1})]        = fRegExRet(out.analysis.realizedriskPremia,[out.data.sp data.oil.trends(:,1) data.oil.news(:,1)]);
    [reg.m12.var6.(countries{cc,1})]        = fRegExRet(out.analysis.realizedriskPremia,[out.data.sp data.oil.trends(:,1) data.oil.news(:,1)]);
    
        
    [reg.commidities.(countries{cc,1}).all]         = fRegExRet(out.analysis.realizedriskPremia,[out.data.sp data.comm.trends(:,1) data.comm.news(:,1)]);
    [reg.commidities.(countries{cc,1}).energy]      = fRegExRet(out.analysis.realizedriskPremia,[out.data.sp data.comm.trends(:,2) data.comm.news(:,2)]);
    [reg.commidities.(countries{cc,1}).nonenergy]   = fRegExRet(out.analysis.realizedriskPremia,[out.data.sp data.comm.trends(:,3) data.comm.news(:,3)]);
    [reg.commidities.(countries{cc,1}).hamiltonFilter1]       =  fRegExRet(out.analysis.realizedriskPremia,[out.data.sp hamiltonFilterComm1.r hamiltonFilterComm1.yhat]);
    [reg.commidities.(countries{cc,1}).hamiltonFilter2]    =  fRegExRet(out.analysis.realizedriskPremia,[out.data.sp hamiltonFilterComm2.r hamiltonFilterComm2.yhat]);
    [reg.commidities.(countries{cc,1}).hamiltonFilter3] =  fRegExRet(out.analysis.realizedriskPremia,[out.data.sp hamiltonFilterComm3.r hamiltonFilterComm3.yhat]);
    
%     [reg.commidities.(countries{cc,1}).both]                    = fRegExRet(out.analysis.realizedriskPremia,[out.data.sp data.comm.trends(:,3) data.comm.trends(:,2)]);
%     [reg.commidities.(countries{cc,1}).hamiltonFilterBoth]      =  fRegExRet(out.analysis.realizedriskPremia,[out.data.sp hamiltonFilterComm3.r hamiltonFilterComm2.r]);

    
    figureName  = countries{cc,1};
    figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
    subplot(2,2,1)
    plot(reg.dataUsed.(countries{cc,1}).adjRSquared.hp5(:,3:end))
    title([' HP one year: dataUsed'])
    subplot(2,2,2)
    plot(reg.dataUsed.(countries{cc,1}).adjRSquared.hp9(:,3:end))
    title([' HP two years: dataUsed'])
    subplot(2,2,3)
    plot(reg.commidities.(countries{cc,1}).hamiltonFilter1.adjRSquared.hp5(:,3:end))
    title([' HP one year: Hamilton Filter'])
    subplot(2,2,4)
    plot(reg.commidities.(countries{cc,1}).hamiltonFilter1.adjRSquared.hp9(:,3:end))
    title([' HP two years: Hamilton Filter'])
%     subplot(4,2,5)
%     plot(reg.m12.varMean.(countries{cc,1}).adjRSquared.hp5(:,3:end))
%     title([' HP one year: Averages News-Trends'])
%     subplot(4,2,6)
%     plot(reg.m12.varMean.(countries{cc,1}).adjRSquared.hp9(:,3:end))
%     title([' HP two years: Averages  News-Trends'])
%     subplot(4,2,7)
%     plot(reg.hamiltonFilter.(countries{cc,1}).adjRSquared.hp5(:,3:end))
%     title([' HP one year: hamiltonFilter'])
%     subplot(4,2,8)
%     plot(reg.hamiltonFilter.(countries{cc,1}).adjRSquared.hp9(:,3:end))
%     title([' HP two years: hamiltonFilter'])
    
        % Loadings on the latent factors ------------------------------------------
%     figureName  = countries{cc,1};
%     figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
%     subplot(3,3,1)
%     plot(reg.commidities.(countries{cc,1}).all.adjRSquared.hp5(:,3:end))
%     title([' HP one year: News-Trends'])
%     subplot(3,3,2)
%     plot(reg.commidities.(countries{cc,1}).energy.adjRSquared.hp5(:,3:end))
%     title([' HP one year: News-Trends'])
%     subplot(3,3,3)
%     plot(reg.commidities.(countries{cc,1}).nonenergy.adjRSquared.hp5(:,3:end))
%     title([' HP one year: News-Trends'])
% 
%     subplot(3,3,4)
%     plot(reg.commidities.(countries{cc,1}).hamiltonFilterAll.adjRSquared.hp5(:,3:end))
%     title([' HP one year: Hamilton'])
%     subplot(3,3,5)
%     plot(reg.commidities.(countries{cc,1}).hamiltonFilterEnergy.adjRSquared.hp5(:,3:end))
%     title([' HP one year: Hamilton'])
%     subplot(3,3,6)
%     plot(reg.commidities.(countries{cc,1}).hamiltonFilterNonEnergy.adjRSquared.hp5(:,3:end))
%     title([' HP one year: Hamilton'])
%     
%     subplot(3,3,7)
%     plot(reg.commidities.(countries{cc,1}).hamiltonFilterAll.adjRSquared.hp5(:,3:end))
%     title([' HP one year: Hamilton'])
%     subplot(3,3,8)
%     plot(reg.commidities.(countries{cc,1}).hamiltonFilterBoth.adjRSquared.hp5(:,3:end))
%     title([' HP one year: Hamilton both'])
%     subplot(3,3,9)
%     plot(reg.commidities.(countries{cc,1}).both.adjRSquared.hp5(:,3:end))
%     title([' HP one year: both'])


    

end

figureName  = 'Changes in Adjusted R-Squared: Real commidity prices';
figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
HoldingPeriods = [1 3 6 9 12 15 18 21 24]; 
for hp = 1:9
    subplot(3,3,hp)
    
    for cc = 1:size(countries,1)
        plot(reg.commidities.(countries{cc,1}).hamiltonFilter1.adjRSquared.(['hp',(num2str((hp)))])(:,5)-reg.commidities.(countries{cc,1}).hamiltonFilter1.adjRSquared.(['hp',(num2str((hp)))])(:,3))
        hold on
    end
    hold off
    title(['Holding Period: ',num2str(HoldingPeriods(hp)),'-m'])
end

figureName  = 'Changes in Adjusted R-Squared: Commidity prices';
figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
HoldingPeriods = [1 3 6 9 12 15 18 21 24];
for hp = 1:9
    subplot(3,3,hp)
    
    for cc = 1:size(countries,1)
        plot(reg.commidities.(countries{cc,1}).hamiltonFilter2.adjRSquared.(['hp',(num2str((hp)))])(:,5)-reg.commidities.(countries{cc,1}).hamiltonFilter2.adjRSquared.(['hp',(num2str((hp)))])(:,3),'MarkerSize',30,'Marker','.',...
            'LineStyle','none')
        hold on
    end
    ylim([-0.02 0.15])    
    xlim([0.5 11.5])
    xticks([1 2 3 4 5 6 7 8 9 10 11])
    xticklabels({'3 M','6 M','12 M','24 M','36 M','48 M','60 M','84 M','96 M','108 M','120 M'})
    hold off
    
    title(['Holding Period: ',num2str(HoldingPeriods(hp)),' months'],'FontSize',15)
    if hp ==9
        legend(countries,'Position',[0.320078125000001 0.0312325385861359 0.3440625 0.0402985074626866],...
            'Orientation','horizontal',...
            'FontSize',20)
    end
end

figureName  = 'Changes in Adjusted R-Squared: Data used';
figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
HoldingPeriods = [1 3 6 9 12 15 18 21 24]; 
for hp = 1:9
    subplot(3,3,hp)
    
    for cc = 1:size(countries,1)
        plot(reg.dataUsed.(countries{cc,1}).adjRSquared.(['hp',(num2str((hp)))])(:,5)-reg.dataUsed.(countries{cc,1}).adjRSquared.(['hp',(num2str((hp)))])(:,3),'MarkerSize',30,'Marker','.',...
            'LineStyle','none')
        hold on
    end
    ylim([-0.02 0.15])
    xlim([0.5 11.5])
    xticks([1 2 3 4 5 6 7 8 9 10 11])
    xticklabels({'3 M','6 M','12 M','24 M','36 M','48 M','60 M','84 M','96 M','108 M','120 M'})

    hold off
    title(['Holding Period: ',num2str(HoldingPeriods(hp)),' months'],'FontSize',15)
    
    
    if hp ==9
        legend(countries,'Position',[0.320078125000001 0.0312325385861359 0.3440625 0.0402985074626866],...
            'Orientation','horizontal',...
            'FontSize',20)
    end
end

return
figureName  = 'Changes in Adjusted R-Squared: One variable at the time';
figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
hp = 3;
for cc = 1:size(countries,1)
    subplot(2,3,cc)
    for j = 1:size(macroNames,1)
        plot((reg.single.(countries{cc,1}).(macroNames{j,1}).adjRSquared.(['hp',(num2str((hp)))])(:,4))-...
            (reg.single.(countries{cc,1}).(macroNames{j,1}).adjRSquared.(['hp',(num2str((hp)))])(:,3)),'MarkerSize',30,'Marker','.',...
            'LineStyle','none')
        xlabel('Maturity');
        xlim([3.5 6.5])
        xticks([4 5 6])
        xticklabels({'3 Years','5 Years','10 Years'})
        title([countries{cc,1}])
        hold on
    end
    if cc == size(countries,1)
        legend(macroNames,'Position',[0.320078125000001 0.0312325385861359 0.3440625 0.0402985074626866],...
            'Orientation','horizontal',...
            'FontSize',14)
    end
end


figureName  = 'Changes in Adjusted R-Squared: One variable at the time';
figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
hp = 3;
for cc = 1:size(countries,1)
    subplot(2,3,cc)
    for j = size(macroNames,1)
        plot((reg.full.(countries{cc,1}).(macroNames{j,1}).adjRSquared.(['hp',(num2str((hp)))])(:,end))-...
            (reg.full.(countries{cc,1}).(macroNames{j,1}).adjRSquared.(['hp',(num2str((hp)))])(:,3)),'MarkerSize',30,'Marker','.',...
            'LineStyle','none')
        xlabel('Maturity');
        xlim([3.5 6.5])
        xticks([4 5 6])
        xticklabels({'3 Years','5 Years','10 Years'})
        title([countries{cc,1}])
        hold on
    end
    if cc == size(countries,1)
        legend(countries,'Position',[0.320078125000001 0.0312325385861359 0.3440625 0.0402985074626866],...
            'Orientation','horizontal',...
            'FontSize',20)
    end
    %     if cc == size(countries,1)
%         legend(macroNames,'Position',[0.320078125000001 0.0312325385861359 0.3440625 0.0402985074626866],...
%             'Orientation','horizontal',...
%             'FontSize',14)
%     end
end



% jdata = load([options.dataDirectory,'oil']);
% jdata.oil = jdata.oil(25:end,:);
% [data.oil.('raw')] = jdata.oil;
% clear jdata
% [data.oil.('monthRet')] = diff(log(data.oil.('raw')));
% [data.oil.('movAvg3m')] = movavg(diff(log(data.oil.('raw'))),'linear',3);
% [data.oil.('movAvg6m')] = movavg(diff(log(data.oil.('raw'))),'linear',6);
% [data.oil.('movAvg12m')] = movavg(diff(log(data.oil.('raw'))),'linear',12);
% [data.oil.('movAvg24m')] = movavg(diff(log(data.oil.('raw'))),'linear',24);
% jdata = load([options.dataDirectory,'oil']);
% jdata.oil = jdata.oil(25:end,:);
% [data.oil.('news')] = diff(log(jdata.oil)) - data.oil.('movAvg12m');
% clear jdata
% [data.oil.('news')] = diff(log(jdata.oil.('raw'))) - movavg(diff(log(data.oil.('raw'))),'linear',24);

% Load data excess return data

%% Repeatedly used functions






