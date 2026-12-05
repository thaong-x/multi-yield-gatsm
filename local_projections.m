% Motivation
clear
clc
close all
ts = {'US','EA'};
hor.max = 4;
hor.min = 0;
for c = 1:2
    country{1} = ts{c};
    load dataILS_All.mat
    addpath(genpath('data'))
    addpath(genpath('local_projections'))
    rmpath(genpath('directories'))
    % oil                     = bhdata();
    load oilData
    % oil.second_sample = movsum(oil.second_sample,[11 0]);
    % oil.second_sample_sh = movsum(oil.shocks,[1 0]);
    oil.second_sample_sh = oil.shocks;
    lag_sh = 12;
    lag_x = 12;
    for j = 1:4
        oil.second_sample_sh_lags{j} = [ lagmatrix(oil.second_sample_sh(:,j) , 1:lag_sh ) ];
        oil.second_sample_lags{j} = [ lagmatrix(oil.second_sample(:,j) , 1:lag_x ) ];
    end
    switch country{1}
        case 'US'
            indx = 2;
        case 'EA'
            indx = 3;
    end
    timeline.ils = year(data.(country{1}).month.timestr)+(month(data.(country{1}).month.timestr)-1)/12;
    timeline.macro = oil.time_second_sample(:,1)+(oil.time_second_sample(:,2)-1)/12;
    X = oil.second_sample(find(timeline.macro==timeline.ils(1)):find(timeline.macro==timeline.ils(end)),:);
    X_sh = oil.second_sample_sh(find(timeline.macro==timeline.ils(1)):find(timeline.macro==timeline.ils(end)),:);
    X_iv = repmat(oil.second_sample(:,3),1,4);
    whichstats = {'yhat'};
    for j = 1:4
        j_reg = regstats(X_iv(:,j),[oil.second_sample_sh(:,j)],'linear',whichstats);
        X_iv(:,j) = j_reg.yhat;
    end
    X_iv =X_iv(find(timeline.macro==timeline.ils(1)):find(timeline.macro==timeline.ils(end)),:);
    for j = 1:4
        X_sh_lagged{j} =  oil.second_sample_sh_lags{j}(find(timeline.macro==timeline.ils(1)):find(timeline.macro==timeline.ils(end)),:);
        X_lagged{j}    =  oil.second_sample_lags{j}(find(timeline.macro==timeline.ils(1)):find(timeline.macro==timeline.ils(end)),:);
    end
    ils = data.((country{1})).month.ils(:,1:15);
    yNames = {'f1y1y','f1y4y','f5y5y','y2','y5','y10'};
    Y.f1y1y = 2*ils(:,2)-ils(:,1);
    Y.f5y5y = 2*ils(:,10)-ils(:,5);
    Y.f1y4y = 5*ils(:,5)-4*ils(:,4);
    Y.y2 = ils(:,2);
    Y.y5 = ils(:,5);
    Y.y10 = ils(:,10);
    for j = 1:hor.max
        if j == 1 % create the variables
            for jNames = 1:size(yNames,2)
                Y.([yNames{jNames},'_growth']) = [];
                Y.([yNames{jNames},'_fist_diff']) = [0; diff(Y.(yNames{jNames}))];
            end
        end
        for jNames = 1:size(yNames,2)
            Y.([yNames{jNames},'_growth']) = [ Y.([yNames{jNames},'_growth']) movsum(Y.([yNames{jNames},'_fist_diff']),j)];
        end
    end 
    clear data_macro
    r = 2; %(r-1)=order of the limit polynomial (so r=2 implies the IR is shrunk towards a line )
    lambda = 100; % value of penalty
    [coeff,~,~] = pca(ils); 
    pcs = ils*coeff;
    variables{1} = [1:4];
    shocksNames = {'supply','demand','speculative','inventory'};
    for jj = 1
        for j = 1:1
            for jjj = 1:3
                for jNames = 1:size(yNames,2)
                    w =  [pcs(1:end-1,1:3) X_sh_lagged{jjj}(2:end,2:lag_sh)]; % these are the control variables, including lagged shocks

                    [lpIrf.(yNames{jNames}).(shocksNames{jjj})] = ...
                        mylp(Y.(yNames{jNames})(2:end,:),X_sh(2:end,variables{j}(jjj)),w,hor.min,hor.max);
                    [lpIrf.([yNames{jNames},'_fist_diff']).(shocksNames{jjj})] = ...
                        mylp(Y.([yNames{jNames},'_fist_diff'])(2:end,:),X_sh(2:end,variables{j}(jjj)),w,hor.min,hor.max);
                    conf = NaN(hor.max,7);
                    ir   = NaN(hor.max,1);
                    conf_iv = NaN(hor.max,7);
                    ir_iv   = NaN(hor.max,1);
                    parfor j_hor = 1: hor.max
                        conf(j_hor,:)  = ...
                            mylp(Y.([yNames{jNames},'_growth'])(j_hor+1:end,j_hor),X_sh(j_hor+1:end,variables{j}(jjj)),w(j_hor:end,:),0,0);
                        conf_iv(j_hor,:) = ...
                            mylp(Y.([yNames{jNames},'_growth'])(j_hor+1:end,j_hor),X_iv(j_hor+1:end,variables{j}(jjj)),w(j_hor:end,:),0,0);
                    end
                    lpIrf.([yNames{jNames},'_growth_iv']).(shocksNames{jjj}) = conf_iv;
                    lpIrf.([yNames{jNames},'_growth']).(shocksNames{jjj}) = conf;
                end

            end
        end
    end
    allIrf.(ts{c}) = lpIrf;
end
all_controls = fieldnames(lpIrf);
ts = {'US','EA'};
for jX = 1 : size(all_controls,1)
    graphsTitle =  all_controls{jX};
    figure2save = figure('Name',graphsTitle,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
    lset.style = {'-','--','-'};
    lset.color = {'k','r'};
    count = 1;
    for jTs = 1:2
        for jSh = 1:3
            subplot1 = subplot(2,3,count,'Parent',figure2save);
            yyy = allIrf.(ts{jTs}).(all_controls{jX}).(shocksNames{jSh});
            hor = size(yyy,1);
            jbfill(1:hor',yyy(:,1)',yyy(:,7)','r','k',0,.20);
            hold on,
            jbfill(1:hor',yyy(:,2)',yyy(:,6)','r','k',0,.30);
            hold on,
            jbfill(1:hor',yyy(:,3)',yyy(:,5)','r','k',0,.50);
            hold on,
            plot(1:hor',yyy(:,4)','LineWidth',4,'LineStyle',':','Color',lset.color{1})
            hold on,
            plot(1:hor',0*yyy(:,4)','LineWidth',1,'LineStyle','-','Color','b')
            hold on,
            xlim([1 hor])
            title([ts{jTs},' ', all_controls{jX},' ',shocksNames{jSh}],'FontSize',28);
            set(subplot1,'FontSize',28);
            count = count +1;
        end
    end
end