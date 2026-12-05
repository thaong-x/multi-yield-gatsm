% Motivation

clear
clc
close all
ts = {'US','EA'};
ts = {'EA','US'};

%% Settings

% horizons

hor.max = 24;
hor.min = 0;

% dependent variables

var.dep.name = 'forward'; % 'ils', 'forward', 'returns', 'pc'
var.dep.type = 'long diff';  % 'long diff', 'first diff', 'level'
var.dep.ilsMat  = [5];  % maturity ILS
var.dep.ilsPc  = [1 2 3];  % maturity ILS
var.dep.forward(1,:)  = [1 5 1];  % first element of forward rate: Es for 1 year in 4 years, 2 year in 4 years and here you put [1 2]
var.dep.forward(2,:)  = [1 5 4];  % second element of forward rate: Es for 1 year in 4 years, 2 year in 4 years and here you put [4 4]
cutoff = 0; 
% control variables

var.contr.pcs       = 3;     % 'number of pc'
var.contr.contExog  = 0;     % 0 = no contemporaneous exogenous, 1 = yes contemporaneous exogenous
var.contr.exogLags  = 12; % number of lags exog
var.contr.select    = [1 2 3 4]; % choose which control variables

var.contr.pcsLags   = 1;  %  number of lags pcs: here leave 1
var.contr.mat       = [2 5 10];  % maturity ILS

% shocks

var.shock.names     = {'supply','demand','speculative','inventory'};
var.shock.select    = [1 2 3]; % choose which shock you analyse
var.shock.lags      = 0;         % number of lags shocks
var.shock.iv        = 0;         % use IV approach
var.shock.str       = 1;        % use structural schoks


% level, first diff or long diff
  

for c = 1:2
    load dataILS_All.mat
    addpath(genpath('data'))
    addpath(genpath('local_projections'))
    % rmpath(genpath('directories'))
    % oil                     = bhdata();
    load oilData
    % oil.second_sample = movsum(oil.second_sample,[11 0]);
    % oil.second_sample_sh = movsum(oil.shocks,[1 0]);

    % Now take the shocks of the oil market. These are stantardized. 
    oil.second_sample_sh = oil.shocks(1:end-cutoff,:); 
    lag_sh  = var.shock.lags;
    lag_x   = var.contr.exogLags;

    % If you want to have lagged values of the shocks, here we construct
    % the corresponding matrix 
    if var.shock.lags>0
        count = 1;
        for j = var.shock.select
            oil.second_sample_sh_lags{count} = [ lagmatrix(oil.second_sample_sh(:,j) , 1:lag_sh ) ];
            count = count+1;
        end
    end
    % Here we construct the matrix of lagged X (control variables)
    count = 1;
    for j = var.contr.select
        oil.second_sample_lags{count} = [getlagmatrix(oil.second_sample(:,j) , 1:lag_x ) ];
        count = count+1;
    end
    
    % Here we construct a vector with the dates 

    timeline.ils = year(data.(ts{c}).month.timestr)+(month(data.(ts{c}).month.timestr)-1)/12;
    timeline.macro = oil.time_second_sample(:,1)+(oil.time_second_sample(:,2)-1)/12;
    
    % Here we adjust the vector with the dates if we want to exlude most
    % recent observations (for example the COVID period)

    timeline.ils =  timeline.ils(1:end-cutoff,:); 
    timeline.macro =  timeline.macro(1:end-cutoff,:); 

    if var.shock.iv
    % Here we use as an intrumental variable the oil price
        X.iv = repmat(oil.second_sample(1:end-cutoff,3),1,numel(var.shock.select));
        whichstats = {'yhat'};
        count = 1;
        for j = var.shock.select
            j_reg = regstats(X.iv(:,count),[oil.second_sample_sh(:,j)],'linear',whichstats);
            X.iv(:,count) = j_reg.yhat;
            count = count+1;
        end
        X.iv =X.iv(find(timeline.macro==timeline.ils(1)):find(timeline.macro==timeline.ils(end)),:);
    end
    if var.shock.str
        count = 1;
        for j = var.shock.select
            X.sh(:,count) = [oil.second_sample_sh(find(timeline.macro==timeline.ils(1)):find(timeline.macro==timeline.ils(end)),j)];
            count = count+1;
        end
    end
    if var.shock.lags>0
    % Here we create a matrix of lagged shocks, if required
        count = 1;
        for j = 1:numel(var.shock.select)
            X.shLag{count} =  oil.second_sample_sh_lags{j}(find(timeline.macro==timeline.ils(1)):find(timeline.macro==timeline.ils(end)),:);
            count = count+1;
        end
    end 
    if var.contr.contExog
    % If you want the contemporaneous value of the control variables, here
    % we construct this matrix 
        X.X = oil.second_sample(find(timeline.macro==timeline.ils(1)):find(timeline.macro==timeline.ils(end)),:);
    end
    if var.contr.exogLags>0
    % we construct the matrix of lagged exogenous variables 
        count = 1;
        for j = 1:numel(var.contr.select)
            X.XLag{count} =  oil.second_sample_lags{j}(find(timeline.macro==timeline.ils(1)):find(timeline.macro==timeline.ils(end)),:);
            count = count+1;
        end
    end
    ils = data.((ts{c})).month.ils_adjusted(1:end-cutoff,1:10);
    [coeff,~,~] = pca(ils);
    coeff(:,2) = -coeff(:,2); 
    pcs = ils*coeff; 
    % prepare matrix of controls
    for j = 1:numel(var.shock.select) 
        jW = pcs(1:end-1,1:var.contr.pcs); % only one lag for the PCs
        if var.shock.lags>0
            for jj = 1:numel(var.shock.select)
                jW =  [jW X.shLag{jj}(2:end,1:lag_sh)];
            end
        end
        if var.contr.contExog
            jW =  [jW X.X(2:end,:)];
        end
        if  var.contr.exogLags>0
            for jj = 1:numel(var.contr.select)
                jW =  [jW X.XLag{jj}(2:end,1:lag_x)];
            end
        end
        X.W{j} = jW; 
    end 

    %    yNames = {'f1y1y','f1y4y','f5y5y','y2','y5','y10'};
    switch var.dep.name 
        case 'forward'
            nFwd = size(var.dep.forward,2);
            fwd = var.dep.forward;
            for j = 1:nFwd
                yIls.(['f',num2str(fwd(1,j)),'y',num2str(fwd(2,j)),'y']) = ...
                    (sum(fwd(:,j))*ils(:,sum(fwd(:,j)))-fwd(1,j)*ils(:,fwd(1,j)))/(sum(fwd(:,j))-fwd(1,j));
            end
            clear fwd nFwd j
        case 'ils'
            nIls = size(var.dep.ilsMat,2);
            mIls = var.dep.ilsMat;
            for j = 1:nIls
                yIls.(['y',num2str(mIls(1,j))])= ils(:,mIls(j));
            end
            clear nIls mIls j
        case 'pc'
            nPcs = size(var.dep.ilsPc,2);
            mPcs = var.dep.ilsPc;
            for j = 1:nPcs
                yIls.(['y',num2str(mPcs(1,j))])= pcs(:,mPcs(j));
            end
            clear nPcs mPcs j
        case 'returns'
            load data_macro
            infl_1m = 100*((data_macro.(ts{c})(2:end,7))...
                -data_macro.(ts{c})(1:end-1,7))./(data_macro.(ts{c})(1:end-1,7));
            clear data_macro
            switch ts{c}
                case 'US'
                    indx = 2;
                case 'EA'
                    indx = 3;
            end
            nIls = size(var.dep.ilsMat,2);
            mIls = var.dep.ilsMat;
            for j = 1:nIls
                yIls.(['er',num2str(mIls(1,j))])=  (ils(1:end-1,mIls(j))-((12*mIls(j)-1)/(12*mIls(j)))*ils(2:end,mIls(j)))-infl_1m(13-indx:end-indx,1)/j;
                yIls.(['er',num2str(mIls(1,j))])= cumsum([0;yIls.(['er',num2str(mIls(1,j))])]);
            end

    end
    yNames =fieldnames(yIls)';
    switch var.dep.type
        case 'long diff'
            for j = 1:hor.max
                if j == 1 % create the variables
                    for jNames = 1:size(yNames,2)
                        Y.([yNames{jNames},'LongDiff']) = [];
                        jY.([yNames{jNames},'FirstDiff']) = [0; diff(yIls.(yNames{jNames}))];
                    end
                end
                for jNames = 1:size(yNames,2)
                    Y.([yNames{jNames},'LongDiff']) = [ Y.([yNames{jNames},'LongDiff']) movsum(jY.([yNames{jNames},'FirstDiff']),j)];
                end
            end
            clear jY
        case 'first diff'
            for jNames = 1:size(yNames,2)
                Y.([yNames{jNames},'FirstDiff']) = [0; diff(yIls.(yNames{jNames}))];
            end
        case 'level'
            for jNames = 1:size(yNames,2)
                Y.([yNames{jNames},'Level']) = yIls.(yNames{jNames});
            end
    end
    yNames =fieldnames(Y)'; 
    clear data_macro
    r = 2; %(r-1)=order of the limit polynomial (so r=2 implies the IR is shrunk towards a line )
    lambda = 100; % value of penalty

    for j = 1:numel(var.shock.select)
        for jNames = 1:size(yNames,2)
            switch var.dep.type
                case 'long diff'
                    conf = NaN(hor.max,7);
                    ir   = NaN(hor.max,1);
                    conf_iv = NaN(hor.max,7);
                    ir_iv   = NaN(hor.max,1);
                    parfor j_hor = 1: hor.max
                        if  var.shock.str
                            conf(j_hor,:)  = ...
                                mylp(Y.([yNames{jNames}])(j_hor+1:end,j_hor),X.sh(j_hor+1:end,j),X.W{j}(j_hor:end,:),0,0);
                        end
                        if var.shock.iv
                            conf_iv(j_hor,:) = ...
                                mylp(Y.([yNames{jNames}])(j_hor+1:end,j_hor),X.iv(j_hor+1:end,j),X.W{j}(j_hor:end,:),0,0);
                        end
                    end
                    if  var.shock.iv
                        lpIrf.([yNames{jNames},'Iv']).(var.shock.names{j}) = conf_iv;
                    end
                    if  var.shock.str
                        lpIrf.([yNames{jNames},'Sh']).(var.shock.names{j}) = conf;
                    end
                otherwise   
                    if   var.shock.str
                        [lpIrf.([yNames{jNames},'Sh']).(var.shock.names{j})] = ...
                            mylp(Y.(yNames{jNames})(2:end,:),X.sh(2:end,j),X.W{j},hor.min,hor.max);
                    end
                    if   var.shock.iv
                        [lpIrf.([yNames{jNames},'Iv']).(var.shock.names{j})] = ...
                            mylp(Y.(yNames{jNames})(2:end,:),X.iv(2:end,j),X.W{j},hor.min,hor.max);
                    end
            end 
        end

    end
    allIrf.(ts{c}) = lpIrf;
    allX.(ts{c}) = X;
    allY.(ts{c}) = Y;
end
nameDirectory =  [pwd,'/LP_graphs_precovid/',var.dep.name,' ',var.dep.type,' ','contempEx',num2str(var.contr.contExog),' ','lagsEx',num2str(var.contr.exogLags)];    
mkdir(nameDirectory) 
all_controls = fieldnames(lpIrf);
ts = {'US','EA'};

for jX = 1 : size(all_controls,1)
    graphsTitle =  all_controls{jX};
    figure2save = figure('Name',graphsTitle,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
    lset.style = {'-','--','-'};
    lset.color = {'k','r'};
    count = 1;
    for jTs = 1:2
        for jSh = 1:numel(var.shock.select)
            subplot1 = subplot(2,3,count,'Parent',figure2save);
            yyy = allIrf.(ts{jTs}).(all_controls{jX}).(var.shock.names{jSh});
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
            title([ts{jTs},' ',var.shock.names{jSh}],'FontSize',28);
            set(subplot1,'FontSize',28);
            count = count +1;
        end
        
    end
    saveas(figure2save,[nameDirectory,'/',graphsTitle,'.fig'])
    saveas(figure2save,[nameDirectory,'/',graphsTitle,'.jpg'])
end
