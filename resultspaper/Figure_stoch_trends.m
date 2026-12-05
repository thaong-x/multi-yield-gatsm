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
                % if jjj==1
                    % load([options.est.resultsDirectory,'/',options.nm.ts{jjj},'small_boot.mat'])
                % else
                    load([options.est.resultsDirectory,'/',options.nm.ts{jjj},'.mat'])
                % end 
                mu = out.step1VAR.coint.prms.mu(1:end-2,1);
                phi = out.step1VAR.coint.prms.phi(1:end-2,1:end-2);
                out.step1VAR.coint.prms.mu_lr = inv(eye(size(mu,1))-phi)*mu;
                Y = out.step1VAR.coint.y;
                out.step1VAR.coint.modSpec.draws = 10;
                for boot = 1:1000 
                    jOutAnalitical_bkw{boot}=lnposteriorcointegrationbootstraap(out.outbootstraaps.wi01{1, boot}.step1Joint.theta,...
                        out.step1VAR.coint.parVector.vec.bayes, out.step1VAR.coint.parVector.vec.full, ...
                        out.step1VAR.coint.parVector.vec.trsf,out.step1VAR.coint.parVector.vec.est2full, ...
                        out.step1VAR.coint.parVector.dim,out.step1VAR.coint.parVector.full,out.step1VAR.coint.modSpec,Y);
                    boot
                end
                for boot = 1:1000
                    theta = out.outbootstraaps.wi01{1, boot}.step1Joint.theta;
                    st1.(options.nm.ts{jjj})(:,boot) =out.factors.wi01.st1(:,boot) +theta(150);
                    st2.(options.nm.ts{jjj})(:,boot) = out.factors.wi01.st2(:,boot)+theta(151)-theta(150);
                end
                st1_draws = zeros(222,1000*out.step1VAR.coint.modSpec.draws);
                st2_draws = zeros(222,1000*out.step1VAR.coint.modSpec.draws);
                for boot = 1:1000
                    st1_draws(:,1+(boot-1)*out.step1VAR.coint.modSpec.draws:boot*out.step1VAR.coint.modSpec.draws) = [permute(jOutAnalitical_bkw{boot}.X_draws(1,:,:),[3 2 1])' ];
                    st2_draws(:,1+(boot-1)*out.step1VAR.coint.modSpec.draws:boot*out.step1VAR.coint.modSpec.draws)  = [permute(jOutAnalitical_bkw{boot}.X_draws(2,:,:),[3 2 1])' ];
                
                    st1_b(:,boot) = out.outbootstraaps.wi01{1, boot}.stTrends(:,1);
                    st2_b(:,boot)  = out.outbootstraaps.wi01{1, boot}.stTrends(:,2);
                end
                st1.(options.nm.ts{jjj}) =  st1_draws;
                st2.(options.nm.ts{jjj}) =  st2_draws;
                st1boot.(options.nm.ts{jjj}) =  st1_b;
                st2boot.(options.nm.ts{jjj}) =  st2_b;
                clear jOutAnalitical jOutAnalitical_bkw
            end
        end
    end
end  
for j = 1: numel(options.nm.ts)
    st1Quant.(options.nm.ts{j}) =  quantile(st1.(options.nm.ts{j})',[.005 .025 .5 .975 .995])';
    st2Quant.(options.nm.ts{j}) =  quantile(st2.(options.nm.ts{j})',[.005 .025 .5 .975 .995])';
end

t = datetime([out.data.time(options.mdl.nlunsp:end,1) out.data.time(options.mdl.nlunsp:end,2) ones(size(out.data.time(options.mdl.nlunsp:end,1),1),1)]); 

options.fig.timeline = out.options.fig.timeline-1/12;

%% Decomposition term premia and expected component

titles = {'(A) US long-run inflation','(B) EA long-run inflation'};
graphsTitle =  'Stocastic Trend';
figure2save = figure('Name',graphsTitle,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
lset.style = {'-','--','-'};
lset.color = {'k','r'};
% figure2save = figure('Name',graphsTitle,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
for jjj=1:numel(options.nm.ts)
    subplot1 = subplot(2,2,jjj,'Parent',figure2save);
    yyy = st1Quant.(options.nm.ts{jjj}); 
    jbfill(t',yyy(:,1)',yyy(:,end)','r','k',0,.25);
    hold on,
    jbfill(t',yyy(:,2)',yyy(:,end-1)','r','k',0,.35);
    hold on,
    plot(t,yyy(:,3)','LineWidth',1,'LineStyle',lset.style{1},'Color',lset.color{1})
    hold on
    title(titles{jjj},'FontSize',28);
    set(subplot1,'FontSize',28);
    if jjj==1
    ylim([.015, .035])
    else
        ylim([.015, .025])
    end
end


titles = {'(C) US equilibrium real rate','(D) EA equilibrium real rate'};
lset.style = {'-','--','-'};
lset.color = {'k','r'};
% figure2save = figure('Name',graphsTitle,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
for jjj=1:numel(options.nm.ts)
    subplot1 = subplot(2,2,jjj+2,'Parent',figure2save);
    yyy = st2Quant.(options.nm.ts{jjj}); 
    jbfill(t',yyy(:,1)',yyy(:,end)','r','k',0,.25);
    hold on,
    jbfill(t',yyy(:,2)',yyy(:,end-1)','r','k',0,.35);
    hold on,
    plot(t,yyy(:,3)','LineWidth',1,'LineStyle',lset.style{1},'Color',lset.color{1})
    hold on
    title(titles{jjj},'FontSize',28);
    set(subplot1,'FontSize',28);
    % ylim([.01, .03])
end
return


% legend({'M(0,3)','M(0,6)','M(0,13)','M(2,3)','M(2,6)','M(2,13)'})
titles = {'(C) US equilibrium real rate','(D) EA equilibrium real rate'};
for jjj=1:numel(options.nm.ts)
    for jj = 1:numel(options.mdl.n_extra_macro)
        for j=1:numel(options.mdl.nsrf_bestRating)
            subplot1 = subplot(2,2,jjj+2,'Parent',figure2save);
            for jjjj = 1:numel(options.mdl.nlunsp)
                yyy = all_output.(options.nm.ts{jjj}).([options.mdl.block_order,'_pc',num2str(options.mdl.nsrf_bestRating(j) ),'_extra_factors',num2str(options.mdl.n_extra_macro(jj)),'_lags',num2str(options.mdl.nlunsp(jjjj))]).step1VAR.coint.x(:,end)';
                yyy = yyy - ...
                    all_output.(options.nm.ts{jjj}).(...
                    [options.mdl.block_order,'_pc',...
                    num2str(options.mdl.nsrf_bestRating(j) ),'_extra_factors',num2str(options.mdl.n_extra_macro(jj)),'_lags',num2str(options.mdl.nlunsp(jjjj))]).step1VAR.coint.prms.mu_lr(1+options.mdl.n_extra_macro(jj))+...
                    + ...
                    all_output.(options.nm.ts{jjj}).(...
                    [options.mdl.block_order,'_pc',...
                    num2str(options.mdl.nsrf_bestRating(j) ),'_extra_factors',num2str(options.mdl.n_extra_macro(jj)),'_lags',num2str(options.mdl.nlunsp(jjjj))]).step1VAR.coint.prms.mu_lr(3+options.mdl.n_extra_macro(jj));
                yyy =  all_output.(options.nm.ts{jjj}).([options.mdl.block_order,'_pc',num2str(options.mdl.nsrf_bestRating(j) ),'_extra_factors',num2str(options.mdl.n_extra_macro(jj)),'_lags',num2str(options.mdl.nlunsp(jjjj))]).meanRr';
                
                x = 2005 + (options.mdl.nlunsp(jjjj))/12 : 1/12: 2005 + (options.mdl.nlunsp(jjjj)-1)/12+ size(yyy,2)/12;
                hold on,
%                 upRr = all_output.(options.nm.ts{jjj}).([options.mdl.block_order,'_pc',num2str(options.mdl.nsrf_bestRating(j) ),'_extra_factors',num2str(options.mdl.n_extra_macro(jj)),'_lags',num2str(options.mdl.nlunsp(jjjj))]).upRr; 
%                 dwRr = all_output.(options.nm.ts{jjj}).([options.mdl.block_order,'_pc',num2str(options.mdl.nsrf_bestRating(j) ),'_extra_factors',num2str(options.mdl.n_extra_macro(jj)),'_lags',num2str(options.mdl.nlunsp(jjjj))]).dwRr; 
%                 jbfill(x,dwRr',upRr','r','k',0,.25);
                plot(x',yyy','LineWidth',1,'LineStyle',lset.style{jjjj},'Color',lset.color{jj})
                hold on
                if jjj == 1
                    xMax = .032;
                else
                    xMax = .025;
                end
                title(titles{jjj},'FontSize',18);
                set(subplot1,'FontSize',18);
                xlim([2005+3/12, 2022+4/12])
                                ylim([-.0, .03])
            end
        end
    end
    legend({'Equilibrium real rate','M(0,6)','M(0,13)','M(2,3)','M(2,6)','M(2,13)'},'Location','southwest',...
        'Orientation','horizontal','FontSize',18)
%     legend({'M(0,3)','M(0,6)','M(0,13)','M(2,3)','M(2,6)','M(2,13)'},'Location','southwest',...
%         'Orientation','horizontal','FontSize',11)
end   




return


clear mu phi
%% graph of long term RR and Inflation
 

options.fig.timeline = out.options.fig.timeline-1/12;
clearvars -except all_output options
% return
% options = in.options;
% options.fig.timeline = options.fig.timeline-1/12;
% clear out

%% Decomposition term premia and expected component

titles = {'(A) US long-run inflation','(B) EA long-run inflation'};
graphsTitle =  'Stocastic Trend';
figure2save = figure('Name',graphsTitle,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
lset.style = {'-','--','-'};
lset.color = {'k','r'};
% figure2save = figure('Name',graphsTitle,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
for jjj=1:numel(options.nm.ts)
    for jj = 1:numel(options.mdl.n_extra_macro)
        for j=1:numel(options.mdl.nsrf_bestRating)
            subplot1 = subplot(2,2,jjj,'Parent',figure2save);
            for jjjj = 1:numel(options.mdl.nlunsp)
                yyy = all_output.(options.nm.ts{jjj}).([options.mdl.block_order,'_pc',num2str(options.mdl.nsrf_bestRating(j) ),'_extra_factors',num2str(options.mdl.n_extra_macro(jj)),'_lags',num2str(options.mdl.nlunsp(jjjj))]).step1VAR.coint.x(:,end-1)';
                yyy = yyy + ...
                    all_output.(options.nm.ts{jjj}).([options.mdl.block_order,'_pc',num2str(options.mdl.nsrf_bestRating(j) ),'_extra_factors',num2str(options.mdl.n_extra_macro(jj)),'_lags',num2str(options.mdl.nlunsp(jjjj))]).step1VAR.coint.prms.mu_lr(1+options.mdl.n_extra_macro(jj));
                yyy =  all_output.(options.nm.ts{jjj}).([options.mdl.block_order,'_pc',num2str(options.mdl.nsrf_bestRating(j) ),'_extra_factors',num2str(options.mdl.n_extra_macro(jj)),'_lags',num2str(options.mdl.nlunsp(jjjj))]).meanInfl'; 
                x = 2005 + (options.mdl.nlunsp(jjjj))/12 : 1/12: 2005 + (options.mdl.nlunsp(jjjj)-1)/12+ size(yyy,2)/12;
                hold on,
%                 upInfl = all_output.(options.nm.ts{jjj}).([options.mdl.block_order,'_pc',num2str(options.mdl.nsrf_bestRating(j) ),'_extra_factors',num2str(options.mdl.n_extra_macro(jj)),'_lags',num2str(options.mdl.nlunsp(jjjj))]).upInfl; 
%                 dwInfl = all_output.(options.nm.ts{jjj}).([options.mdl.block_order,'_pc',num2str(options.mdl.nsrf_bestRating(j) ),'_extra_factors',num2str(options.mdl.n_extra_macro(jj)),'_lags',num2str(options.mdl.nlunsp(jjjj))]).dwInfl; 
%                 jbfill(x,dwInfl',upInfl','r','k',0,.25);
                hold on,
                plot(x',yyy','LineWidth',1,'LineStyle',lset.style{jjjj},'Color',lset.color{jj})
                hold on
                if jjj == 1
                    xMax = .032;
                else
                    xMax = .025;
                end
                title(titles{jjj},'FontSize',18);
                set(subplot1,'FontSize',18);
                xlim([2005+3/12, 2022+4/12])
                %                 ylim([0.016, .025])
            end
        end
    end
    legend({'Long-run inflation','M(0,13)','M(2,3)','M(2,6)','M(2,13)'},'Location','southwest',...
        'Orientation','horizontal','FontSize',18)
%     legend({'M(0,3)','M(0,6)','M(0,13)','M(2,3)','M(2,6)','M(2,13)'},'Location','southwest',...
%         'Orientation','horizontal','FontSize',11)
end 
% legend({'M(0,3)','M(0,6)','M(0,13)','M(2,3)','M(2,6)','M(2,13)'})
titles = {'(C) US equilibrium real rate','(D) EA equilibrium real rate'};
for jjj=1:numel(options.nm.ts)
    for jj = 1:numel(options.mdl.n_extra_macro)
        for j=1:numel(options.mdl.nsrf_bestRating)
            subplot1 = subplot(2,2,jjj+2,'Parent',figure2save);
            for jjjj = 1:numel(options.mdl.nlunsp)
                yyy = all_output.(options.nm.ts{jjj}).([options.mdl.block_order,'_pc',num2str(options.mdl.nsrf_bestRating(j) ),'_extra_factors',num2str(options.mdl.n_extra_macro(jj)),'_lags',num2str(options.mdl.nlunsp(jjjj))]).step1VAR.coint.x(:,end)';
                yyy = yyy - ...
                    all_output.(options.nm.ts{jjj}).(...
                    [options.mdl.block_order,'_pc',...
                    num2str(options.mdl.nsrf_bestRating(j) ),'_extra_factors',num2str(options.mdl.n_extra_macro(jj)),'_lags',num2str(options.mdl.nlunsp(jjjj))]).step1VAR.coint.prms.mu_lr(1+options.mdl.n_extra_macro(jj))+...
                    + ...
                    all_output.(options.nm.ts{jjj}).(...
                    [options.mdl.block_order,'_pc',...
                    num2str(options.mdl.nsrf_bestRating(j) ),'_extra_factors',num2str(options.mdl.n_extra_macro(jj)),'_lags',num2str(options.mdl.nlunsp(jjjj))]).step1VAR.coint.prms.mu_lr(3+options.mdl.n_extra_macro(jj));
                yyy =  all_output.(options.nm.ts{jjj}).([options.mdl.block_order,'_pc',num2str(options.mdl.nsrf_bestRating(j) ),'_extra_factors',num2str(options.mdl.n_extra_macro(jj)),'_lags',num2str(options.mdl.nlunsp(jjjj))]).meanRr';
                
                x = 2005 + (options.mdl.nlunsp(jjjj))/12 : 1/12: 2005 + (options.mdl.nlunsp(jjjj)-1)/12+ size(yyy,2)/12;
                hold on,
%                 upRr = all_output.(options.nm.ts{jjj}).([options.mdl.block_order,'_pc',num2str(options.mdl.nsrf_bestRating(j) ),'_extra_factors',num2str(options.mdl.n_extra_macro(jj)),'_lags',num2str(options.mdl.nlunsp(jjjj))]).upRr; 
%                 dwRr = all_output.(options.nm.ts{jjj}).([options.mdl.block_order,'_pc',num2str(options.mdl.nsrf_bestRating(j) ),'_extra_factors',num2str(options.mdl.n_extra_macro(jj)),'_lags',num2str(options.mdl.nlunsp(jjjj))]).dwRr; 
%                 jbfill(x,dwRr',upRr','r','k',0,.25);
                plot(x',yyy','LineWidth',1,'LineStyle',lset.style{jjjj},'Color',lset.color{jj})
                hold on
                if jjj == 1
                    xMax = .032;
                else
                    xMax = .025;
                end
                title(titles{jjj},'FontSize',18);
                set(subplot1,'FontSize',18);
                xlim([2005+3/12, 2022+4/12])
                %                 ylim([-.03, .03])
            end
        end
    end
    legend({'Equilibrium real rate','M(0,6)','M(0,13)','M(2,3)','M(2,6)','M(2,13)'},'Location','southwest',...
        'Orientation','horizontal','FontSize',18)
%     legend({'M(0,3)','M(0,6)','M(0,13)','M(2,3)','M(2,6)','M(2,13)'},'Location','southwest',...
%         'Orientation','horizontal','FontSize',11)
end     
hold off
%% Fit of the measurement equation

titles = {'(A) US: CE yoy industrial production','(B) US: CE yoy inflation','(C) US: CE 1y interest rates',...
    '(D) US: SPF inflation 5-year','(E) US: SPF inflation 10-year','(F) US: HLW eq. real rate','(G) US: CE LR forecast yoy inflation','(H) US: CE LR forecast of SR rates'};
graphsTitle =  'Stocastic Trend';
figure2save = figure('Name',graphsTitle,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
lset.style = {'-','--',':'};
lset.color = {'r','k'};
% figure2save = figure('Name',graphsTitle,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
fitOrder = [8 11 14 12 13 15 9 10];
for jjj=1:8%numel(options.nm.ts)
    for j=1:numel(options.mdl.nsrf_bestRating)
        subplot1 = subplot(3,3,jjj,'Parent',figure2save); 
        for jj = 1:numel(options.mdl.n_extra_macro)
            for jjjj = 1:numel(options.mdl.nlunsp)
                % model fit
                a = all_output.(options.nm.ts{j}).([options.mdl.block_order,'_pc',num2str(options.mdl.nsrf_bestRating(j) ),'_extra_factors',num2str(options.mdl.n_extra_macro(jj)),'_lags',num2str(options.mdl.nlunsp(jjjj))]).step1VAR.coint.prms.aMeas;
                b = all_output.(options.nm.ts{j}).([options.mdl.block_order,'_pc',num2str(options.mdl.nsrf_bestRating(j) ),'_extra_factors',num2str(options.mdl.n_extra_macro(jj)),'_lags',num2str(options.mdl.nlunsp(jjjj))]).step1VAR.coint.prms.bMeas; 
                x = all_output.(options.nm.ts{j}).([options.mdl.block_order,'_pc',num2str(options.mdl.nsrf_bestRating(j) ),'_extra_factors',num2str(options.mdl.n_extra_macro(jj)),'_lags',num2str(options.mdl.nlunsp(jjjj))]).step1VAR.coint.x; 
                fit = (a+b*x');
                fit(isnan(yyy)==1) = nan; 
                yyy = all_output.(options.nm.ts{j}).([options.mdl.block_order,'_pc',num2str(options.mdl.nsrf_bestRating(j) ),'_extra_factors',num2str(options.mdl.n_extra_macro(jj)),'_lags',num2str(options.mdl.nlunsp(jjjj))]).step1VAR.coint.y'; 
                x = 2005 + (options.mdl.nlunsp(jjjj))/12 : 1/12: 2005 + (options.mdl.nlunsp(jjjj)-1)/12+ size(yyy,2)/12;
                if and(jj==1,jjjj==1) 
                    if jjj==1
                    plot(x',12*yyy(options.mdl.n_extra_macro(jj)+fitOrder(jjj),:)','LineWidth',1,'LineStyle',':','Color','k','Marker','o')
%                     plot(x',12*yyy(options.mdl.n_extra_macro(jj)+fitOrder(jjj),:)','LineWidth',4,'LineStyle',lset.style{jjjj},'Color','b','Marker','o')
                    else
                    plot(x',yyy(options.mdl.n_extra_macro(jj)+fitOrder(jjj),:)','LineWidth',1,'LineStyle',':','Color','k','Marker','o') 
%                     plot(x',yyy(options.mdl.n_extra_macro(jj )+fitOrder(jjj),:)','LineWidth',4,'LineStyle',lset.style{jjjj},'Color','b','Marker','o') 
                    end
                    hold on
                end
                if jjj==8
                    plot(x',fit(options.mdl.n_extra_macro(jj)+fitOrder(jjj),:)','LineWidth',4,'LineStyle',lset.style{jjjj},'Color','r','Marker','o')
                elseif jjj==1
                    plot(x',12*fit(options.mdl.n_extra_macro(jj)+fitOrder(jjj),:)','LineWidth',4,'LineStyle',lset.style{jjjj},'Color',lset.color{jj})
                elseif or(jjj==2,jjj==3) 
                    plot(x',fit(options.mdl.n_extra_macro(jj)+fitOrder(jjj),:)','LineWidth',4,'LineStyle',lset.style{jjjj},'Color',lset.color{jj})
                else
                    plot(x',fit(options.mdl.n_extra_macro(jj)+fitOrder(jjj),:)','LineWidth',4,'LineStyle',lset.style{jjjj},'Color','r','Marker','o')
                end
                hold on
                %                 if jjj == 1
%                     xMax = .032;
%                 else
%                     xMax = .025;
%                 end
%                 ylim([0.016, .025])
            end
        end
        title(titles{jjj},'FontSize',18);
        set(subplot1,'FontSize',18);
        xlim([2005+3/12, 2022+4/12])
        
    end
    if jjj==8
            
    legend({'Data','Model fit','M(0,6)','M(0,13)','M(2,3)','M(2,6)','M(2,13)'},'Location','southwest',...
        'Orientation','horizontal','FontSize',18)
%     legend({'M(0,3)','M(0,6)','M(0,13)','M(2,3)','M(2,6)','M(2,13)'},'Location','southwest',...
%         'Orientation','horizontal','FontSize',11)

    end
end  


titles = {'(A) EA: CE yoy industrial production','(B) EA: CE yoy inflation','(C) EA: CE 1y interest rates',...
    '(D) EA: SPF inflation 2-year','(E) EA: SPF inflation 5-year','(F) EA: HLW eq. real rate','(G) EA: CE LR forecast yoy inflation','(H) EA: CE LR forecast of SR rates'};
graphsTitle =  'Stocastic Trend';
figure2save = figure('Name',graphsTitle,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
lset.style = {'-','--',':'};
lset.color = {'r','k'};
% figure2save = figure('Name',graphsTitle,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
fitOrder = [8 11 14 12 13 15 9 10];
for jjj=1:8%numel(options.nm.ts)
    for j=1
        subplot1 = subplot(3,3,jjj,'Parent',figure2save); 
        for jj = 1:numel(options.mdl.n_extra_macro)
            for jjjj = 1:numel(options.mdl.nlunsp)
                % model fit
                a = all_output.(options.nm.ts{2}).([options.mdl.block_order,'_pc',num2str(options.mdl.nsrf_bestRating(j) ),'_extra_factors',num2str(options.mdl.n_extra_macro(jj)),'_lags',num2str(options.mdl.nlunsp(jjjj))]).step1VAR.coint.prms.aMeas;
                b = all_output.(options.nm.ts{2}).([options.mdl.block_order,'_pc',num2str(options.mdl.nsrf_bestRating(j) ),'_extra_factors',num2str(options.mdl.n_extra_macro(jj)),'_lags',num2str(options.mdl.nlunsp(jjjj))]).step1VAR.coint.prms.bMeas; 
                x = all_output.(options.nm.ts{2}).([options.mdl.block_order,'_pc',num2str(options.mdl.nsrf_bestRating(j) ),'_extra_factors',num2str(options.mdl.n_extra_macro(jj)),'_lags',num2str(options.mdl.nlunsp(jjjj))]).step1VAR.coint.x; 
                fit = (a+b*x');
                yyy = all_output.(options.nm.ts{2}).([options.mdl.block_order,'_pc',num2str(options.mdl.nsrf_bestRating(j) ),'_extra_factors',num2str(options.mdl.n_extra_macro(jj)),'_lags',num2str(options.mdl.nlunsp(jjjj))]).step1VAR.coint.y'; 
                x = 2005 + (options.mdl.nlunsp(jjjj))/12 : 1/12: 2005 + (options.mdl.nlunsp(jjjj)-1)/12+ size(yyy,2)/12;
                if and(jj==1,jjjj==1) 
                    if jjj==1
                    plot(x',12*yyy(options.mdl.n_extra_macro(jj)+fitOrder(jjj),:)','LineWidth',1,'LineStyle','-','Color','k','Marker','o')
%                     plot(x',12*yyy(options.mdl.n_extra_macro(jj)+fitOrder(jjj),:)','LineWidth',4,'LineStyle',lset.style{jjjj},'Color','b','Marker','o')
                    else
                    plot(x',yyy(options.mdl.n_extra_macro(jj)+fitOrder(jjj),:)','LineWidth',1,'LineStyle','-','Color','k','Marker','o') 
%                     plot(x',yyy(options.mdl.n_extra_macro(jj)+fitOrder(jjj),:)','LineWidth',4,'LineStyle',lset.style{jjjj},'Color','b','Marker','o') 
                    end
                    hold on
                end
                if jjj==1
                    plot(x',12*fit(options.mdl.n_extra_macro(jj)+fitOrder(jjj),:)','LineWidth',4,'LineStyle',lset.style{jjjj},'Color',lset.color{jj})
                else
                    plot(x',fit(options.mdl.n_extra_macro(jj)+fitOrder(jjj),:)','LineWidth',4,'LineStyle',lset.style{jjjj},'Color',lset.color{jj})
                end
                hold on
                %                 if jjj == 1
%                     xMax = .032;
%                 else
%                     xMax = .025;
%                 end
%                 ylim([0.016, .025])
            end
        end
        title(titles{jjj},'FontSize',18);
        set(subplot1,'FontSize',18);
        xlim([2005+3/12, 2022+4/12])
         
    end
    if jjj==8
            
    legend({'Data','Model fit','M(0,6)','M(0,13)','M(2,3)','M(2,6)','M(2,13)'},'Location','southwest',...
        'Orientation','horizontal','FontSize',18)
%     legend({'M(0,3)','M(0,6)','M(0,13)','M(2,3)','M(2,6)','M(2,13)'},'Location','southwest',...
%         'Orientation','horizontal','FontSize',11)

    end

    %     legend({'M(0,3)','M(0,6)','M(0,13)','M(2,3)','M(2,6)','M(2,13)'},'Location','southwest',...
    %         'Orientation','horizontal','FontSize',11)
end   

return
