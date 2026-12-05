clear
clc
close all
cd ../
addpath(genpath('directories'))
% options.est.resultsDirectory = [pwd,'/estimation20231106/No_Block_Bootstraap_RPOptimalPC_0'];
options.est.resultsDirectory = [pwd,'/estimationLenzaPrimiceriStrictPriorsErrorInventory/'];
c{1} = 'US_bootstraap_noBeta';
% c{1} = 'US_bootstraap';
% c{2} = 'EA';
load([options.est.resultsDirectory,'/',c{1},'.mat']) 
US = out;  
% load([options.est.resultsDirectory,'/',c{2},'.mat'])
% EA = out; 
clear out options
US.options.simul.wantHistDecomp = 0; 
US.options.simul.wantVarDecomp = 0; 
US.options.simul.wantIRF   = 1; 
modelName = '/estimationLenzaPrimiceriStrictPriorsErrorInventory10increase';

% modelName = '/estimationLenzaPrimiceri';
nameDirectory = [pwd,'/figures/',modelName,'/'];
mkdir(nameDirectory)
k=1; 
for j = 1:US.options.bootstrap.draws
    % if US.outBoot{1, j}.step2Joint.phi_q(3,3)>.6
    tic 
    phi_q(k,1)      =   US.outBoot{1, j}.step2Joint.phi_q(1,1);
    phi_q(k,2)      =   US.outBoot{1, j}.step2Joint.phi_q(2,2);
    phi_q(k,3)      =   US.outBoot{1, j}.step2Joint.phi_q(3,3);
    theta(k,1)      =  US.outBoot{1, j}.step2Joint.theta(1,1); 
    theta(k,2)      =  US.outBoot{1, j}.step2Joint.theta(2,1); 
    theta(k,3)      =  US.outBoot{1, j}.step2Joint.theta(3,1); 
    llk(k) = US.outBoot{1, j}.step2Joint.llk; 
    sig_p11(k,:)=US.outBoot{1, j}.step2Joint.sig_p(end-2,1);
    sig_p12(k,:)=US.outBoot{1, j}.step2Joint.sig_p(end-2,2);
    sig_p13(k,:)=US.outBoot{1, j}.step2Joint.sig_p(end-2,3);  
    sig_p21(k,:)=US.outBoot{1, j}.step2Joint.sig_p(end-1,1);
    sig_p22(k,:)=US.outBoot{1, j}.step2Joint.sig_p(end-1,2);
    sig_p23(k,:)=US.outBoot{1, j}.step2Joint.sig_p(end-1,3);  
    sig_pp1(k,:)=US.outBoot{1, j}.step2Joint.sig_p(end-1,end-2);
    sig_pp2(k,:)=US.outBoot{1, j}.step2Joint.sig_p(end,end-2);
    sig_pp3(k,:)=US.outBoot{1, j}.step2Joint.sig_p(end,end-1);    
    toc
    k = k+1;
    % end
end
% return
for j = 1:US.options.bootstrap.draws
    d = eye(size(US.step2Joint.sig_p,1));
    d(1:4,1:4)=US.outBoot{1, j}.BH.d;
    US.outBoot{1, j}.step2Joint.sig_p = inv(d)*US.outBoot{1, j}.step2Joint.sig_p;
    [~, analysis{j}.US] = outputconstructionboot([US.outBoot{1, j}.data.sp US.outBoot{1, j}.data.unsp],US.outBoot{1, j}.data.sp,US.outBoot{1, j}.data.ylds,US.outBoot{1, j}.step2Joint,US.options);
end
d = eye(size(US.step2Joint.sig_p,1)); 
d(1:4,1:4)=US.BH.d; 
US.step2Joint.sig_p = inv(d)*US.step2Joint.sig_p;
[~, mode.US] = outputconstructionboot([US.data.sp US.data.unsp],US.data.sp,US.data.ylds,US.step2Joint,US.options); 

toc

for j = 1:US.options.bootstrap.draws
    
    irf.US.lev.fwd1y1y(:,:,j) = squeeze(analysis{1, j}.US.varAnalysis.Fw1y.yieldsIRF(2,:,:))';  %  [horizon, shocks, draw]
    irf.US.lev.fwd1y4y(:,:,j) = squeeze(analysis{1, j}.US.varAnalysis.Fw1y.yieldsIRF(5,:,:))';  %  [horizon, shocks, draw]
    irf.US.lev.fwd5y1y(:,:,j) = squeeze(analysis{1, j}.US.varAnalysis.Fw5y.yieldsIRF(6,:,:))';  %  [horizon, shocks, draw]
    irf.US.lev.fwd5y5y(:,:,j) = squeeze(analysis{1, j}.US.varAnalysis.Fw5y.yieldsIRF(10,:,:))';  %  [horizon, shocks, draw]
    
    irf.US.tp.fwd1y1y(:,:,j) = squeeze(analysis{1, j}.US.varAnalysis.Fw1yTP.yieldsIRF(2,:,:))';  %  [horizon, shocks, draw]
    irf.US.tp.fwd1y4y(:,:,j) = squeeze(analysis{1, j}.US.varAnalysis.Fw1yTP.yieldsIRF(5,:,:))';  %  [horizon, shocks, draw]
    irf.US.tp.fwd5y1y(:,:,j) = squeeze(analysis{1, j}.US.varAnalysis.Fw5yTP.yieldsIRF(6,:,:))';  %  [horizon, shocks, draw]
    irf.US.tp.fwd5y5y(:,:,j) = squeeze(analysis{1, j}.US.varAnalysis.Fw5yTP.yieldsIRF(10,:,:))';  %  [horizon, shocks, draw]

    irf.US.ec.fwd1y1y(:,:,j) = squeeze(analysis{1, j}.US.varAnalysis.Fw1yEC.yieldsIRF(2,:,:))';  %  [horizon, shocks, draw]
    irf.US.ec.fwd1y4y(:,:,j) = squeeze(analysis{1, j}.US.varAnalysis.Fw1yEC.yieldsIRF(5,:,:))';  %  [horizon, shocks, draw]
    irf.US.ec.fwd5y1y(:,:,j) = squeeze(analysis{1, j}.US.varAnalysis.Fw5yEC.yieldsIRF(6,:,:))';  %  [horizon, shocks, draw]
    irf.US.ec.fwd5y5y(:,:,j) = squeeze(analysis{1, j}.US.varAnalysis.Fw5yEC.yieldsIRF(10,:,:))';  %  [horizon, shocks, draw]
    
    irf.US.lev.pc1(:,:,j) = squeeze(analysis{1, j}.US.varAnalysis.Fw1yTP.riskFactorsIRFCum(1,:,:))';
    irf.US.lev.pc2(:,:,j) = squeeze(analysis{1, j}.US.varAnalysis.Fw1yTP.riskFactorsIRFCum(2,:,:))';
    irf.US.lev.pc3(:,:,j) = squeeze(analysis{1, j}.US.varAnalysis.Fw1yTP.riskFactorsIRFCum(3,:,:))';
    irf.US.lev.supply(:,:,j) = squeeze(analysis{1, j}.US.varAnalysis.Fw1yTP.riskFactorsIRFCum(4,:,:))';
    irf.US.lev.demand(:,:,j) = squeeze(analysis{1, j}.US.varAnalysis.Fw1yTP.riskFactorsIRFCum(5,:,:))';
    irf.US.lev.speculation(:,:,j) = squeeze(analysis{1, j}.US.varAnalysis.Fw1yTP.riskFactorsIRFCum(6,:,:))';
    irf.US.lev.inventory(:,:,j) = squeeze(analysis{1, j}.US.varAnalysis.Fw1yTP.riskFactorsIRFCum(7,:,:))';
    % sig_p(:,:,j) =  US.outBoot{1, j}.step2Joint.sig_p;
end
for j = 1:US.options.bootstrap.draws
    phi_q(j,1)      =   US.outBoot{1, j}.step2Joint.phi_q(1,1);
    phi_q(j,2)      =   US.outBoot{1, j}.step2Joint.phi_q(2,2);
    phi_q(j,3)      =   US.outBoot{1, j}.step2Joint.phi_q(3,3);
    theta(j,1)      =  US.outBoot{1, j}.step2Joint.theta(1,1); 
    theta(j,2)      =  US.outBoot{1, j}.step2Joint.theta(2,1); 
    theta(j,3)      =  US.outBoot{1, j}.step2Joint.theta(3,1); 
end
% return
for j = 1:7
    irf.US.levStd.fwd1y1y(:,j) = std(permute(irf.US.lev.fwd1y1y(:,j,:),[1 3 2])')';  %  [horizon, shocks, draw]
    irf.US.levStd.fwd1y4y(:,j) = std(permute(irf.US.lev.fwd1y4y(:,j,:),[1 3 2])')'; %  [horizon, shocks, draw]
    irf.US.levStd.fwd5y1y(:,j) = std(permute(irf.US.lev.fwd5y1y(:,j,:),[1 3 2])')'; %  [horizon, shocks, draw]
    irf.US.levStd.fwd5y5y(:,j) = std(permute(irf.US.lev.fwd5y5y(:,j,:),[1 3 2])')';  %  [horizon, shocks, draw]
    
    irf.US.levQuant.fwd1y1y(:,:,j) = quantile(permute(irf.US.lev.fwd1y1y(:,j,:),[1 3 2])', [.05 .17 .5 .83 .95])';  %  [horizon, shocks, draw]
    irf.US.levQuant.fwd1y4y(:,:,j) = quantile(permute(irf.US.lev.fwd1y4y(:,j,:),[1 3 2])', [.05 .17 .5 .83 .95])'; %  [horizon, shocks, draw]
    irf.US.levQuant.fwd5y1y(:,:,j) = quantile(permute(irf.US.lev.fwd5y1y(:,j,:),[1 3 2])', [.05 .17 .5 .83 .95])'; %  [horizon, shocks, draw]
    irf.US.levQuant.fwd5y5y(:,:,j) = quantile(permute(irf.US.lev.fwd5y5y(:,j,:),[1 3 2])', [.05 .17 .5 .83 .95])';  %  [horizon, shocks, draw]
    
    irf.US.tpStd.fwd1y1y(:,j) = std(permute(irf.US.tp.fwd1y1y(:,j,:),[1 3 2])')';  %  [horizon, shocks, draw]
    irf.US.tpStd.fwd1y4y(:,j) = std(permute(irf.US.tp.fwd1y4y(:,j,:),[1 3 2])')'; %  [horizon, shocks, draw]
    irf.US.tpStd.fwd5y1y(:,j) = std(permute(irf.US.tp.fwd5y1y(:,j,:),[1 3 2])')'; %  [horizon, shocks, draw]
    irf.US.tpStd.fwd5y5y(:,j) = std(permute(irf.US.tp.fwd5y5y(:,j,:),[1 3 2])')';  %  [horizon, shocks, draw]
    
    irf.US.tpQuant.fwd1y1y(:,:,j) = quantile(permute(irf.US.tp.fwd1y1y(:,j,:),[1 3 2])', [.05 .17 .5 .83 .95])';   %  [horizon, shocks, draw]
    irf.US.tpQuant.fwd1y4y(:,:,j) = quantile(permute(irf.US.tp.fwd1y4y(:,j,:),[1 3 2])', [.05 .17 .5 .83 .95])';  %  [horizon, shocks, draw]
    irf.US.tpQuant.fwd5y1y(:,:,j) = quantile(permute(irf.US.tp.fwd5y1y(:,j,:),[1 3 2])', [.05 .17 .5 .83 .95])';  %  [horizon, shocks, draw]
    irf.US.tpQuant.fwd5y5y(:,:,j) = quantile(permute(irf.US.tp.fwd5y5y(:,j,:),[1 3 2])', [.05 .17 .5 .83 .95])';   %  [horizon, shocks, draw]

    irf.US.ecStd.fwd1y1y(:,j) = std(permute(irf.US.ec.fwd1y1y(:,j,:),[1 3 2])')';  %  [horizon, shocks, draw]
    irf.US.ecStd.fwd1y4y(:,j) = std(permute(irf.US.ec.fwd1y4y(:,j,:),[1 3 2])')'; %  [horizon, shocks, draw]
    irf.US.ecStd.fwd5y1y(:,j) = std(permute(irf.US.ec.fwd5y1y(:,j,:),[1 3 2])')'; %  [horizon, shocks, draw]
    irf.US.ecStd.fwd5y5y(:,j) = std(permute(irf.US.ec.fwd5y5y(:,j,:),[1 3 2])')';  %  [horizon, shocks, draw]

    irf.US.ecQuant.fwd1y1y(:,:,j) = quantile(permute(irf.US.ec.fwd1y1y(:,j,:),[1 3 2])', [.05 .17 .5 .83 .95])';  %  [horizon, shocks, draw]
    irf.US.ecQuant.fwd1y4y(:,:,j) = quantile(permute(irf.US.ec.fwd1y4y(:,j,:),[1 3 2])', [.05 .17 .5 .83 .95])'; %  [horizon, shocks, draw]
    irf.US.ecQuant.fwd5y1y(:,:,j) = quantile(permute(irf.US.ec.fwd5y1y(:,j,:),[1 3 2])', [.05 .17 .5 .83 .95])'; %  [horizon, shocks, draw]
    irf.US.ecQuant.fwd5y5y(:,:,j) = quantile(permute(irf.US.ec.fwd5y5y(:,j,:),[1 3 2])', [.05 .17 .5 .83 .95])';  %  [horizon, shocks, draw]


    irf.US.levStd.supply(:,j) = std(permute(irf.US.lev.supply(:,j,:),[1 3 2])')';
    irf.US.levStd.demand(:,j) = std(permute(irf.US.lev.demand(:,j,:),[1 3 2])')';
    irf.US.levStd.speculation(:,j) = std(permute(irf.US.lev.speculation(:,j,:),[1 3 2])')';
    irf.US.levStd.inventory(:,j) = std(permute(irf.US.lev.inventory(:,j,:),[1 3 2])')';

    irf.US.levStd.pc1(:,j) = std(permute(irf.US.lev.pc1(:,j,:),[1 3 2])')';
    irf.US.levStd.pc2(:,j) = std(permute(irf.US.lev.pc2(:,j,:),[1 3 2])')';
    irf.US.levStd.pc3(:,j) = std(permute(irf.US.lev.pc3(:,j,:),[1 3 2])')';

end

irf.US.levMode.fwd1y1y = squeeze(mode.US.varAnalysis.Fw1y.yieldsIRF(2,:,:))';  %  [horizon, shocks, draw]
irf.US.levMode.fwd1y4y = squeeze(mode.US.varAnalysis.Fw1y.yieldsIRF(5,:,:))';  %  [horizon, shocks, draw]
irf.US.levMode.fwd5y1y = squeeze(mode.US.varAnalysis.Fw5y.yieldsIRF(6,:,:))';  %  [horizon, shocks, draw]
irf.US.levMode.fwd5y5y = squeeze(mode.US.varAnalysis.Fw5y.yieldsIRF(10,:,:))';  %  [horizon, shocks, draw]

irf.US.ecMode.fwd1y1y = squeeze(mode.US.varAnalysis.Fw1yEC.yieldsIRF(2,:,:))';  %  [horizon, shocks, draw]
irf.US.ecMode.fwd1y4y = squeeze(mode.US.varAnalysis.Fw1yEC.yieldsIRF(5,:,:))';  %  [horizon, shocks, draw]
irf.US.ecMode.fwd5y1y = squeeze(mode.US.varAnalysis.Fw5yEC.yieldsIRF(6,:,:))';  %  [horizon, shocks, draw]
irf.US.ecMode.fwd5y5y = squeeze(mode.US.varAnalysis.Fw5yEC.yieldsIRF(10,:,:))';  %  [horizon, shocks, draw]

irf.US.tpMode.fwd1y1y = squeeze(mode.US.varAnalysis.Fw1yTP.yieldsIRF(2,:,:))';  %  [horizon, shocks, draw]
irf.US.tpMode.fwd1y4y = squeeze(mode.US.varAnalysis.Fw1yTP.yieldsIRF(5,:,:))';  %  [horizon, shocks, draw]
irf.US.tpMode.fwd5y1y = squeeze(mode.US.varAnalysis.Fw5yTP.yieldsIRF(6,:,:))';  %  [horizon, shocks, draw]
irf.US.tpMode.fwd5y5y = squeeze(mode.US.varAnalysis.Fw5yTP.yieldsIRF(10,:,:))';  %  [horizon, shocks, draw]
    
irf.US.levMode.supply = squeeze(mode.US.varAnalysis.Fw1yTP.riskFactorsIRFCum(4,:,:))';
irf.US.levMode.demand = squeeze(mode.US.varAnalysis.Fw1yTP.riskFactorsIRFCum(5,:,:))';
irf.US.levMode.speculation = squeeze(mode.US.varAnalysis.Fw1yTP.riskFactorsIRFCum(6,:,:))';
irf.US.levMode.inventory = squeeze(mode.US.varAnalysis.Fw1yTP.riskFactorsIRFCum(7,:,:))';

irf.US.levMode.pc1 = squeeze(mode.US.varAnalysis.Fw1yTP.riskFactorsIRFCum(1,:,:))';
irf.US.levMode.pc2 = squeeze(mode.US.varAnalysis.Fw1yTP.riskFactorsIRFCum(2,:,:))';
irf.US.levMode.pc3 = squeeze(mode.US.varAnalysis.Fw1yTP.riskFactorsIRFCum(3,:,:))';

nFwd = 4;       % Number of Forward rates/country
nSub = 3;       % Number of Sublplots/Forward rates/country
nShocks = 4;    % Number of shocks
innov = {'PCs', 'Supply', 'Demand', 'Speculation', 'Inventory'}; 
fwdName = {'fwd1y1y','fwd1y4y','fwd5y1y','fwd5y5y'}; 
subName = {'lev','ec','tp'};
for j = 1:nFwd
    graphsTitle =  [c{1},'Quant',fwdName{j}];
    figure2save = figure('Name',graphsTitle,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
    k = 1; 
    for jj = 1:nSub
        for jjj = 1:nShocks
            y = irf.US.([subName{jj},'Quant']).(fwdName{j})(:,3,3+jjj);
            subplot1 = subplot(nSub,nShocks,k,'Parent',figure2save);
            plot(1:24,y','LineWidth',3,'LineStyle','-','Color','k')
            hold on
            yUp = irf.US.([subName{jj},'Quant']).(fwdName{j})(:,4,3+jjj);
            subplot1 = subplot(nSub,nShocks,k,'Parent',figure2save);
            plot(1:24,yUp','LineWidth',2,'LineStyle',':','Color','r')
            hold on
            yDw = irf.US.([subName{jj},'Quant']).(fwdName{j})(:,2,3+jjj);
            subplot1 = subplot(nSub,nShocks,k,'Parent',figure2save);
            plot(1:24,yDw','LineWidth',2,'LineStyle',':','Color','r')
            k = k+1; 
            xlim([1 24])
           hold off
         end
    end
    % legend(innov,'Orientation','horizontal','Location','best', 'FontSize',18)
end


nFwd = 4;       % Number of Forward rates/country
nSub = 3;       % Number of Sublplots/Forward rates/country
nShocks = 3;    % Number of shocks
innov = {'PCs', 'Supply', 'Demand', 'Speculation', 'Inventory'}; 
fwdName = {'fwd1y1y','fwd1y4y','fwd5y1y','fwd5y5y'}; 
subName = {'lev','ec','tp'};
for j = 1:nFwd
    graphsTitle =  [c{1},fwdName{j}];
    figure2save = figure('Name',graphsTitle,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
    k = 1; 
    for jj = 1:nSub
        for jjj = 1:nShocks
            y = irf.US.([subName{jj},'Mode']).(fwdName{j})(:,3+jjj);
            subplot1 = subplot(nSub,nShocks,k,'Parent',figure2save);
            plot(1:24,y','LineWidth',3,'LineStyle','-','Color','k')
            hold on
            yUp = y + 1.64*irf.US.([subName{jj},'Std']).(fwdName{j})(:,3+jjj);
            % yUp = y + 1.0*irf.US.([subName{jj},'Std']).(fwdName{j})(:,3+jjj);
            subplot1 = subplot(nSub,nShocks,k,'Parent',figure2save);
            plot(1:24,yUp','LineWidth',2,'LineStyle',':','Color','r')
            hold on
            yDw = y - 1.64*irf.US.([subName{jj},'Std']).(fwdName{j})(:,3+jjj);
            % yDw = y - 1.0*irf.US.([subName{jj},'Std']).(fwdName{j})(:,3+jjj);
            subplot1 = subplot(nSub,nShocks,k,'Parent',figure2save);
            plot(1:24,yDw','LineWidth',2,'LineStyle',':','Color','r')
            title([innov{jjj+1}, ' sh.'],'FontSize',20);
            set(subplot1,'FontSize',20);
            k = k+1;
            xlim([1 24])
            if jjj==1 % Create ylabel
                ylabel(fwdName{j});
            end
            if jj==3 % Create ylabel
                xlabel('horizons');
            end
            hold off
        end
    end
    saveas(figure2save,[nameDirectory,'/',graphsTitle,'.fig'])
    saveas(figure2save,[nameDirectory,'/',graphsTitle,'.jpg'])

    % legend(innov,'Orientation','horizontal','Location','best', 'FontSize',18)
end


return

graphsTitle =  ['BH'];
figure2save = figure('Name',graphsTitle,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
k = 1;
shockname = {'supply', 'demand', 'speculation', 'inventory'}; 
for jjj = 1:4
    for jj = 1:4
        y = irf.US.levMode.(shockname{jj})(:,3+jjj);
        if jjj ==1
            y = -y;
        end
        subplot1 = subplot(4,4,k,'Parent',figure2save);
        plot(1:24,y','LineWidth',3,'LineStyle','-','Color','k')
        hold on
        yUp = y + 2*irf.US.levStd.(shockname{jj})(:,3+jjj);
        if jjj ==1
            yUp = y - 2*irf.US.levStd.(shockname{jj})(:,3+jjj);
        end
        subplot1 = subplot(4,4,k,'Parent',figure2save);
        plot(1:24,yUp','LineWidth',2,'LineStyle',':','Color','r')
        hold on
        yDw = y - 2*irf.US.levStd.(shockname{jj})(:,3+jjj);
        if jjj ==1
            yDw = y + 2*irf.US.levStd.(shockname{jj})(:,3+jjj);
        end
        subplot1 = subplot(4,4,k,'Parent',figure2save);
        plot(1:24,yDw','LineWidth',2,'LineStyle',':','Color','r')
        hold on
        plot(1:24,0*yDw','LineWidth',1,'LineStyle','-','Color','b')

        k = k+1;
        if jj == 1
            ylim([-1 2])
        elseif jj == 2
            if jjj == 2
                ylim([-.4 3])
            else
                ylim([-.4 .2])
            end
        elseif jj == 3
            ylim([-0.5 10])
        else
            ylim([-1 1])
        end
        xlim([1 24])
        hold off
    end
end

graphsTitle =  ['BH'];
figure2save = figure('Name',graphsTitle,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
k = 1;
shockname = {'pc1', 'pc2', 'pc3'}; 
for jjj = 1:4
    for jj = 1:3
        y = irf.US.levMode.(shockname{jj})(:,3+jjj);
        if jjj ==1
            y = -y;
        end
        subplot1 = subplot(4,3,k,'Parent',figure2save);
        plot(1:24,y','LineWidth',3,'LineStyle','-','Color','k')
        hold on
        yUp = y + 2*irf.US.levStd.(shockname{jj})(:,3+jjj);
        if jjj ==1
            yUp = y - 2*irf.US.levStd.(shockname{jj})(:,3+jjj);
        end
        subplot1 = subplot(4,3,k,'Parent',figure2save);
        plot(1:24,yUp','LineWidth',2,'LineStyle',':','Color','r')
        hold on
        yDw = y - 2*irf.US.levStd.(shockname{jj})(:,3+jjj);
        if jjj ==1
            yDw = y + 2*irf.US.levStd.(shockname{jj})(:,3+jjj);
        end
        subplot1 = subplot(4,3,k,'Parent',figure2save);
        plot(1:24,yDw','LineWidth',2,'LineStyle',':','Color','r')
        hold on
        plot(1:24,0*yDw','LineWidth',1,'LineStyle','-','Color','b')

        k = k+1;
        xlim([1 24])
        hold off
    end
end


% [irf.US.levmode.fwd1y1y(:,4)-2*sdtv irf.US.levmode.fwd1y1y(:,4) irf.US.levmode.fwd1y1y(:,4)+2*sdtv]


