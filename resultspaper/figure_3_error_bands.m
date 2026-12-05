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
% [out.step2Joint.loadings, out.analysis] = outputconstruction(data.sp_unsp,data.sp,data.ylds,data.scenar.path,data.scenar.shock,out,options);

% outputconstructionboot(riskFactors,sp,y,future_paths,future_shocks,in,options)
modelname = ['International',num2str(models(5)),'Priors',priors_type,'MaxMat',num2str(models(3)),'Lags',num2str(options.mdl.nlunsp)];
for jCountry = 1:2
    sp_unsp     = all_output.(options.nm.ts{jCountry}).(modelname).data.sp_unsp;
    sp          = all_output.(options.nm.ts{jCountry}).(modelname).data.sp;
    ylds        = all_output.(options.nm.ts{jCountry}).(modelname).data.ylds;
    yyy         = all_output.(options.nm.ts{jCountry}).(modelname).data.sp_unsp; %yieldsHistDecomp
    jOutAll     = all_output.(options.nm.ts{jjj}).(options.modelname);
    jOptions    = all_output.(options.nm.ts{jCountry}).(modelname).options;
    jOutAll.analysis = [];
    jOutAll.outbootstraaps = [];
    jOutAll.outboot = [];
    jOutAll.data = [];
    jOutAll.factors = [];
    j = 0;
    if jCountry == 1
        for boot = 1:1000
            if all_output.US.International2PriorsTightMaxMat30Lags3.outbootstraaps.wi01{1, boot}.step2Joint.theta(9)<-1
                j = j+1;
                wi01US{1, j} = all_output.US.International2PriorsTightMaxMat30Lags3.outbootstraaps.wi01{1, boot};
            end
            if j == 500
                break
            end
        end
        nBootUS = j;
        nBoot = nBootUS;
        all_output.(options.nm.ts{jCountry}).(modelname).outbootstraaps.wi01 = wi01US;
    else
        for boot = 1:1000
            if all_output.EA.International2PriorsTightMaxMat30Lags3.outbootstraaps.wi01{1, boot}.step2Joint.theta(9)<-1
                j = j+1;
                wi01EA{1, j} = all_output.EA.International2PriorsTightMaxMat30Lags3.outbootstraaps.wi01{1, boot};
            
            end
            if j == 500
            break
            end
        end
        nBootEA = j;
        nBoot = nBootEA;
        all_output.(options.nm.ts{jCountry}).(modelname).outbootstraaps.wi01 = wi01EA;
        % nBoot = 1000;R
    end
    jBoot =  all_output.(options.nm.ts{jCountry}).(modelname).outbootstraaps.wi01;

    jOptions.simul.wantHistDecomp = 1;
    Y = all_output.(options.nm.ts{jCountry}).(options.modelname).step1VAR.coint.y;
    all_output.(options.nm.ts{jCountry}).(options.modelname).step1VAR.coint.modSpec.draws = 1;
    parfor boot = 1:nBoot

        jOut{boot} = jOutAll;
        jOut{boot}.step1VAR =  jBoot{1, boot}.step1VAR;
        jOut{boot}.step2Joint = jBoot{1, boot}.step2Joint; 
        % jOut{boot}.step2Joint.theta = all_output.(options.nm.ts{jCountry}).(options.modelname).step2Joint.theta;
        % jOut{boot}.step2Joint.rho_0 = all_output.(options.nm.ts{jCountry}).(options.modelname).step2Joint.rho_0;
        % jOut{boot}.step2Joint.phi_q = all_output.(options.nm.ts{jCountry}).(options.modelname).step2Joint.phi_q;
        % jOut{boot}.step2Joint.sig_q = all_output.(options.nm.ts{jCountry}).(options.modelname).step2Joint.sig_q;
        jOutAnalitical_bkw=lnposteriorcointegrationbootstraap(all_output.(options.nm.ts{jCountry}).(options.modelname).outbootstraaps.wi01{1, boot}.step1Joint.theta,...
            all_output.(options.nm.ts{jCountry}).(options.modelname).step1VAR.coint.parVector.vec.bayes,...
            all_output.(options.nm.ts{jCountry}).(options.modelname).step1VAR.coint.parVector.vec.full, ...
            all_output.(options.nm.ts{jCountry}).(options.modelname).step1VAR.coint.parVector.vec.trsf,...
            all_output.(options.nm.ts{jCountry}).(options.modelname).step1VAR.coint.parVector.vec.est2full, ...
            all_output.(options.nm.ts{jCountry}).(options.modelname).step1VAR.coint.parVector.dim,...
            all_output.(options.nm.ts{jCountry}).(options.modelname).step1VAR.coint.parVector.full,...
            all_output.(options.nm.ts{jCountry}).(options.modelname).step1VAR.coint.modSpec,Y);
        X_smooth1(:,boot)    = [jOutAnalitical_bkw.X_smooth(1,1:end)']  ;
        X_smooth2(:,boot)    = [jOutAnalitical_bkw.X_smooth(2,1:end)']  ;
        [jLoadings{boot}, jAnalysis{boot}] = ...
            outputconstructionboot([sp_unsp(:,1:end-2) X_smooth1(:,boot) X_smooth2(:,boot)],sp,ylds,[],[],jOut{boot},jOptions);
        % [jLoadings{boot}, jAnalysis{boot}] = ...
        %     outputconstructionboot([sp_unsp(:,1:end)],sp,ylds,[],[],jOut{boot},jOptions);

        % jOutAnalitical_bkw{boot}=lnposteriorcointegrationbootstraap(out.outbootstraaps.wi01{1, boot}.step1Joint.theta,...
        %     out.step1VAR.coint.parVector.vec.bayes, out.step1VAR.coint.parVector.vec.full, ...
        %     out.step1VAR.coint.parVector.vec.trsf,out.step1VAR.coint.parVector.vec.est2full, ...
        %     out.step1VAR.coint.parVector.dim,out.step1VAR.coint.parVector.full,out.step1VAR.coint.modSpec,Y);
        boot
    end  
    analysis.(options.nm.ts{jCountry}) = jAnalysis;
end
clear jOut  

clear mu phi  jOut jAnalysis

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
titlesA = {'A: US 2-Year ILS EC and IRP','B: EA 2-Year ILS EC and IRP',...
    'B: US 10Yr stochastic comp.','F: EA 10Yr stochastic comp.',...
    'C: US 10Yr deterministic comp.','G: EA 10Yr deterministic comp.',...
    'D: US 10Yr deterministic comp. (Latent)','H: EA 10Yr deterministic comp. (Latent)'};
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
for jCountry = 1
    for jDecType = 1:nDec
        for jjjjj = 1:nMat
            for jjj=1:1%numel(options.nm.ts)
                for jj = 1:numel(options.mdl.n_extra_macro)
                    for j=1:numel(options.mdl.nsrf_bestRating)
                        %                         subplot1 = subplot(nCountries,nDec,jDecType+(jCountry-1)*nDec,'Parent',figure2save);
                        jjjj = 1;
                        modelname = ['International',num2str(models(5)),'Priors',priors_type,'MaxMat',num2str(models(3)),'Lags',num2str(options.mdl.nlunsp)];

                        
                        yyy = all_output.(options.nm.ts{jCountry}).(modelname).analysis.varAnalysis.EC.lev{1, 1}.yieldsHistDetComp(matSelection{jjjjj},:,:); %yieldsHistDecomp
                        yyy = permute(yyy,[3 2 1]);
                        jYyy = sum(yyy,2);
                        yyy = all_output.(options.nm.ts{jCountry}).(modelname).analysis.varAnalysis.TP.lev{1, 1}.yieldsHistDetComp(matSelection{jjjjj},:,:);
                        
                        yyy = permute(yyy,[3 2 1]);
                        jYyy = [jYyy sum(yyy,2)];
                        yyyDC = jYyy; 
                        yyy = jYyy;
                        
                        yyy = all_output.(options.nm.ts{jCountry}).(modelname).analysis.varAnalysis.EC.lev{1, 1}.yieldsHistDecomp(matSelection{jjjjj},:,:); %yieldsHistDecomp
                        yyy = permute(yyy,[3 2 1]);
                        jYyy = sum(yyy,2);
                        yyy = all_output.(options.nm.ts{jCountry}).(modelname).analysis.varAnalysis.TP.lev{1, 1}.yieldsHistDecomp(matSelection{jjjjj},:,:);
                        yyy = permute(yyy,[3 2 1]);
                        jYyy = [jYyy sum(yyy,2)];
                        yyySC = jYyy;
                        for boot = 1:nBootUS
                            byyy = analysis.(options.nm.ts{jCountry}){1, boot}.varAnalysis.EC.lev{1, 1}.yieldsHistDetComp(matSelection{jjjjj},:,:); %yieldsHistDecomp
                            byyy = permute(byyy,[3 2 1]);
                            jbYyy = sum(byyy,2);
                            byyy = analysis.(options.nm.ts{jCountry}){1, boot}.varAnalysis.TP.lev{1, 1}.yieldsHistDetComp(matSelection{jjjjj},:,:);

                            byyy = permute(byyy,[3 2 1]);
                            jbYyy = [jbYyy sum(byyy,2)];
                            byyyDC(:,:,boot) = jbYyy;

                            byyy = analysis.(options.nm.ts{jCountry}){1, boot}.varAnalysis.EC.lev{1, 1}.yieldsHistDecomp(matSelection{jjjjj},:,:); %yieldsHistDecomp
                            byyy = permute(byyy,[3 2 1]);
                            jbYyy = sum(byyy,2);
                            byyy = analysis.(options.nm.ts{jCountry}){1, boot}.varAnalysis.TP.lev{1, 1}.yieldsHistDecomp(matSelection{jjjjj},:,:);
                            byyy = permute(byyy,[3 2 1]);
                            jbYyy = [jbYyy sum(byyy,2)];
                            byyySC(:,:,boot) = jbYyy;
                            jbYyy = []; 
                        end
                         bEC = permute(byyySC(:,1,:) + byyyDC(:,1,:),[1 3 2]);
                         bTP = permute(byyySC(:,2,:) + byyyDC(:,2,:),[1 3 2]);
                         qEC(:,1) = yyyDC(:,1)+yyySC(:,1) - 2*std(bEC,0,2); 
                         qEC(:,2) = yyyDC(:,1)+yyySC(:,1) + 2*std(bEC,0,2); 
                         % qEC =  quantile(bEC',[.025 .975])';
                         % qTP =  quantile(bTP',[.025 .975])';
                         qTP(:,1) = yyyDC(:,2)+yyySC(:,2) - 2*std(bTP,0,2); 
                         qTP(:,2) = yyyDC(:,2)+yyySC(:,2) + 2*std(bTP,0,2); 
                         quant.(options.nm.ts{jCountry}).EC = qEC;
                         quant.(options.nm.ts{jCountry}).TP = qTP;
                         
                        subplot1 = subplot(2,1,1,'Parent',figure2save);
                        
                        hold on
                        x = 2005 + (options.mdl.nlunsp(jjjj))/12 : 1/12: 2005 + (options.mdl.nlunsp(jjjj)-1)/12+ size(yyySC',2)/12;
                        plot(x',yyyDC(:,1)'+yyySC(:,1)','LineWidth',3,'LineStyle','-','Color','b')
                        hold on
                        plot(x',yyyDC(:,2)'+yyySC(:,2)','LineWidth',3,'LineStyle','-','Color','k')
                        hold on
                        plot(x',sum(yyySC,2)'+sum(yyyDC,2)','LineWidth',3,'LineStyle',':','Color','r')
                        %                         ContribChart(yyy,x','area',facecolors)
                        hold on
                        quant.(options.nm.ts{jCountry}).EC = qEC; 
                        quant.(options.nm.ts{jCountry}).TP = qTP; 
                        jbfill(x,qEC(:,1)',qEC(:,end)','b','k',0,.15);
                        hold on,
                        jbfill(x,qTP(:,1)',qTP(:,end)','k','k',0,.15);
                        hold on
                        title([titlesA{1}],'FontSize',30);
                        set(subplot1,'FontSize',30);
                        xlim([2005+options.mdl.nlunsp(jjjj)/12, 2023+7/12])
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
                        modelname = ['International',num2str(models(5)),'Priors',priors_type,'MaxMat',num2str(models(3)),'Lags',num2str(options.mdl.nlunsp)];

                        
                        hold on
                        
                        yyy = all_output.(options.nm.ts{jCountry}).(modelname).analysis.varAnalysis.EC.lev{1, 1}.yieldsHistDetComp(matSelection{jjjjj},:,:); %yieldsHistDecomp
                        yyy = permute(yyy,[3 2 1]);
                        jYyy = sum(yyy,2);

                        yyy = all_output.(options.nm.ts{jCountry}).(modelname).analysis.varAnalysis.TP.lev{1, 1}.yieldsHistDetComp(matSelection{jjjjj},:,:);
                        yyy = permute(yyy,[3 2 1]);
                        jYyy = [jYyy sum(yyy,2)];
                        yyyDC = jYyy;  
                        yyy = jYyy;
                        
                        yyy = all_output.(options.nm.ts{jCountry}).(modelname).analysis.varAnalysis.EC.lev{1, 1}.yieldsHistDecomp(matSelection{jjjjj},:,:); %yieldsHistDecomp
                        
                        yyy = permute(yyy,[3 2 1]);
                        jYyy = sum(yyy,2);
                        yyy = all_output.(options.nm.ts{jCountry}).(modelname).analysis.varAnalysis.TP.lev{1, 1}.yieldsHistDecomp(matSelection{jjjjj},:,:);
                        
                        yyy = permute(yyy,[3 2 1]);
                        jYyy = [jYyy sum(yyy,2)];
                        yyySC = jYyy;
                        yyy = jYyy;
                           for boot = 1:nBootEA
                            byyy = analysis.(options.nm.ts{jCountry}){1, boot}.varAnalysis.EC.lev{1, 1}.yieldsHistDetComp(matSelection{jjjjj},:,:); %yieldsHistDecomp
                            byyy = permute(byyy,[3 2 1]);
                            jbYyy = sum(byyy,2);
                            byyy = analysis.(options.nm.ts{jCountry}){1, boot}.varAnalysis.TP.lev{1, 1}.yieldsHistDetComp(matSelection{jjjjj},:,:);

                            byyy = permute(byyy,[3 2 1]);
                            jbYyy = [jbYyy sum(byyy,2)];
                            byyyDC(:,:,boot) = jbYyy;

                            byyy = analysis.(options.nm.ts{jCountry}){1, boot}.varAnalysis.EC.lev{1, 1}.yieldsHistDecomp(matSelection{jjjjj},:,:); %yieldsHistDecomp
                            byyy = permute(byyy,[3 2 1]);
                            jbYyy = sum(byyy,2);
                            byyy = analysis.(options.nm.ts{jCountry}){1, boot}.varAnalysis.TP.lev{1, 1}.yieldsHistDecomp(matSelection{jjjjj},:,:);
                            byyy = permute(byyy,[3 2 1]);
                            jbYyy = [jbYyy sum(byyy,2)];
                            byyySC(:,:,boot) = jbYyy;
                            jbYyy = []; 
                        end
                         bEC = permute(byyySC(:,1,:) + byyyDC(:,1,:),[1 3 2]);
                         bTP = permute(byyySC(:,2,:) + byyyDC(:,2,:),[1 3 2]);
                         
                         qEC(:,1) = yyyDC(:,1)+yyySC(:,1) - 2*std(bEC,0,2); 
                         qEC(:,2) = yyyDC(:,1)+yyySC(:,1) + 2*std(bEC,0,2); 
                         % qEC =  quantile(bEC',[.025 .975])';
                         % qTP =  quantile(bTP',[.025 .975])';
                         qTP(:,1) = yyyDC(:,2)+yyySC(:,2) - 2*std(bTP,0,2); 
                         qTP(:,2) = yyyDC(:,2)+yyySC(:,2) + 2*std(bTP,0,2); 
                         quant.(options.nm.ts{jCountry}).EC = qEC;
                         quant.(options.nm.ts{jCountry}).TP = qTP;

                        subplot1 = subplot(2,1,2,'Parent',figure2save);
                        
                        hold on
                        x = 2005 + (options.mdl.nlunsp(jjjj))/12 : 1/12: 2005 + (options.mdl.nlunsp(jjjj)-1)/12+ size(yyySC',2)/12;
                        plot(x',yyyDC(:,1)'+yyySC(:,1)','LineWidth',3,'LineStyle','-','Color','b')
                        hold on
                        plot(x',yyyDC(:,2)'+yyySC(:,2)','LineWidth',3,'LineStyle','-','Color','k')
                        hold on
                        plot(x',sum(yyySC,2)'+sum(yyyDC,2)','LineWidth',3,'LineStyle',':','Color','r')
%                         ContribChart(yyy,x','area',facecolors)
                        hold on
                        jbfill(x,qEC(:,1)',qEC(:,end)','b','k',0,.15);
                        hold on,
                        jbfill(x,qTP(:,1)',qTP(:,end)','k','k',0,.15);
                        hold on
                        title([titlesA{2}],'FontSize',30);
                        set(subplot1,'FontSize',30);
                        xlim([2005+options.mdl.nlunsp(jjjj)/12, 2023+7/12])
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
return
summary = [min(T{:,2:end}); max(T{:,2:end}); mean(T{:,2:end}); std(T{:,2:end}); ...
    min(T{1:202,2:end}); max(T{1:202,2:end}); mean(T{1:202,2:end}); std(T{1:202,2:end}); 
    correl];

summary = array2table(summary);
summary.Properties.VariableNames{1} = 'EA EC'; 
summary.Properties.VariableNames{1} = 'EA EC'; 
summary.Properties.VariableNames{2} = 'EA TP'; 
summary.Properties.VariableNames{3} = 'US EC'; 
summary.Properties.VariableNames{4} = 'US TP';
rows = {'min';'max';'mean';'std';'min_sub';'max_sub';'mean_sub';'std_sub';'autocorr'}; 
summary = addvars(summary,rows,'Before','EA EC');