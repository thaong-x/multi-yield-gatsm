clear
clc
close all
cd ../
addpath(genpath('directories'))
options.nm.ts{1} = 'US';
options.nm.ts{2} = 'EA';
%options.nm.ts{3} = 'UK';
models(3) = 30; 
models(5) = 2;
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

                % options.modelname = [options.mdl.block_order,'_pc',num2str(options.mdl.nsrf_bestRating(j) ),'_extra_factors',num2str(options.mdl.n_extra_macro(jj)),'_lags',num2str(options.mdl.nlunsp(jjjj))];
                % options.est.resultsDirectory = [pwd,['/estimation/',options.nm.ts{jjj},'/',options.modelname]]; % directory where to store the estimation results
                % options.fig.figureDirectory  = options.est.resultsDirectory; %[options.est.resultsDirectory,['/',options.nm.ts{1}]]; % directory where to save figures
                % load([options.est.resultsDirectory,'/',options.nm.ts{jjj},'.mat'])
                mu = out.step1VAR.coint.prms.mu(1:end-2,1); 
                phi = out.step1VAR.coint.prms.phi(1:end-2,1:end-2); 
                out.step1VAR.coint.prms.mu_lr = inv(eye(size(mu,1))-phi)*mu;
                out.analysis.varAnalysis.ILS.lev=out.analysis.varAnalysis.lev;
                out.analysis.ILS.lev = out.analysis.yields_fit.lev;
                out.analysis.varAnalysis.RP.lev = out.analysis.varAnalysis.riskPremia.lev;
                out.analysis.varAnalysis.FWTP.lev = out.analysis.varAnalysis.FWTP.lev; 
                all_output.(options.nm.ts{jjj}).(options.modelname) = out; 
            end
        end
    end
end



clear mu phi
%% Realized and expected excess returns
mat = [10];
hor = [3 12 60 120];

vdY.US = all_output.US.(options.modelname).analysis.varAnalysis.lev{1, 1}.yieldsVarDecomp(mat,:,hor);
vdEc.US = all_output.US.(options.modelname).analysis.varAnalysis.EC.lev{1, 1}.yieldsVarDecomp(mat,:,hor);
vdTP.US =  all_output.US.(options.modelname).analysis.varAnalysis.TP.lev{1, 1}.yieldsVarDecomp(mat,:,hor);
vdRP.US = all_output.US.(options.modelname).analysis.varAnalysis.FWTP.lev{1, 1}.yieldsVarDecomp(mat,:,hor);

vdY.EA = all_output.EA.(options.modelname).analysis.varAnalysis.lev{1, 1}.yieldsVarDecomp(mat,:,hor);
vdEc.EA = all_output.EA.(options.modelname).analysis.varAnalysis.EC.lev{1, 1}.yieldsVarDecomp(mat,:,hor);
vdTP.EA =  all_output.EA.(options.modelname).analysis.varAnalysis.TP.lev{1, 1}.yieldsVarDecomp(mat,:,hor);
vdRP.EA = all_output.EA.(options.modelname).analysis.varAnalysis.FWTP.lev{1, 1}.yieldsVarDecomp(mat,:,hor);
vdY.US = permute(vdY.US,[3 2 1]); 
vdEc.US = permute(vdEc.US,[3 2 1]); 
vdTP.US = permute(vdTP.US,[3 2 1]); 
vdRP.US = permute(vdRP.US,[3 2 1]); 
vdY.EA = permute(vdY.EA,[3 2 1]); 
vdEc.EA = permute(vdEc.EA,[3 2 1]); 
vdTP.EA = permute(vdTP.EA,[3 2 1]); 
vdRP.EA = permute(vdRP.EA,[3 2 1]); 

vdGroupY.US = [sum(vdY.US(:,[1:3],:),2) sum(vdY.US(:,[4:5],:),2) sum(vdY.US(:,[6:8],:),2) sum(vdY.US(:,[9:10],:),2)]; 
vdGroupEc.US = [sum(vdEc.US(:,[1:3],:),2) sum(vdEc.US(:,[4:5],:),2) sum(vdEc.US(:,[6:8],:),2) sum(vdEc.US(:,[9:10],:),2)]; 
vdGroupTP.US = [sum(vdTP.US(:,[1:3],:),2) sum(vdTP.US(:,[4:5],:),2) sum(vdTP.US(:,[6:8],:),2) sum(vdTP.US(:,[9:10],:),2)]; 
vdGroupRP.US = [sum(vdRP.US(:,[1:3],:),2) sum(vdRP.US(:,[4:5],:),2) sum(vdRP.US(:,[6:8],:),2) sum(vdRP.US(:,[9:10],:),2)]; 

vdGroupY.EA = [sum(vdY.EA(:,[1:3],:),2) sum(vdY.EA(:,[4:5],:),2) sum(vdY.EA(:,[6:8],:),2) sum(vdY.EA(:,[9:10],:),2)]; 
vdGroupEc.EA = [sum(vdEc.EA(:,[1:3],:),2) sum(vdEc.EA(:,[4:5],:),2) sum(vdEc.EA(:,[6:8],:),2) sum(vdEc.EA(:,[9:10],:),2)]; 
vdGroupTP.EA = [sum(vdTP.EA(:,[1:3],:),2) sum(vdTP.EA(:,[4:5],:),2) sum(vdTP.EA(:,[6:8],:),2) sum(vdTP.EA(:,[9:10],:),2)]; 
vdGroupRP.EA = [sum(vdRP.EA(:,[1:3],:),2) sum(vdRP.EA(:,[4:5],:),2) sum(vdRP.EA(:,[6:8],:),2) sum(vdRP.EA(:,[9:10],:),2)]; 

% vdGroupAll.US = [vdGroupY.US(:,:,1) vdGroupY.US(:,:,2) vdGroupY.US(:,:,3) ]; 
% vdGroupAll.US = [vdGroupAll.US; vdGroupEc.US(:,:,1) vdGroupEc.US(:,:,2)  vdGroupEc.US(:,:,3)]; 
% vdGroupAll.US = [vdGroupAll.US; vdGroupTP.US(:,:,1) vdGroupTP.US(:,:,2)  vdGroupTP.US(:,:,3)]; 
% vdGroupAll.US = [vdGroupAll.US; vdGroupRP.US(:,:,1) vdGroupRP.US(:,:,2)  vdGroupRP.US(:,:,3)]; 
% 
% vdGroupAll.EA = [vdGroupY.EA(:,:,1) vdGroupY.EA(:,:,2) vdGroupY.EA(:,:,3)]; 
% vdGroupAll.EA = [vdGroupAll.EA ;vdGroupEc.EA(:,:,1) vdGroupEc.EA(:,:,2) vdGroupEc.EA(:,:,3)]; 
% vdGroupAll.EA = [vdGroupAll.EA; vdGroupTP.EA(:,:,1) vdGroupTP.EA(:,:,2) vdGroupTP.EA(:,:,3)]; 
% vdGroupAll.EA = [vdGroupAll.EA; vdGroupRP.EA(:,:,1) vdGroupRP.EA(:,:,2) vdGroupRP.EA(:,:,3)]; 


vdGroupAll.US = [vdGroupY.US(:,:,1) ]; 
vdGroupAll.US = [vdGroupAll.US  vdGroupEc.US(:,:,1) ]; 
vdGroupAll.US = [vdGroupAll.US  vdGroupTP.US(:,:,1) ]; 
vdGroupAll.US = [vdGroupAll.US  vdGroupRP.US(:,:,1)]; 

vdGroupAll.EA = [vdGroupY.EA(:,:,1) ]; 
vdGroupAll.EA = [vdGroupAll.EA  vdGroupEc.EA(:,:,1)]; 
vdGroupAll.EA = [vdGroupAll.EA  vdGroupTP.EA(:,:,1) ]; 
vdGroupAll.EA = [vdGroupAll.EA  vdGroupRP.EA(:,:,1)]; 


tableGroups = [vdGroupAll.US;vdGroupAll.EA ];
% vdY.all = [vdY.US(:,:,1) vdY.EA(:,:,1);vdY.US(:,:,2) vdY.EA(:,:,2);vdY.US(:,:,3) vdY.EA(:,:,3)]; 
% vdEc.all = [vdEc.US(:,:,1) vdEc.EA(:,:,1);vdEc.US(:,:,2) vdEc.EA(:,:,2);vdEc.US(:,:,3) vdEc.EA(:,:,3)]; 
% vdTP.all = [vdTP.US(:,:,1) vdTP.EA(:,:,1);vdTP.US(:,:,2) vdTP.EA(:,:,2);vdTP.US(:,:,3) vdTP.EA(:,:,3)]; 
% vdRP.all = [vdRP.US(:,:,1) vdRP.EA(:,:,1);vdRP.US(:,:,2) vdRP.EA(:,:,2);vdRP.US(:,:,3) vdRP.EA(:,:,3)]; 
% tableAll = [vdY.all; vdEc.all; vdTP.all; vdRP.all]; 
return
