clear
clc
close all
addpath(genpath('directories'))
options.nm.ts{1} = 'US';
options.nm.ts{2} = 'EA';
%options.nm.ts{3} = 'UK';
options.mdl.nsrf_bestRating = [3];
options.mdl.n_extra_macro = [0,2];
options.mdl.nlunsp = 3;
options.mdl.tv_full_estimate =0; 
options.mdl.block_order = 'macro_first'; % 'pc_first' , 'macro_first'


for jjj = 1:numel(options.nm.ts)
    options.modelname = ['No_Block_Bootstraap_RPOptimalPC_0'];
    options.est.resultsDirectory = [pwd,['/estimation/',options.modelname]]; % directory where to store the estimation results
    options.fig.figureDirectory  = options.est.resultsDirectory; %[options.est.resultsDirectory,['/',options.nm.ts{1}]]; % directory where to save figures
    load([options.est.resultsDirectory,'/',options.nm.ts{jjj},'.mat'])
    all_output.(options.nm.ts{jjj}) = out;
end

 

options.fig.timeline = out.options.fig.timeline-1/12; 
clearvars -except all_output options
% return
% options = in.options;
% options.fig.timeline = options.fig.timeline-1/12; 
% clear out

%% Decomposition term premia and expected component


jName = 1; 
mat.yld1 = 1;
mat.yld2 = 5;
mat.yld3 = 10;
mat.fw1 =[5 5];  %  5 year forward rate in 5 Years
mat.fw2 =[1 5];  %  1 year forward rate in 5 Years 
mat.fw3 =[5 1];  %  5 year forward rate in 1 Years  
mFwd = 3; 
for jjj = 1:numel(options.nm.ts)      
    for m = 1:3
        ILS.EC.(options.nm.ts{jjj}).(['mat_',num2str(mat.(['yld',num2str(m)])(1))]) = [];
        ILS.TP.(options.nm.ts{jjj}).(['mat_',num2str(mat.(['yld',num2str(m)])(1))]) = [];
    end
    for m = 1:3
        FWR.Lev.(options.nm.ts{jjj}).(['mat_',num2str(mat.(['fw',num2str(m)])(1)),num2str(mat.(['fw',num2str(m)])(2))])= [];
        FWR.EC.(options.nm.ts{jjj}).(['mat_',num2str(mat.(['fw',num2str(m)])(1)),num2str(mat.(['fw',num2str(m)])(2))])= [];
        FWR.TP.(options.nm.ts{jjj}).(['mat_',num2str(mat.(['fw',num2str(m)])(1)),num2str(mat.(['fw',num2str(m)])(2))])= [];
    end

        for j = 1:numel(options.mdl.nsrf_bestRating)
            model_name_graps{1,jName} = ['Pc=',num2str(options.mdl.nsrf_bestRating(j))];
            model_name{1,jName} = ['Pc',num2str(options.mdl.nsrf_bestRating(j))];
            in = all_output.(options.nm.ts{jjj});
            jVar      = in.analysis.varAnalysis;
            jPrms     = in.step2Joint; 
            jLoadings = in.step2Joint.loadings;
            options_mdl = in.options.mdl;
            c = options_mdl.ord'*jPrms.c_p;
            phi = options_mdl.ord'*jPrms.phi_p*options_mdl.ord;
            sig =options_mdl.ord'*jPrms.sig_p*options_mdl.ord;
            riskFactors = in.coint.x*options_mdl.ord;
            for m = 1:3
                histdec = squeeze(permute(jVar.EC.lev{1, 1}.yieldsHistOriginal(m,:,:),[3 2 1]));
                ILS.EC.(options.nm.ts{jjj}).(['mat_',num2str(mat.(['yld',num2str(m)])(1))]) = cat(2,ILS.EC.(options.nm.ts{jjj}).(['mat_',num2str(mat.(['yld',num2str(m)])(1))]),sum(histdec,2));
                histdec = squeeze(permute(jVar.TP.lev{1, 1}.yieldsHistOriginal(m,:,:),[3 2 1]));
                ILS.TP.(options.nm.ts{jjj}).(['mat_',num2str(mat.(['yld',num2str(m)])(1))]) = cat(2,ILS.TP.(options.nm.ts{jjj}).(['mat_',num2str(mat.(['yld',num2str(m)])(1))]),sum(histdec,2));
            end 
             
            for m = 1:3 

                histdec = (sum(mat.(['fw',num2str(m)]))*squeeze(permute(jVar.lev{1, 1}.yieldsHistOriginal(sum(mat.(['fw',num2str(m)])),:,:),[3 2 1])) - ...
                    mat.(['fw',num2str(m)])(2)*squeeze(permute(jVar.lev{1, 1}.yieldsHistOriginal(mat.(['fw',num2str(m)])(2),:,:),[3 2 1])))/mat.(['fw',num2str(m)])(1);
                FWR.Lev.(options.nm.ts{jjj}).(['mat_',num2str(mat.(['fw',num2str(m)])(1)),num2str(mat.(['fw',num2str(m)])(2))]) = cat(2,FWR.Lev.(options.nm.ts{jjj}).(['mat_',num2str(mat.(['fw',num2str(m)])(1)),num2str(mat.(['fw',num2str(m)])(2))]),sum(histdec,2));
                histdec = (sum(mat.(['fw',num2str(m)]))*squeeze(permute(jVar.lev{1, 1}.yieldsHistDecomp(sum(mat.(['fw',num2str(m)])),:,:),[3 2 1])) - ...
                    mat.(['fw',num2str(m)])(2)*squeeze(permute(jVar.lev{1, 1}.yieldsHistDecomp(mat.(['fw',num2str(m)])(2),:,:),[3 2 1])))/mat.(['fw',num2str(m)])(1);
                FWR.Lev.(['dec_',model_name{1,jName}]).(options.nm.ts{jjj}).(['mat_',num2str(mat.(['fw',num2str(m)])(1)),num2str(mat.(['fw',num2str(m)])(2))]) = histdec;
                histdec = (sum(mat.(['fw',num2str(m)]))*squeeze(permute(jVar.EC.lev{1, 1}.yieldsHistOriginal(sum(mat.(['fw',num2str(m)])),:,:),[3 2 1])) - ...
                    mat.(['fw',num2str(m)])(2)*squeeze(permute(jVar.EC.lev{1, 1}.yieldsHistOriginal(mat.(['fw',num2str(m)])(2),:,:),[3 2 1])))/mat.(['fw',num2str(m)])(1);
                FWR.EC.(options.nm.ts{jjj}).(['mat_',num2str(mat.(['fw',num2str(m)])(1)),num2str(mat.(['fw',num2str(m)])(2))]) = cat(2,FWR.EC.(options.nm.ts{jjj}).(['mat_',num2str(mat.(['fw',num2str(m)])(1)),num2str(mat.(['fw',num2str(m)])(2))]),sum(histdec,2));
                histdec = (sum(mat.(['fw',num2str(m)]))*squeeze(permute(jVar.EC.lev{1, 1}.yieldsHistDecomp(sum(mat.(['fw',num2str(m)])),:,:),[3 2 1])) - ...
                    mat.(['fw',num2str(m)])(2)*squeeze(permute(jVar.EC.lev{1, 1}.yieldsHistDecomp(mat.(['fw',num2str(m)])(2),:,:),[3 2 1])))/mat.(['fw',num2str(m)])(1);
                FWR.EC.(['dec_',model_name{1,jName}]).(options.nm.ts{jjj}).(['mat_',num2str(mat.(['fw',num2str(m)])(1)),num2str(mat.(['fw',num2str(m)])(2))]) = histdec;
                histdec = (sum(mat.(['fw',num2str(m)]))*squeeze(permute(jVar.TP.lev{1, 1}.yieldsHistOriginal(sum(mat.(['fw',num2str(m)])),:,:),[3 2 1])) - ...
                    mat.(['fw',num2str(m)])(2)*squeeze(permute(jVar.TP.lev{1, 1}.yieldsHistOriginal(mat.(['fw',num2str(m)])(2),:,:),[3 2 1])))/mat.(['fw',num2str(m)])(1);
                FWR.TP.(options.nm.ts{jjj}).(['mat_',num2str(mat.(['fw',num2str(m)])(1)),num2str(mat.(['fw',num2str(m)])(2))]) = cat(2,FWR.TP.(options.nm.ts{jjj}).(['mat_',num2str(mat.(['fw',num2str(m)])(1)),num2str(mat.(['fw',num2str(m)])(2))]),sum(histdec,2));
                histdec = (sum(mat.(['fw',num2str(m)]))*squeeze(permute(jVar.TP.lev{1, 1}.yieldsHistDecomp(sum(mat.(['fw',num2str(m)])),:,:),[3 2 1])) - ...
                    mat.(['fw',num2str(m)])(2)*squeeze(permute(jVar.TP.lev{1, 1}.yieldsHistDecomp(mat.(['fw',num2str(m)])(2),:,:),[3 2 1])))/mat.(['fw',num2str(m)])(1);
                FWR.TP.(['dec_',model_name{1,jName}]).(options.nm.ts{jjj}).(['mat_',num2str(mat.(['fw',num2str(m)])(1)),num2str(mat.(['fw',num2str(m)])(2))]) = histdec;
                
                % loadings                
                FWR.Lev.(options.nm.ts{jjj}).(['mat_',num2str(mat.(['fw',num2str(m)])(1)),num2str(mat.(['fw',num2str(m)])(2)),'_loadings']).a = ...
                    (sum(mat.(['fw',num2str(m)]))*jLoadings.lev.a{1, 1}(sum(mat.(['fw',num2str(m)])),:) - ...
                    mat.(['fw',num2str(m)])(2)*jLoadings.lev.a{1, 1}(mat.(['fw',num2str(m)])(2),:))/mat.(['fw',num2str(m)])(1);
                FWR.Lev.(options.nm.ts{jjj}).(['mat_',num2str(mat.(['fw',num2str(m)])(1)),num2str(mat.(['fw',num2str(m)])(2)),'_loadings']).b = ...
                    (sum(mat.(['fw',num2str(m)]))*jLoadings.lev.b{1, 1}(sum(mat.(['fw',num2str(m)])),:) - ...
                    mat.(['fw',num2str(m)])(2)*jLoadings.lev.b{1, 1}(mat.(['fw',num2str(m)])(2),:))/mat.(['fw',num2str(m)])(1);
                FWR.Lev.(options.nm.ts{jjj}).(['mat_',num2str(mat.(['fw',num2str(m)])(1)),num2str(mat.(['fw',num2str(m)])(2)),'_loadings']).b = [FWR.Lev.(options.nm.ts{jjj}).(['mat_',num2str(mat.(['fw',num2str(m)])(1)),num2str(mat.(['fw',num2str(m)])(2)),'_loadings']).b  ...
                    zeros(1,size(jLoadings.lev.bEC{1,1},2)-size(jLoadings.lev.b{1,1},2))];                
                FWR.Lev.(options.nm.ts{jjj}).(['mat_',num2str(mat.(['fw',num2str(m)])(1)),num2str(mat.(['fw',num2str(m)])(2)),'_varanalysis']) =...
                    varanalysisnew(c,phi,sig,...
                    FWR.Lev.(options.nm.ts{jjj}).(['mat_',num2str(mat.(['fw',num2str(m)])(1)),num2str(mat.(['fw',num2str(m)])(2)),'_loadings']).a,...
                    FWR.Lev.(options.nm.ts{jjj}).(['mat_',num2str(mat.(['fw',num2str(m)])(1)),num2str(mat.(['fw',num2str(m)])(2)),'_loadings']).b,...
                    options_mdl,riskFactors);
  
                FWR.EC.(options.nm.ts{jjj}).(['mat_',num2str(mat.(['fw',num2str(m)])(1)),num2str(mat.(['fw',num2str(m)])(2)),'_loadings']).a = ...
                    (sum(mat.(['fw',num2str(m)]))*jLoadings.lev.aEC{1, 1}(sum(mat.(['fw',num2str(m)])),:) - ...
                    mat.(['fw',num2str(m)])(2)*jLoadings.lev.aEC{1, 1}(mat.(['fw',num2str(m)])(2),:))/mat.(['fw',num2str(m)])(1);
                FWR.EC.(options.nm.ts{jjj}).(['mat_',num2str(mat.(['fw',num2str(m)])(1)),num2str(mat.(['fw',num2str(m)])(2)),'_loadings']).b = ...
                    (sum(mat.(['fw',num2str(m)]))*jLoadings.lev.bEC{1, 1}(sum(mat.(['fw',num2str(m)])),:) - ...
                    mat.(['fw',num2str(m)])(2)*jLoadings.lev.bEC{1, 1}(mat.(['fw',num2str(m)])(2),:))/mat.(['fw',num2str(m)])(1);                
                
                FWR.EC.(options.nm.ts{jjj}).(['mat_',num2str(mat.(['fw',num2str(m)])(1)),num2str(mat.(['fw',num2str(m)])(2)),'_varanalysis']) =...
                    varanalysisnew(c,phi,sig,...
                    FWR.EC.(options.nm.ts{jjj}).(['mat_',num2str(mat.(['fw',num2str(m)])(1)),num2str(mat.(['fw',num2str(m)])(2)),'_loadings']).a,...
                    FWR.EC.(options.nm.ts{jjj}).(['mat_',num2str(mat.(['fw',num2str(m)])(1)),num2str(mat.(['fw',num2str(m)])(2)),'_loadings']).b,...
                    options_mdl,riskFactors);

                
                FWR.TP.(options.nm.ts{jjj}).(['mat_',num2str(mat.(['fw',num2str(m)])(1)),num2str(mat.(['fw',num2str(m)])(2)),'_loadings']).a = ...
                    (sum(mat.(['fw',num2str(m)]))*jLoadings.lev.aTP{1, 1}(sum(mat.(['fw',num2str(m)])),:) - ...
                    mat.(['fw',num2str(m)])(2)*jLoadings.lev.aTP{1, 1}(mat.(['fw',num2str(m)])(2),:))/mat.(['fw',num2str(m)])(1);
                FWR.TP.(options.nm.ts{jjj}).(['mat_',num2str(mat.(['fw',num2str(m)])(1)),num2str(mat.(['fw',num2str(m)])(2)),'_loadings']).b = ...
                    (sum(mat.(['fw',num2str(m)]))*jLoadings.lev.bTP{1, 1}(sum(mat.(['fw',num2str(m)])),:) - ...
                    mat.(['fw',num2str(m)])(2)*jLoadings.lev.bTP{1, 1}(mat.(['fw',num2str(m)])(2),:))/mat.(['fw',num2str(m)])(1);
                FWR.TP.(options.nm.ts{jjj}).(['mat_',num2str(mat.(['fw',num2str(m)])(1)),num2str(mat.(['fw',num2str(m)])(2)),'_varanalysis']) =...
                    varanalysisnew(c,phi,sig,...
                    FWR.TP.(options.nm.ts{jjj}).(['mat_',num2str(mat.(['fw',num2str(m)])(1)),num2str(mat.(['fw',num2str(m)])(2)),'_loadings']).a,...
                    FWR.TP.(options.nm.ts{jjj}).(['mat_',num2str(mat.(['fw',num2str(m)])(1)),num2str(mat.(['fw',num2str(m)])(2)),'_loadings']).b,...
                    options_mdl,riskFactors);
                
            end
            jName = jName+1; 
        end 

end
  
save results
for m = 1:3
    figureName  = [num2str(mat.(['yld',num2str(m)])(1)),'_EC_ILS'];
    figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
    for jjj = 1:numel(options.nm.ts)  
        subplotx = subplot(numel(options.nm.ts),1,jjj,'Parent',figure2save);
        plot(options.fig.timeline,[ILS.EC.(options.nm.ts{jjj}).(['mat_',num2str(mat.(['yld',num2str(m)])(1))]) ],'LineWidth',3,'Parent',subplotx);
        title([(options.nm.ts{jjj}),num2str(mat.(['yld',num2str(m)])(1)),'-Year EC']);
        set(subplotx,'FontSize',20);
    end
    legend(subplotx,model_name,'Position',[0.557811619811682 0.0385422237992003 0.3396875 0.0299442896935933],'Orientation','horizontal','FontWeight','bold','FontSize',18)
end 

% 
% for m = 1:3
%     figureName  = ['FWD:',(['mat',num2str(mat.(['fw',num2str(m)])(1)),'in',num2str(mat.(['fw',num2str(m)])(2))])];
%     figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
%     for jjj = 1:numel(options.nm.ts)  
%         subplotx = subplot(numel(options.nm.ts),1,jjj,'Parent',figure2save);
%         plot(options.fig.timeline,[FWR.Lev.(options.nm.ts{jjj}).(['mat_',num2str(mat.(['fw',num2str(m)])(1)),num2str(mat.(['fw',num2str(m)])(2))]) ],'LineWidth',3,'Parent',subplotx);
%         title([(options.nm.ts{jjj}),figureName]);
%         set(subplotx,'FontSize',20);
%     end
%     legend(subplotx,model_name,'Position',[0.557811619811682 0.0385422237992003 0.3396875 0.0299442896935933],'Orientation','horizontal','FontWeight','bold','FontSize',18)
%     saveas(figure2save,[figureName,'.jpg'])
%     
% end
dec_type{1} = 'EC'; 
dec_type{2} = 'TP'; 
dec_type{3} = 'Lev'; 
for jjjj = 1:numel(dec_type)
    for m = 1:3
        figureName  = [dec_type{jjjj},'-FWD:',(['mat',num2str(mat.(['fw',num2str(m)])(1)),'in',num2str(mat.(['fw',num2str(m)])(2))])];
        figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
        for jjj = 1:numel(options.nm.ts)
            subplotx = subplot(numel(options.nm.ts),1,jjj,'Parent',figure2save);
            plot(options.fig.timeline,[FWR.(dec_type{jjjj}).(options.nm.ts{jjj}).(['mat_',num2str(mat.(['fw',num2str(m)])(1)),num2str(mat.(['fw',num2str(m)])(2))]) ],'LineWidth',3,'Parent',subplotx);
            title([(options.nm.ts{jjj}),'-',figureName]);
            set(subplotx,'FontSize',20);
        end
        legend(subplotx,model_name,'Position',[0.557811619811682 0.0385422237992003 0.3396875 0.0299442896935933],'Orientation','horizontal','FontWeight','bold','FontSize',20)
        saveas(figure2save,[figureName,'.jpg'])
    end
end
close all



for jjjj = 1:numel(dec_type)
    for jjj = 1:numel(options.nm.ts)
        for jj = 1:numel(options.mdl.n_extra_macro)
            for j = 1:numel(options.mdl.nsrf_bestRating)
                figureName= [options.nm.ts{jjj},' ',dec_type{jjjj},'-FWD: ','Pc=',num2str(options.mdl.nsrf_bestRating(j)),' ','Glob=',num2str(options.mdl.n_extra_macro(jj))];
                figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
                jmodel_name_graps = [dec_type{jjjj},'-FWD: ','Pc=',num2str(options.mdl.nsrf_bestRating(j)),' ','Glob=',num2str(options.mdl.n_extra_macro(jj))];
                jmodel_name = ['Pc',num2str(options.mdl.nsrf_bestRating(j)),'Glob',num2str(options.mdl.n_extra_macro(jj))];
                for m = 1:mFwd
                    subplotx = subplot(mFwd,1,m,'Parent',figure2save);
                    nPC = all_output.(options.nm.ts{jjj}).([options.mdl.block_order,'_pc',num2str(options.mdl.nsrf_bestRating(j) ),'_extra_factors',num2str(options.mdl.n_extra_macro(jj)),'_lags',num2str(options.mdl.nlunsp)]).options.mdl.nsrf_bestRating;
                    nExtra = all_output.(options.nm.ts{jjj}).([options.mdl.block_order,'_pc',num2str(options.mdl.nsrf_bestRating(j) ),'_extra_factors',num2str(options.mdl.n_extra_macro(jj)),'_lags',num2str(options.mdl.nlunsp)]).options.mdl.n_extra_macro;
                    histdec = FWR.(dec_type{jjjj}).(['dec_',jmodel_name]).(options.nm.ts{jjj}).(['mat_',num2str(mat.(['fw',num2str(m)])(1)),num2str(mat.(['fw',num2str(m)])(2))]);
                    histdec = [sum(histdec(:,1:nPC),2) histdec(:,nPC+1:end)];
                    factors = [{'PCs'},{all_output.US.(['macro_first_pc',num2str(nPC),'_extra_factors',num2str(nExtra),'_lags3']).options.nm.rf{1,nPC+1:end}} ];
                    barcolorsPc = [1 1 0];
                    barcolorsMacro = [1 0 1; 0 1 1; 1 0 0; .5 1 0; 0 0 1];
                    barcolorsInt = [1 1 1; .5 .5 .5];
                    if nExtra>1
                        barcolors = [barcolorsPc;barcolorsInt;barcolorsMacro];
                    else
                        barcolors = [barcolorsPc;barcolorsMacro];
                    end
                    ContribChart(histdec,options.fig.timeline,'bars',barcolors)
                    jfigureName= [dec_type{jjjj},'-FWD:',(['mat',num2str(mat.(['fw',num2str(m)])(1)),'in',num2str(mat.(['fw',num2str(m)])(2))])];
                    title([(options.nm.ts{jjj}),jfigureName]);
                end
                legend(factors,'Position',[0.557811619811682 0.0385422237992003 0.3396875 0.0299442896935933],'Orientation','horizontal','FontWeight','bold','FontSize',18)
                saveas(figure2save,[figureName,'.jpg'])
            end
        end
    end
end


close all 

for jjjj = 1:numel(dec_type)
    
    for jjj = 1:numel(options.nm.ts)
        for jj = 1:numel(options.mdl.n_extra_macro)
            for j = 1:numel(options.mdl.nsrf_bestRating)
                figureName= [options.nm.ts{jjj},' ',dec_type{jjjj},'-FWD-VD: ','Pc=',num2str(options.mdl.nsrf_bestRating(j)),' ','Glob=',num2str(options.mdl.n_extra_macro(jj))];
                figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
                jmodel_name_graps = [dec_type{jjjj},'-FWD: ','Pc=',num2str(options.mdl.nsrf_bestRating(j)),' ','Glob=',num2str(options.mdl.n_extra_macro(jj))];
                jmodel_name = ['Pc',num2str(options.mdl.nsrf_bestRating(j)),'Glob',num2str(options.mdl.n_extra_macro(jj))];
                for m = 1:mFwd
                    clear h
                    subplotx = subplot(mFwd,1,m,'Parent',figure2save);
                    nPC = all_output.(options.nm.ts{jjj}).([options.mdl.block_order,'_pc',num2str(options.mdl.nsrf_bestRating(j) ),'_extra_factors',num2str(options.mdl.n_extra_macro(jj)),'_lags',num2str(options.mdl.nlunsp)]).options.mdl.nsrf_bestRating;
                    nExtra = all_output.(options.nm.ts{jjj}).([options.mdl.block_order,'_pc',num2str(options.mdl.nsrf_bestRating(j) ),'_extra_factors',num2str(options.mdl.n_extra_macro(jj)),'_lags',num2str(options.mdl.nlunsp)]).options.mdl.n_extra_macro;
                    JvarDec = FWR.(dec_type{jjjj}).(options.nm.ts{jjj}).(['mat_',num2str(mat.(['fw',num2str(m)])(1)),num2str(mat.(['fw',num2str(m)])(2)),'_varanalysis']).yieldsVarDecomp;
                    JvarDec = permute(JvarDec,[3 2 1]);
                    JvarDec = [sum(JvarDec(:,1:nPC),2) JvarDec(:,nPC+1:end)];
                    factors = [{'PCs'},{all_output.(options.nm.ts{jjj}).(['macro_first_pc',num2str(nPC),'_extra_factors',num2str(nExtra),'_lags3']).options.nm.rf{1,nPC+1:end}} ];
                    area(JvarDec,'FaceColor','flat')
                    ylim([0 1])
                    jfigureName= [dec_type{jjjj},'-FWD:',(['mat',num2str(mat.(['fw',num2str(m)])(1)),'in',num2str(mat.(['fw',num2str(m)])(2))])];
                    title([(options.nm.ts{jjj}),jfigureName]);
                end
                legend(factors,'Position',[0.173592869811682 0.047790104857217 0.656875 0.0399385560675883],'Orientation','horizontal','FontWeight','bold','FontSize',18)
                saveas(figure2save,[figureName,'.jpg'])
            end
        end
    end
end
close all

