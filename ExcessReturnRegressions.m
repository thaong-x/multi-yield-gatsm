% Motivation
clear
clc
close all
load dataILS_All.mat
load data_macro.mat
% load surveys_RRate
addpath(genpath('data'))
addpath(genpath('local_projections'))
rmpath(genpath('directories'))
% oil                     = bhdata();
load oilData
oil.second_sample_3m = movsum(oil.second_sample,[2 0]); 
oil.second_sample = movsum(oil.second_sample,[11 0]); 
% oil.second_sample_sh = movsum(oil.shocks,[1 0]); 
oil.second_sample_sh = oil.shocks; 
for j = 1:4
    oil.second_sample_sh_lags{j} = [ lagmatrix(oil.second_sample_sh(:,j) , 1:12 ) ]; 
end

country{1} = 'US';
tablename = ['excessreturns',country{1}];
switch country{1}
    case 'US'
        indx = 2;
    case 'EA'
        indx = 3;
end 
% minLag = 4;
% options.mdl.n_extra_macro = 2;
timeline.ils = year(data.(country{1}).month.timestr)+(month(data.(country{1}).month.timestr)-1)/12;
timeline.macro = oil.time_second_sample(:,1)+(oil.time_second_sample(:,2)-1)/12;
X = oil.second_sample(find(timeline.macro==timeline.ils(1)):find(timeline.macro==timeline.ils(end)),:);
X_3m = oil.second_sample_3m(find(timeline.macro==timeline.ils(1)):find(timeline.macro==timeline.ils(end)),:);
X_sh = oil.second_sample_sh(find(timeline.macro==timeline.ils(1)):find(timeline.macro==timeline.ils(end)),:);
for j = 1:4
   X_sh_lagged{j} =  oil.second_sample_sh_lags{j}(find(timeline.macro==timeline.ils(1)):find(timeline.macro==timeline.ils(end)),:); 
end 
Y = data.((country{1})).month.ils(:,1:15);
infl_1m = 100*((data_macro.(country{1})(2:end,7))...
    -data_macro.(country{1})(1:end-1,7))./(data_macro.(country{1})(1:end-1,7));
infl_1y = 100*((data_macro.(country{1})(13:end,7))...
    -data_macro.(country{1})(1:end-12,7))./(data_macro.(country{1})(1:end-12,7));
clear data_macro  
r = 2; %(r-1)=order of the limit polynomial (so r=2 implies the IR is shrunk towards a line )
lambda = 100; % value of penalty



% ILS start date: Jan 2005 => Price index at Jan 2005 less three months => October 2004
% ILS end date: end of the sample minus one year (contract duration) => Price index at end of the sample less three months
er_infl_1y(:,1) = (Y(1:end-12,1)-infl_1y(13-indx:end-indx,1));


for j = 1:9
    er_infl_1y(:,j+1) = (j+1)*Y(1:end-12,j+1) - j*Y(13:end,j)-infl_1y(13-indx:end-indx,1);
    er_ils_1y(:,j) = (j+1)*Y(1:end-12,j+1) - ...
        j*Y(13:end,j)-Y(1:end-12,1);
end
er_infl_1y(:,11) = mean(er_infl_1y,2); 
er_ils_1y(:,10) = mean(er_ils_1y,2); 
for j = 1:10
    er_infl_1m(:,j) = (Y(1:end-1,j)-((12*j-1)/(12*j))*Y(2:end,j))-infl_1m(13-indx:end-indx,1)/j;
end
 er_infl_1m(:,11) = mean(er_infl_1m,2);  
[coeff,~,~] = pca(Y);
pcs = Y*coeff;
%% BOOTSTRAAP

%% REGRESSIONS
whichstats = {'adjrsquare','tstat'};
for j = 1:11
    reg.pcs.hp1m{j} = regstats(er_infl_1m(:,j),[pcs(1:end-1,1:3)],'linear',whichstats);
    % [b,stats] = robustfit(pcs(1:end-1,1:3),er_infl_1m(:,j));
    [t, se, pvals] = myhac(er_infl_1m(:,j),pcs(1:end-1,1:3));
    reg.pcs.hp1m{j}.beta = reg.pcs.hp1m{1,j}.tstat.beta;
    reg.pcs.hp1m{j}.t = t;
    reg.pcs.hp1m{j}.pval = pvals;
end

variables{1} = [1:4];
for jj = 1:11
    for j = 1:1
        reg.oil.hp1m_groups{jj,j} = regstats(er_infl_1m(:,jj),[pcs(1:end-1,1:3) X(1:end-1,variables{j})],'linear',whichstats);
        [t, ~, pvals] = myhac(er_infl_1m(:,jj),[pcs(1:end-1,1:3) X(1:end-1,variables{j})]);
        coeff_1m_groups(jj,:) = reg.oil.hp1m_groups{jj,j}.tstat.beta(end-size(variables{j},2)+1:end);
        pval_1m_groups(jj,:) = pvals(end-size(variables{j},2)+1:end);
        diff_r_square_1m_groups(jj,j) = reg.oil.hp1m_groups{jj,j}.adjrsquare-reg.pcs.hp1m{1,jj}.adjrsquare;
        
        reg.oil3m.hp1m_groups{jj,j} = regstats(er_infl_1m(:,jj),[pcs(1:end-1,1:3) X_3m(1:end-1,variables{j})],'linear',whichstats);
        [t, ~, pvals] = myhac(er_infl_1m(:,jj),[pcs(1:end-1,1:3) X_3m(1:end-1,variables{j})]);
        coeff_1m_3m_groups(jj,:) = reg.oil3m.hp1m_groups{jj,j}.tstat.beta(end-size(variables{j},2)+1:end);
        pval_1m_3m_groups(jj,:) = pvals(end-size(variables{j},2)+1:end);
        diff_r_square_1m_3m_groups(jj,j) = reg.oil3m.hp1m_groups{jj,j}.adjrsquare-reg.pcs.hp1m{1,jj}.adjrsquare;
        
        reg.oilsh.hp1m_groups{jj,j} = regstats(er_infl_1m(:,jj),[pcs(1:end-1,1:3) X_sh(1:end-1,variables{j})],'linear',whichstats);
        [t, ~, pvals] = myhac(er_infl_1m(:,jj),[pcs(1:end-1,1:3) X_sh(1:end-1,variables{j})]);
        coeff_1m_sh_groups(jj,:) = reg.oilsh.hp1m_groups{jj,j}.tstat.beta(end-size(variables{j},2)+1:end);
        pval_1m_sh_groups(jj,:) = pvals(end-size(variables{j},2)+1:end);
        diff_r_square_1m_sh_groups(jj,j) = reg.oilsh.hp1m_groups{jj,j}.adjrsquare-reg.pcs.hp1m{1,jj}.adjrsquare;
        % for jjj = 1:4
        %     w =  [pcs(1:end-1,1:3) X_sh_lagged{jjj}(1:end-1,2:12) ];
        %     lp.hp1m_sh{jj,jjj} = locproj(er_infl_1m(:,jj),X_sh(1:end-1,variables{j}(jjj)),w,0,13,'reg');
        %     lpirf.hp1m_sh{jj,jjj} = locproj_conf(lp.hp1m_sh{j,jjj},13); % it takes a bit too run! please be patient
        %     slp.hp1m_sh{jj,jjj}    = locproj(er_infl_1m(:,jj),X_sh(1:end-1,variables{j}(jjj)),w,0,13,'smooth',r,lambda); %IR from Smooth Local Projection
        %     slp_lim.hp1m_sh{jj,jjj}= locproj(er_infl_1m(:,jj),X_sh(1:end-1,variables{j}(jjj)),w,0,13,'smooth',r,1e10); % Limit IR in Smooth Local Projection
        % end
    end
end

for j = 1:11 
    if j<11
        reg.pcs.hp1y{j} = regstats(er_ils_1y(:,j),[pcs(1:end-12,1:3)],'linear',whichstats);
    end
    reg.pcs.hp1y_infl{j} = regstats(er_infl_1y(:,j),[pcs(1:end-12,1:3)],'linear',whichstats);
    for jj = 1:1
        if j<11 % when we use one year ILS rate to cover for the realizes one-year inflation we cannot get the return for the one year contract.
            reg.pcs.hp1y_groups{j,jj} = regstats(er_ils_1y(:,j),[pcs(1:end-12,1:3) X(1:end-12,variables{jj})],'linear',whichstats);
            [t, ~, pvals] = myhac(er_ils_1y(:,j),[pcs(1:end-12,1:3) X(1:end-12,variables{jj})]);
            coeff_1y_ils_groups(j,:) = reg.pcs.hp1y_groups{j,jj}.tstat.beta(end-size(variables{jj},2)+1:end);
            pval_1y_ils_groups(j,:) = pvals(end-size(variables{jj},2)+1:end);
            diff_r_square_1y_ils_groups(j,jj) = reg.pcs.hp1y_groups{j,jj}.adjrsquare-reg.pcs.hp1y{1,j}.adjrsquare;
            % get local projections
            for jjj = 1:4
                lp.hp1y{j,jjj} = locproj(er_ils_1y(:,j),X(1:end-12,variables{jj}(jjj)),pcs(1:end-12,1:3) ,1,13,'reg');
                lpirf.hp1y{j,jjj} = locproj_conf(lp.hp1y{j,jjj},13); % it takes a bit too run! please be patient
                slp.hp1y{j,jjj}    = locproj(er_ils_1y(:,j),X(1:end-12,variables{jj}(jjj)),pcs(1:end-12,1:3),1,13,'smooth',r,lambda); %IR from Smooth Local Projection
                slp_lim.hp1y{j,jjj}= locproj(er_ils_1y(:,j),X(1:end-12,variables{jj}(jjj)),pcs(1:end-12,1:3) ,1,13,'smooth',r,1e10); % Limit IR in Smooth Local Projection
            end 
        end
        reg.pcs.hp1y_infl_groups{j,jj} = regstats(er_infl_1y(:,j),[pcs(1:end-12,1:3) X(1:end-12,variables{jj})],'linear',whichstats);
        [t, ~, pvals] = myhac(er_infl_1y(:,j),[pcs(1:end-12,1:3) X(1:end-12,variables{jj})]);
        coeff_1y_ils_infl_groups(j,:) = reg.pcs.hp1y_infl_groups{j,jj}.tstat.beta(end-size(variables{jj},2)+1:end);
        pval_1y_ils_infl_groups(j,:) = pvals(end-size(variables{jj},2)+1:end);
        diff_r_square_1y_ils_infl_groups(j,jj) = reg.pcs.hp1y_infl_groups{j,jj}.adjrsquare-reg.pcs.hp1y_infl{1,j}.adjrsquare;
        if j<11
            regrstats_1y_3m_ils_groups{j,jj} = regstats(er_ils_1y(:,j),[pcs(1:end-12,1:3) X_3m(1:end-12,variables{jj})],'linear',whichstats);
            [t, ~, pvals] = myhac(er_ils_1y(:,j),[pcs(1:end-12,1:3) X_3m(1:end-12,variables{jj})]);
            coeff_1y_3m_ils_groups(j,:) = regrstats_1y_3m_ils_groups{j,jj}.tstat.beta(end-size(variables{jj},2)+1:end);
            pval_1y_3m_ils_groups(j,:) = pvals(end-size(variables{jj},2)+1:end);
            diff_r_square_1y_3m_ils_groups(j,jj) = regrstats_1y_3m_ils_groups{j,jj}.adjrsquare-reg.pcs.hp1y{1,j}.adjrsquare;
        end
        regrstats_1y_3m_ils_infl_groups{j,jj} = regstats(er_infl_1y(:,j),[pcs(1:end-12,1:3) X_3m(1:end-12,variables{jj})],'linear',whichstats);
        [t, ~, pvals] = myhac(er_infl_1y(:,j),[pcs(1:end-12,1:3) X_3m(1:end-12,variables{jj})]);
        coeff_1y_3m_ils_infl_groups(j,:) = regrstats_1y_3m_ils_infl_groups{j,jj}.tstat.beta(end-size(variables{jj},2)+1:end);
        pval_1y_3m_ils_infl_groups(j,:) = pvals(end-size(variables{jj},2)+1:end);
        diff_r_square_1y_3m_ils_infl_groups(j,jj) = regrstats_1y_3m_ils_infl_groups{j,jj}.adjrsquare-reg.pcs.hp1y_infl{1,j}.adjrsquare;
        if j<11
            regrstats_1y_sh_ils_groups{j,jj} = regstats(er_ils_1y(:,j),[pcs(1:end-12,1:3) X_sh(1:end-12,variables{jj})],'linear',whichstats);
            [t, ~, pvals] = myhac(er_ils_1y(:,j),[pcs(1:end-12,1:3) X_sh(1:end-12,variables{jj})]);
            coeff_1y_sh_ils_groups(j,:) = regrstats_1y_sh_ils_groups{j,jj}.tstat.beta(end-size(variables{jj},2)+1:end);
            pval_1y_sh_ils_groups(j,:) = pvals(end-size(variables{jj},2)+1:end);
            diff_r_square_1y_sh_ils_groups(j,jj) = regrstats_1y_sh_ils_groups{j,jj}.adjrsquare-reg.pcs.hp1y{1,j}.adjrsquare;
            for jjj = 1:4
                w =  [pcs(1:end-12,1:3) X_sh_lagged{jjj}(1:end-12,2:12) ];
                lp.hp1y_sh{j,jjj} = locproj(er_ils_1y(:,j),X_sh(1:end-12,variables{jj}(jjj)),w,0,13,'reg');
                lpirf.hp1y_sh{j,jjj} = locproj_conf(lp.hp1y_sh{j,jjj},13); % it takes a bit too run! please be patient
                slp.hp1y_sh{j,jjj}    = locproj(er_ils_1y(:,j),X_sh(1:end-12,variables{jj}(jjj)),w,0,13,'smooth',r,lambda); %IR from Smooth Local Projection
                slp_lim.hp1y_sh{j,jjj}= locproj(er_ils_1y(:,j),X_sh(1:end-12,variables{jj}(jjj)),w,0,13,'smooth',r,1e10); % Limit IR in Smooth Local Projection
            end
        end
        regrstats_1y_sh_ils_infl_groups{j,jj} = regstats(er_infl_1y(:,j),[pcs(1:end-12,1:3) X_sh(1:end-12,variables{jj})],'linear',whichstats);
        [t, ~, pvals] = myhac(er_infl_1y(:,j),[pcs(1:end-12,1:3) X_sh(1:end-12,variables{jj})]);
        coeff_1y_sh_ils_infl_groups(j,:) = regrstats_1y_sh_ils_infl_groups{j,jj}.tstat.beta(end-size(variables{jj},2)+1:end);
        pval_1y_sh_ils_infl_groups(j,:) = pvals(end-size(variables{jj},2)+1:end);
        diff_r_square_1y_sh_ils_infl_groups(j,jj) = regrstats_1y_sh_ils_infl_groups{j,jj}.adjrsquare-reg.pcs.hp1y_infl{1,j}.adjrsquare;
    end
end




% return






tablegroups.full = [];

for j = [1 9 10]
    tablegroups.(['ils',num2str(j+1)]) = [reg.pcs.hp1y{j}.adjrsquare ...
        [coeff_1y_ils_groups(j,:) diff_r_square_1y_ils_groups(j,1) ...
        coeff_1y_3m_ils_groups(j,:) diff_r_square_1y_3m_ils_groups(j,1) ...
        coeff_1y_sh_ils_groups(j,:) diff_r_square_1y_sh_ils_groups(j,1)]];
    tablegroups.(['ils',num2str(j+1)]) = [tablegroups.(['ils',num2str(j+1)]) ;...
        0 [pval_1y_ils_groups(j,:) 0  pval_1y_3m_ils_groups(j,:) 0  pval_1y_sh_ils_groups(j,:) 0]];
    tablegroups.full = [tablegroups.full;tablegroups.(['ils',num2str(j+1)])];
end
for j = [1 2 10 11]
    tablegroups.(['ils_infl',num2str(j)]) = [reg.pcs.hp1y_infl{j}.adjrsquare ...
        [coeff_1y_ils_infl_groups(j,:) diff_r_square_1y_ils_infl_groups(j,1) ...
        coeff_1y_3m_ils_infl_groups(j,:) diff_r_square_1y_3m_ils_infl_groups(j,:) ...
        coeff_1y_sh_ils_infl_groups(j,:) diff_r_square_1y_sh_ils_infl_groups(j,:)]];
    tablegroups.(['ils_infl',num2str(j)]) = [tablegroups.(['ils_infl',num2str(j)]) ;...
        0 [pval_1y_ils_infl_groups(j,:) 0  pval_1y_3m_ils_infl_groups(j,:) 0   pval_1y_sh_ils_infl_groups(j,:) 0]];
    tablegroups.full = [tablegroups.full;tablegroups.(['ils_infl',num2str(j)])];
end
for j = [1 2 10 11]
    tablegroups.(['hp1m',num2str(j)]) = [reg.pcs.hp1m{j}.adjrsquare ...
        [coeff_1m_groups(j,:) diff_r_square_1m_groups(j,1) ...
        coeff_1m_3m_groups(j,:) diff_r_square_1m_3m_groups(j,:) ...
        coeff_1m_sh_groups(j,:) diff_r_square_1m_sh_groups(j,:)]];
    tablegroups.(['hp1m',num2str(j)]) = [tablegroups.(['hp1m',num2str(j)]) ;...
        0  [pval_1m_groups(j,:) 0  pval_1m_3m_groups(j,:) 0 pval_1m_sh_groups(j,:) 0]];
    tablegroups.full = [tablegroups.full;tablegroups.(['hp1m',num2str(j)])];
end

T = array2table(tablegroups.full); 
T.Properties.VariableNames{1} = 'R2_PC'; 
T.Properties.VariableNames{2} = 'Oil_Supply'; 
T.Properties.VariableNames{3} = 'Gobal_Activity'; 
T.Properties.VariableNames{4} = 'Oil_Prices'; 
T.Properties.VariableNames{5} = 'Oil_Inventory'; 
T.Properties.VariableNames{6} =  'Delta_R2'; 
T.Properties.VariableNames{7} = 'Ma_Oil_Supply'; 
T.Properties.VariableNames{8} = 'Ma_Gobal_Activity'; 
T.Properties.VariableNames{9} = 'Ma_Oil_Prices'; 
T.Properties.VariableNames{10} = 'Ma_Oil_Inventory'; 
T.Properties.VariableNames{11} =  'Ma_Delta_R2'; 
T.Properties.VariableNames{12} = 'Sh_Oil_Supply'; 
T.Properties.VariableNames{13} = 'Sh_Gobal_Activity'; 
T.Properties.VariableNames{14} = 'Sh_Oil_Prices'; 
T.Properties.VariableNames{15} = 'Sh_Oil_Inventory'; 
T.Properties.VariableNames{16} =  'Sh_Delta_R2'; 
row_names={'2-year','p-val','10-year','p-val','Average','p-val',...
    '1-year (infl)','p-val','2-year (infl)','p-val','10-year (infl)','p-val','Average (infl)','p-val'...
    '1-year (m)','p-val','2-year (m)','p-val','10-year (m)','p-val','Average (m)','p-val'};
T = addvars(T,string(row_names'),'Before','R2_PC');
T.Properties.VariableNames{1} = 'Excess return'; 
tablegroups = T; 

save(tablename,'tablegroups')

return
