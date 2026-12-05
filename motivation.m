 % Motivation
clear
clc
close all
load dataILS_All.mat
load data_macro.mat
load surveys_RRate

country{1} = 'US';  
switch country{1} 
    case 'US'
    indx = 2; 
    case 'EA'
    indx = 3; 
end
minLag = 4;
options.mdl.n_extra_macro = 2;
timeline.ils = year(data.(country{1}).month.timestr)+(month(data.(country{1}).month.timestr)-1)/12;
timeline.macro = data_macro.(country{1})(:,1)+(data_macro.(country{1})(:,2)-1)/12;
% tEnd = find(timeline.ils==timeline.macro(end));
tEnd = 180;
timeline.ils(tEnd+1:end,:) = []; 
timeline.macro(12+tEnd+1:end,:) = []; 
data_macro.((country{1}))(12+tEnd+1:end,:)  = [];  
data.((country{1})).month.ils(tEnd+1:end,:)  = [];  
roil = data_macro.(country{1})(:,6)./data_macro.(country{1})(:,5); 
data.unsp(:,1+options.mdl.n_extra_macro) = 1*((data_macro.((country{1}))(13:tEnd+12,5))-data_macro.((country{1}))(12:tEnd+12-1,5))./(data_macro.((country{1}))(12:tEnd+12-1,5));
data.unsp(:,2+options.mdl.n_extra_macro) = ((data_macro.((country{1}))(13:tEnd+12,4))-data_macro.((country{1}))(12:tEnd+12-1,4))./(data_macro.((country{1}))(12:tEnd+12-1,4));
data.unsp(:,2+options.mdl.n_extra_macro) = data.unsp(:,2+options.mdl.n_extra_macro) - mean(data.unsp(:,2+options.mdl.n_extra_macro));
data.unsp(:,3+options.mdl.n_extra_macro) = data_macro.(country{1})(13:tEnd+12,3)/100;
data.unsp(:,3+options.mdl.n_extra_macro+1) = surveys_RRate.(country{1}).CF.inflation_wa(1:tEnd,end)/100; 
data.unsp(:,3+options.mdl.n_extra_macro+2) = data.unsp(:,3+options.mdl.n_extra_macro) -surveys_RRate.(country{1}).CF.inflation_wa(1:tEnd,end)/100; 
data.unsp(:,1) = ((roil(13:tEnd+12,:))-roil(12:tEnd+12-1,:))./(roil(12:tEnd+12-1,:));
data.unsp(:,1) = zscore(data.unsp(:,1))/100; 
data.unsp(:,2) = zscore(data_macro.(country{1})(13:tEnd+12,14))/100;

data.unspyoy(:,1+options.mdl.n_extra_macro) = ((data_macro.((country{1}))(13:tEnd+12,5))-data_macro.((country{1}))(1:tEnd,5))./(data_macro.((country{1}))(1:tEnd,5));
data.unspyoy(:,2+options.mdl.n_extra_macro) = ((data_macro.((country{1}))(13:tEnd+12,4))-data_macro.((country{1}))(1:tEnd,4))./(data_macro.((country{1}))(1:tEnd,4));
data.unspyoy(:,3+options.mdl.n_extra_macro) = data_macro.(country{1})(13:tEnd+12,3)/100;
data.unspyoy(:,3+options.mdl.n_extra_macro+1) = surveys_RRate.(country{1}).CF.inflation_wa(1:tEnd,end)/100; 
data.unspyoy(:,3+options.mdl.n_extra_macro+2) = data.unsp(:,3+options.mdl.n_extra_macro) -surveys_RRate.(country{1}).CF.inflation_wa(1:tEnd,end)/100; 
data.unspyoy(:,1)   = ((roil(13:tEnd+12,:))-roil(1:tEnd,:))./(roil(1:tEnd,:));
data.unspyoy(:,1)   = zscore(data.unspyoy(:,1))/100; 
data.unspyoy(:,2)   = zscore(data_macro.(country{1})(13:tEnd+12,14))/100;
data.unsp3m         = data.unsp;
for j = [1 2 3 4]
    data.unsp3m(:,j) = movavg(data.unsp3m(:,j),"simple",3); 
end  
 
data.realized_inflation_ils(:,1) = ((data_macro.(country{1})(13:end,7))...
    -data_macro.(country{1})(1:end-12,7))./(data_macro.(country{1})(1:end-12,7));
   
% inflation_index = (1/30)*data_macro.(country{1})(1:end-3,7)+(29/30)*data_macro.(country{1})(2:end-2,7); 
% data_macro.(country{1})(2:end-2,7) = inflation_index; 
data.realized_inflation_ils_1m(:,1) = ((data_macro.(country{1})(2:end,7))...
    -data_macro.(country{1})(1:end-1,7))./(data_macro.(country{1})(1:end-1,7));
data.realized_inflation_ils(:,1) = ((data_macro.(country{1})(13:end,7))...
    -data_macro.(country{1})(1:end-12,7))./(data_macro.(country{1})(1:end-12,7));
data.realized_inflation_ils2yr(:,1) = ((data_macro.(country{1})(25:end,7))-data_macro.(country{1})(1:end-24,7))./(data_macro.(country{1})(1:end-24,7));
% realized returns for EA  
% ILS start date: Jan 2005 => Price index at Jan 2005 less three months => October 2004
% ILS end date: end of the sample minus one year (contract duration) => Price index at end of the sample less three months
data.realized_returns(:,:) = (data.((country{1})).month.ils(1:end-12,1)/100-data.realized_inflation_ils(13-indx:end-indx,1))*100;
data.realized_returns2y(:,:) = data.((country{1})).month.ils(1:end-24,2)/100-data.realized_inflation_ils2yr(13-indx:end-indx,1)/2;
data.first_diff1Yr = (1*data.((country{1})).month.ils(1:end-1,1)-(11/12)*data.((country{1})).month.ils(2:end,1))/100-data.realized_inflation_ils_1m(13-indx:end-indx,1);
data.first_diff1Yr = data.first_diff1Yr*100;
for j = 1:10
    data.first_diff(:,j) = (1*data.((country{1})).month.ils(1:end-1,j)-((12*j-1)/(12*j))*data.((country{1})).month.ils(2:end,j))/100-data.realized_inflation_ils_1m(13-indx:end-indx,1);
end
% data.index.xUnd = [data.realized_inflation_ils data.unspyoy(:,4:5)];
data.index.lUnd = indx;
data.index.xUnd = data.realized_inflation_ils_1m(1+(12-data.index.lUnd):end,:);
% data.index.xUnd = data.realized_inflation_ils_1m((12):end,:);
data.index.xUnd1 = [];
% data.index.xUnd1 = data.realized_inflation_ils_1m((12-data.index.lUnd):11,:);
data.index.indx = indx;  


% (data.realized_inflation_ils_1m(13-indx:end-indx,1)>0).*data.unsp(2:end,5)
  
% corr([data.realized_returns(:,:) data.unsp(1:end-12,:)]) 
[coeff,~,~] = pca(data.((country{1})).month.ils(:,1:10)); 
% [coeff,~,~]     = pca(y); 
pcs = data.((country{1})).month.ils(:,1:10)*coeff; 

%% BOOTSTRAAP   
% out = bootstraapriskpremiails(data.unspyoy(1:end,3:5),data.((country{1})).month.ils(:,1:10)/100,5000,3,[1 2 5 10],1,'m',12,data.index,'var');


% out.index.mom = bootstraapriskpremiails(data.unsp(1:end,1),data.((country{1})).month.ils(:,1:10)/100,5000,3,[1 2 10],1,'m',1,data.index,'var',1); 
% 
lags = [1];
j = 1;
for jj = 3:3
    out.index.mom{j,jj} = bootstraapriskpremiails(data.unsp(1:end,jj),data.((country{1})).month.ils(:,1:10)/100,5000,3,[2],1,'m',12,[],'var',lags(j));
    % if jj==1||jj==3||jj==4
    %     out.index.yoy{j,jj} = bootstraapriskpremiails(data.unspyoy(1:end,jj),data.((country{1})).month.ils(:,1:10)/100,5000,3,[1 2 5 10],1,'m',1,data.index,'var',lags(j));
    % end
end
% save monthly_bootstraap out
return

% % 
% % lags = [3];
% % for j = 1:1
% %     if j == 1
% %         maxvar = 7;
% %     else
% %         maxvar = 5;
% %     end
% %     for jj = 1:maxvar
% %         % if jj==1||jj==3||jj==4
% %             out.index.mom{j,jj} = bootstraapriskpremiails(data.unsp(1:end,jj),data.((country{1})).month.ils(:,1:10)/100,2000,3,[1 2 5 10],1,'m',1,data.index,'var',lags(j));
% %             % out.index.m3{j,jj} = bootstraapriskpremiails(data.unsp3m(1:end,jj),data.((country{1})).month.ils(:,1:10)/100,5000,3,[1 2 5 10],1,'m',12,data.index,'var',lags(j));
% %         % end
% %         % out.index.yoy{j,jj} = bootstraapriskpremiails(data.unspyoy(1:end,jj),data.((country{1})).month.ils(:,1:10)/100,5000,3,[1 2 5 10],1,'m',12,data.index,'var',lags(j));
% % 
% %         % out.ils.yoy{j,jj} = bootstraapriskpremiails(data.unspyoy(1:end,jj),data.((country{1})).month.ils(:,1:10)/100,5000,3,[2 5 10],1,'m',12,[],'var',lags(j));
% %         % if jj==1||jj==3||jj==4
% %             % out.ils.mom{j,jj} = bootstraapriskpremiails(data.unsp(1:end,jj),data.((country{1})).month.ils(:,1:10)/100,5000,3,[2 5 10],1,'m',12,[],'var',lags(j));
% %             % out.ils.m3{j,jj} = bootstraapriskpremiails(data.unsp3m(1:end,jj),data.((country{1})).month.ils(:,1:10)/100,5000,3,[2 5 10],1,'m',12,[],'var',lags(j));
% %         % end
% %     end 
% % end    
%% REGRESSIONS    
pcs = pcs/100;             
whichstats = {'adjrsquare','tstat'}; 
for j = 1:10
    regrstats_pcs_fd{j} = regstats(data.first_diff(:,j),[pcs(1:end-1,1:3)],'linear',whichstats);
    [t, se, pvals] = myhac(data.first_diff(:,j),pcs(1:end-1,1:3));
    regrstats_pcs_fd{j}.t = t;
    regrstats_pcs_fd{j}.pval = pvals;
end
for jj = 1:10
    for j = 1:7

        regrstats_ma_fd{j,jj} = regstats(data.first_diff(:,jj),[pcs(1:end-1,1:3) data.unspyoy(1:end-1,j) ],'linear',whichstats);
        [t, ~, pvals] = myhac(data.first_diff(:,jj),[pcs(1:end-1,1:3) data.unspyoy(1:end-1,j)]);
        tstat_fd_ma(j,jj) = t(end);
        pval_fd_ma(j,jj) = pvals(end);
        diff_r_square_fd_ma(j,jj) = regrstats_ma_fd{j,jj}.adjrsquare-regrstats_pcs_fd{1,jj}.adjrsquare;

        regrstats_fd{j,jj} = regstats(data.first_diff(:,jj),[pcs(1:end-1,1:3) data.unsp(1:end-1,j)],'linear',whichstats);
        [t, ~, pvals] = myhac(data.first_diff(:,jj),[pcs(1:end-1,1:3) data.unsp(1:end-1,j)]);
        tstat_fd(j,jj) = t(end);
        pval_fd(j,jj) = pvals(end);
        diff_r_square_fd(j,jj) = regrstats_fd{j,jj}.adjrsquare-regrstats_pcs_fd{1,jj}.adjrsquare;
        
        regrstats_3m_fd{j,jj} = regstats(data.first_diff(:,jj),[pcs(1:end-1,1:3) data.unsp3m(1:end-1,j)],'linear',whichstats);
        [t, ~, pvals] = myhac(data.first_diff(:,jj),[pcs(1:end-1,1:3) data.unsp3m(1:end-1,j)]);
        tstat_fd_3m(j,jj) = t(end);
        pval_fd_3m(j,jj) = pvals(end);
        diff_r_square_fd_3m(j,jj) = regrstats_3m_fd{j,jj}.adjrsquare-regrstats_pcs_fd{1,jj}.adjrsquare;
    end
end

regrstats_pcs = regstats(data.realized_returns,[pcs(1:end-12,1:3)],'linear',whichstats);

for j = 1:7
    regrstats{j} = regstats(data.realized_returns,[pcs(1:end-12,1:3) data.unsp(1:end-12,j)],'linear',whichstats);
    [t, ~, pvals] = myhac(data.realized_returns,[pcs(1:end-12,1:3) data.unsp(1:end-12,j)]);
    tstat_1yr(j,1) = t(end);
    pval_1yr(j,1) = pvals(end);
    diff_r_square(j,1) = regrstats{1,j}.adjrsquare-regrstats_pcs.adjrsquare; 

    regrstats_ma{j} = regstats(data.realized_returns,[pcs(1:end-12,1:3) data.unspyoy(1:end-12,j) ],'linear',whichstats);    
    [t, ~, pvals] = myhac(data.realized_returns,[pcs(1:end-12,1:3) data.unspyoy(1:end-12,j)]);
    tstat_1yr_ma(j,1) = t(end);
    pval_1yr_ma(j,1) = pvals(end);
    diff_r_square_ma(j,1) = regrstats_ma{1,j}.adjrsquare-regrstats_pcs.adjrsquare;

    regrstats_3m{j} = regstats(data.realized_returns,[pcs(1:end-12,1:3) data.unsp3m(1:end-12,j) ],'linear',whichstats);
    [t, ~, pvals] = myhac(data.realized_returns,[pcs(1:end-12,1:3) data.unsp3m(1:end-12,j)]);
    tstat_1yr_3m(j,1) = t(end);
    pval_1yr_3m(j,1) = pvals(end);
    diff_r_square_3m(j,1) = regrstats_3m{1,j}.adjrsquare-regrstats_pcs.adjrsquare; 
end

% get realized returns
% return

for j = 1:9
    % data.realized_returns_ils(:,j) = (j+1)*data.((country{1})).month.ils(1:end-12,j+1)/100 - ...
    %     j*data.((country{1})).month.ils(13:end,j)/100-data.realized_inflation_ils(13-indx:end-indx,1); 
    data.realized_returns_ils(:,j) = (j+1)*data.((country{1})).month.ils(1:end-12,j+1)/100 - ...
        j*data.((country{1})).month.ils(13:end,j)/100-data.((country{1})).month.ils(1:end-12,1)/100; 
end
for j = 1:9
    regrstats_pcs_ils{j} = regstats(data.realized_returns_ils(:,j),[pcs(1:end-12,1:3)],'linear',whichstats);
    for jj = 1:7
        regrstats_ils_ma{jj,j}  = regstats(data.realized_returns_ils(:,j),[pcs(1:end-12,1:3) data.unspyoy(1:end-12,jj)],'linear',whichstats);
        [t, ~, pvals] = myhac(data.realized_returns_ils(:,j),[pcs(1:end-12,1:3) data.unspyoy(1:end-12,jj)]);
        tstat_ils_ma(jj,j) = t(end);
        pval_ils_ma(jj,j) = pvals(end);
        diff_r_square_ils_ma(jj,j) = regrstats_ils_ma{jj,j}.adjrsquare- regrstats_pcs_ils{1,j}.adjrsquare;
        
        regrstats_ils{jj,j}     = regstats(data.realized_returns_ils(:,j),[pcs(1:end-12,1:3) data.unsp(1:end-12,jj)],'linear',whichstats);
        [t, ~, pvals] = myhac(data.realized_returns_ils(:,j),[pcs(1:end-12,1:3) data.unsp(1:end-12,jj)]);
        tstat_ils(jj,j) = t(end);
        pval_ils(jj,j) = pvals(end);
        diff_r_square_ils(jj,j) = regrstats_ils{jj,j}.adjrsquare-regrstats_pcs_ils{1,j}.adjrsquare;

        regrstats_ils_3m{jj,j} = regstats(data.realized_returns_ils(:,j),[pcs(1:end-12,1:3) data.unsp3m(1:end-12,jj) ],'linear',whichstats);
        [t, ~, pvals] = myhac(data.realized_returns_ils(:,j),[pcs(1:end-12,1:3) data.unsp3m(1:end-12,jj)]);
         tstat_ils_3m(jj,j) = t(end);
        pval_ils_3m(jj,j) = pvals(end);
        diff_r_square_ils_3m(jj,j) = regrstats_ils_3m{jj,j}.adjrsquare-regrstats_pcs_ils{1,j}.adjrsquare;



    end
end


%% Make tables
mat = [9];  


Table_1yr1yr = [[tstat_1yr;tstat_1yr_ma([1 3 4],:)]  [pval_1yr; pval_1yr_ma([1 3 4],:)] ...
    [diff_r_square; diff_r_square_ma([1 3 4],:)]  ]; 
Table_1yr1m = [[tstat_fd(:,1); tstat_fd_ma([1 3 4],1)] ...
    [pval_fd(:,1);  pval_fd_ma([1 3 4],1)] ...
    [diff_r_square_fd(:,1); diff_r_square_fd_ma([1 3 4],1)]];

% Table_5yr1yr = [[tstat_ils(:,4); tstat_ils_ma([1 3 4],4)] ...
%     [pval_ils(:,4);  pval_ils_ma([1 3 4],5)] ...
%     [diff_r_square_ils(:,4); diff_r_square_ils_ma([1 3 4],4)]];
% Table_5yr1m = [[tstat_fd(:,5); tstat_fd_ma([1 3 4],5)] ...
%     [pval_fd(:,5);  pval_fd_ma([1 3 4],5)] ...
%     [diff_r_square_fd(:,5); diff_r_square_fd_ma([1 3 4],5)]];

Table_10yr1yr = [[tstat_ils(:,9); tstat_ils_ma([1 3 4],9)] ...
    [pval_ils(:,9);  pval_ils_ma([1 3 4],9)] ...
    [diff_r_square_ils(:,4); diff_r_square_ils_ma([1 3 4],4)]];
Table_10yr1m = [[tstat_fd(:,10); tstat_fd_ma([1 3 4],10)] ...
    [pval_fd(:,10);  pval_fd_ma([1 3 4],10)] ...
    [diff_r_square_fd(:,10); diff_r_square_fd_ma([1 3 4],5)]];
Table_1yr = [Table_1yr1yr Table_10yr1yr]; 
Table_1m = [Table_1yr1m Table_10yr1m]; 


% Table_1yr1yr = [[tstat_1yr_ma;tstat_1yr_3m([1 2 3 4],:);tstat_1yr([1 3 4],:)]  [pval_1yr_ma; pval_1yr_3m([1 2 3 4],:); pval_1yr([1 3 4],:)] ...
%     [diff_r_square_ma; diff_r_square_3m([1 2 3 4],:); diff_r_square([1 3 4],:)]  ]; 
% Table_1yr1m = [[tstat_fd_ma(:,1);tstat_fd_3m([1 2 3 4],1);tstat_fd([1 3 4],1)] ...
%     [pval_fd_ma(:,1); pval_fd_3m([1 2 3 4],1); pval_fd([1 3 4],1)] ...
%     [diff_r_square_fd_ma(:,1); diff_r_square_fd_3m([1 2 3 4],1); diff_r_square_fd([1 3 4],1)]]; 


% save(['TableMotivation',country{1}],'Table_1yr') 
% 
% data.realized_mean_returns_ils=mean(data.realized_returns_ils(:,1:4),2);
% 
% regrstats_pcs_ils_mean = regstats(data.realized_mean_returns_ils(:,:),[pcs(1:end-12,1:3)],'linear',whichstats);
% for jj = 1:7
%     regrstats_ils_mean_ma{jj}  = regstats(data.realized_mean_returns_ils,[pcs(1:end-12,1:3) data.unspyoy(1:end-12,jj) ],'linear',whichstats);
%     [EstCoeffCov,se,coeff] = hac([pcs(1:end-12,1:3) data.unspyoy(1:end-12,jj)],data.realized_mean_returns_ils,'bandwidth',max(maxLag+1,minLag),'display','full');
%     tstat_ils_mean_ma(jj,1) = coeff(end)/se(end);
%     regrstats_mean_ils{jj}     = regstats(data.realized_mean_returns_ils,[pcs(1:end-12,1:3) data.unsp(1:end-12,jj)],'linear',whichstats);
%     [EstCoeffCov,se,coeff] = hac([pcs(1:end-12,1:3) data.unsp(1:end-12,jj)],data.realized_mean_returns_ils,'bandwidth',max(maxLag+1,minLag),'display','full');
%     tstat_ils_mean(jj,1) = coeff(end)/se(end);
%     diff_r_square_ils(jj,1) = regrstats_mean_ils{jj}.adjrsquare-regrstats_pcs_ils_mean.adjrsquare;
%     diff_r_square_ils_ma(jj,1) = regrstats_ils_mean_ma{jj}.adjrsquare- regrstats_pcs_ils_mean.adjrsquare;
% end

% regrstats_pcs2yr = regstats(data.realized_returns2y,[pcs(1:end-24,1:3)],'linear',whichstats);


    % regrstats_ma_2yr{j} = regstats(data.realized_returns2y,[pcs(1:end-24,1:3) data.unspyoy(1:end-24,j)  ],'linear',whichstats);
    % [t, ~, pvals] = myhac(data.realized_returns2y,[pcs(1:end-24,1:3) data.unspyoy(1:end-24,j)]);
    % tstat_ma_2yr(j,1) = t(end);
    % pval_ma_2yr(j,1) = pvals(end);
    % diff_r_square_3m(j,1) = regrstats_3m{1,j}.adjrsquare-regrstats_pcs.adjrsquare; 
    % diff_r_square_ma_2yr(j) = regrstats_ma_2yr{1,j}.adjrsquare-regrstats_pcs2yr.adjrsquare; 
    % regrstats_2yr{j} = regstats(data.realized_returns2y,[pcs(1:end-24,1:3) data.unsp(1:end-24,j)],'linear',whichstats);
    % maxLag = floor(4*(size(data.realized_returns2y,1)/100)^(2/9));
    % [EstCoeffCov,se,coeff] = hac([pcs(1:end-24,1:3) data.unsp(1:end-24,j)],data.realized_returns2y,'bandwidth',max(maxLag+1,minLag),'display','full');
    % tstat_2yr(j,1) = coeff(end)/se(end);
    % t = coeff ./ se;
    % pvals = NaN(size(t));
    % df_r = size(data.realized_returns2y,1)-4;
    % pvals(t >= 0) = 2 * (1 - tcdf(t(t>=0), df_r));
    % pvals(t < 0)  = 2 * tcdf(t(t<0), df_r);
    % pval_2yr(j,1) = pvals(end);
    % 
    % 
    % [EstCoeffCov,se,coeff] = hac([pcs(1:end-24,1:3) data.unspyoy(1:end-24,j)],data.realized_returns2y,'bandwidth',max(maxLag+1,minLag),'display','full');
    % tstat_ma_2yr(j,1) = coeff(end)/se(end);
    % t = coeff ./ se;
    % pvals = NaN(size(t));
    % df_r = size(data.realized_returns2y,1)-4;
    % pvals(t >= 0) = 2 * (1 - tcdf(t(t>=0), df_r));
    % pvals(t < 0)  = 2 * tcdf(t(t<0), df_r);
    % pval_ma_2yr(j,1) = pvals(end);diff_r_square_2yr(j) = regrstats_2yr{1,j}.adjrsquare-regrstats_pcs2yr.adjrsquare; 
    % diff_r_square_ma_2yr(j) = regrstats_ma_2yr{1,j}.adjrsquare-regrstats_pcs2yr.adjrsquare; 





% for j = 1:7
%     whichstats = {'tstat','r'};
%     regrstats_ma{j} = regstats(data.realized_returns,[pcs(1:end-12,1:3) movavg(data.unsp(1:end-12,j),'simple',6) ],'linear',whichstats);
%     regrstats{j} = regstats(data.realized_returns,[pcs(1:end-12,1:3) movavg(data.unsp(1:end-12,j),'simple',6) ],'linear',whichstats);
% end


