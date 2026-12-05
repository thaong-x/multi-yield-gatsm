 % Motivation
clear
clc
close all
load dataILS_All.mat
load data_macro.mat
load surveys_RRate

country{1} = 'EA';  
maxIls = 15;
tablename = ['rsquaretable',country{1}]; 
switch country{1} 
    case 'US'
    indx = 2; 
    case 'EA'
    indx = 3; 
end
minLag = 4;
options.mdl.n_extra_macro = 2;
timeline.ils    = year(data.(country{1}).month.timestr)+(month(data.(country{1}).month.timestr)-1)/12;
timeline.macro  = data_macro.(country{1})(:,1)+(data_macro.(country{1})(:,2)-1)/12;
tEnd            = find(timeline.ils==timeline.macro(end));
% tEnd = 180;
timeline.ils(tEnd+1:end,:)      = []; 
timeline.macro(12+tEnd+1:end,:) = []; 
data_macro.((country{1}))(12+tEnd+1:end,:)  = [];  
data.((country{1})).month.ils(tEnd+1:end,:) = [];  
roil = data_macro.(country{1})(:,6)./data_macro.(country{1})(:,5); 
data.unsp(:,1+options.mdl.n_extra_macro)    = 1*((data_macro.((country{1}))(13:tEnd+12,5))-data_macro.((country{1}))(12:tEnd+12-1,5))./(data_macro.((country{1}))(12:tEnd+12-1,5));
data.unsp(:,2+options.mdl.n_extra_macro)    = ((data_macro.((country{1}))(13:tEnd+12,4))-data_macro.((country{1}))(12:tEnd+12-1,4))./(data_macro.((country{1}))(12:tEnd+12-1,4));
data.unsp(:,2+options.mdl.n_extra_macro)    = data.unsp(:,2+options.mdl.n_extra_macro) - mean(data.unsp(:,2+options.mdl.n_extra_macro));
data.unsp(:,3+options.mdl.n_extra_macro)    = data_macro.(country{1})(13:tEnd+12,3)/100;
data.unsp(:,3+options.mdl.n_extra_macro+1)  = surveys_RRate.(country{1}).CF.inflation_wa(1:tEnd,end)/100; 
data.unsp(:,3+options.mdl.n_extra_macro+2)  = data.unsp(:,3+options.mdl.n_extra_macro) -surveys_RRate.(country{1}).CF.inflation_wa(1:tEnd,end)/100; 
data.unsp(:,1)                              = ((roil(13:tEnd+12,:))-roil(12:tEnd+12-1,:))./(roil(12:tEnd+12-1,:));
data.unsp(:,1)                              = zscore(data.unsp(:,1))/100; 
data.unsp(:,2)                              = zscore(data_macro.(country{1})(13:tEnd+12,14))/100;

data.unspyoy(:,1+options.mdl.n_extra_macro)     = ((data_macro.((country{1}))(13:tEnd+12,5))-data_macro.((country{1}))(1:tEnd,5))./(data_macro.((country{1}))(1:tEnd,5));
data.unspyoy(:,2+options.mdl.n_extra_macro)     = ((data_macro.((country{1}))(13:tEnd+12,4))-data_macro.((country{1}))(1:tEnd,4))./(data_macro.((country{1}))(1:tEnd,4));
data.unspyoy(:,3+options.mdl.n_extra_macro)     = data_macro.(country{1})(13:tEnd+12,3)/100;
data.unspyoy(:,3+options.mdl.n_extra_macro+1)   = surveys_RRate.(country{1}).CF.inflation_wa(1:tEnd,end)/100; 
data.unspyoy(:,3+options.mdl.n_extra_macro+2)   = data.unsp(:,3+options.mdl.n_extra_macro) -surveys_RRate.(country{1}).CF.inflation_wa(1:tEnd,end)/100; 
data.unspyoy(:,1)                               = ((roil(13:tEnd+12,:))-roil(1:tEnd,:))./(roil(1:tEnd,:));
data.unspyoy(:,1)                               = zscore(data.unspyoy(:,1))/100; 
data.unspyoy(:,2)                               = zscore(data_macro.(country{1})(13:tEnd+12,14))/100;
data.unsp3m                                     = data.unsp;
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


% (data.realized_inflation_ils_1m(13-indx:end-indx,1)>0).*data.unsp(2:end,5)
  
% corr([data.realized_returns(:,:) data.unsp(1:end-12,:)]) 

[coeff,~,~] = pca(data.((country{1})).month.ils(:,1:maxIls)); 
% [coeff,~,~]     = pca(y); 
pcs = data.((country{1})).month.ils(:,1:maxIls)*coeff; 
%% Knife-edge restrictions
whichstats = {'adjrsquare','tstat'}; 
for j = 1:7
    regression.all{j,1} = regstats(data.unsp(:,j),[pcs(:,1:3)],'linear',whichstats);
    adjrsquare(j,1) = regression.all{j,1}.adjrsquare;
    for jj = 1:3
        regression.single{j,jj} = regstats(data.unsp(:,j),[pcs(:,jj)],'linear',whichstats);
        adjrsquare(j,jj+1) = regression.single{j,jj}.adjrsquare;
    end
end
tableadjrsquare = adjrsquare';
save(tablename,"tableadjrsquare")

