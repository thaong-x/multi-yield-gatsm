 % Motivation
clear
clc
close all
load dataILS_All.mat
load data_macro.mat
load surveys_RRate

country{1} = 'EA';  
maxIls = 15;
tablename = ['lrtable',country{1}]; 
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
whichstats = {'r','tstat'}; 
p.int       = zeros(5,1); 
p.local     = zeros(5,1);
p.trends    = zeros(5,1);

lr.int      = zeros(5,1);
lr.local    = zeros(5,1);
lr.trends   = zeros(5,1);

for K = 1:5
    for j=1:size(pcs,2)-K
        regression.restricted{j,K} = regstats(pcs(:,K+j),[pcs(:,1:K)],'linear',whichstats);
        regression.int{j,K} = regstats(pcs(:,K+j),[pcs(:,1:K) 100*data.unsp(:,1:2)],'linear',whichstats);
        regression.local{j,K} = regstats(pcs(:,K+j),[pcs(:,1:K) 100*data.unsp(:,3:5)],'linear',whichstats);
        regression.trends{j,K} = regstats(pcs(:,K+j),[pcs(:,1:K) 100*data.unsp(:,6:7)],'linear',whichstats);
        residuals{1,K}.restricted(:,j) = regression.restricted{j,K}.r;
        residuals{1,K}.int(:,j) = regression.int{j,K}.r;
        residuals{1,K}.local(:,j) = regression.local{j,K}.r;
        residuals{1,K}.trends(:,j) = regression.trends{j,K}.r;
    end 
    [p.int(K,:),lr.int(K,:)] = lrtestsims(residuals{1,K}.restricted,residuals{1,K}.int,K,1);
    [p.local(K,:),lr.local(K,:)] = lrtestsims(residuals{1,K}.restricted,residuals{1,K}.local,K,3);
    [p.trends(K,:),lr.trends(K,:)] = lrtestsims(residuals{1,K}.restricted,residuals{1,K}.trends,K,2);
end
p.single   = zeros(5,7); 
lr.single  = zeros(5,7); 

for jj = 1:7
    for K = 1:5
        for j=1:size(pcs,2)-K
            regression.restricted{j,K} = regstats(pcs(:,K+j),[pcs(:,1:K)],'linear',whichstats);
            regression.single{j,K} = regstats(pcs(:,K+j),[pcs(:,1:K) 100*data.unsp(:,jj)],'linear',whichstats);
            residuals{1,K}.restricted(:,j) = regression.restricted{j,K}.r;
            residuals{jj,K}.single(:,j) = regression.single{j,K}.r;
        end
        [p.single(K,jj),lr.single(K,jj)] = lrtestsims(residuals{1,K}.restricted,residuals{jj,K}.single,K,1);
    end
end 

try
    load(tablename,"table")
    table = [table p.int p.local p.trends p.single];
    save(tablename,"table")
catch
    table = [p.int p.local p.trends p.single];
    save(tablename,"table")
end
