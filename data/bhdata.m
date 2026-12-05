function out = bhdata()
% This script delivers the baumeister and hamilton dataset 
% Inputs: data_BH_AER2022.xlsx 
% Outputs: 
% out.time_first_sample
% out.time_second_sample = [year(time(205:end,1)) month(time(205:end,1))]
% out.first_sample
% out.second_sample
% clear 
% clc
% close all

T = readtable('data_BH_AER2022.xlsx','Sheet','data_BH_AER2019');
T.Var8 = [];
T.Var7 = [];
time            = T.Var1; 
oil_production  = T.Var2; % column 2: global crude oil production (in million barrels/day)
real_WTI        = T.Var3; % column 3: real WTI spot oil price (deflated by US CPI)
industrial_production  = T.Var4; % column 4: OECD+6NME industrial production
inventory       = T.Var5; % column 5: 100*change in proxy for OECD crude oil inventories as a fraction 
%           of previous period's oil production
real_RAC        = T.Var6; % column 6: real refiners' acquisition cost of crude oil imports (starts in
%           1974M1, before that '1' indicates missing data)

qo=lagn(100*log(oil_production),1);
ip=lagn(100*log(industrial_production),1);
rpo=lagn(100*log(real_WTI),1);   
stocks=inventory(2:end,1);
rac=lagn(100*log(real_RAC),1);   
yy_wti=[qo ip rpo stocks];    
yy_rac=[qo ip rac stocks];    
time=time(2:end,1); 
n=size(yy_wti,2);          %number of endogenous variables
nlags=12;        %number of lags
% ndet=1;          %number of deterministic variables (1: constant)
%split sample in 1975M1
yy1=yy_wti(1:204,:);           %first subsample (ends in 1975M1)
wti = 1;
if wti==1
    yy2=yy_wti(204-nlags+1:end,:);     %second subsample with WTI
else
    yy2=yy_rac(204-nlags+1:end,:);     %second subsample with RAC
end
y1 =yy1; 
y2 = yy2;

                           
% % Get data matrices for first subsample
% [X1,y1,T1]=getXy(yy1,1,nlags);
% 
% 
% % Get data matrices for second subsample
% [X2,y2,T2]=getXy(yy2,1,nlags);
out.time_first_sample = [year(time(1:204,1)) month(time(1:204,1))];
out.time_second_sample = [year(time(204-nlags+1:end,1)) month(time(204-nlags+1:end,1))] ;
out.first_sample =  y1;
out.second_sample = y2;


