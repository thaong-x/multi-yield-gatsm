% Wolfgang Lemke, 13 Jan 2010
% DILS project
% Taking the par yield data (biannual compounding, checked with Bloomberg)
% and converting to zero curves
% verison 1: taking only the yield curves that we also use for the model
% version 2: taking all available yields from the Bloomberg set

clear all;
clc
names ={'Austria sover','Belgium sover','Finland sover','France sov OATs','Germany sover','Ireland sover',...
    'Italy sover','Netherlands sover','Portugal sover','Spain sover','Germany Banks','OIS1'};
K = numel(names); 
for j =1:numel(names)
    if j ~=K
        parYields(:,:,j)=xlsread('Eurozone_sovereign_yields_Bloomberg_zero.xls',names{j},'B1625:J3866');
    else
        parOIS(:,:,1)=xlsread('Eurozone_sovereign_yields_Bloomberg_zero.xls',names{j},'B1625:J3866');
    end
     
end
VIX(:,:,1)=xlsread('Eurozone_sovereign_yields_Bloomberg_zero.xls','Financial1','B1625:B3866');
VIX(:,:,2)=xlsread('Eurozone_sovereign_yields_Bloomberg_zero.xls','Financial1','E1625:E3866');

% Load data and derive info

% Dates=InRead(:,1); 

Mats=[0.25 0.5 1 2 3 4 5 7 10];

nMats=numel(Mats);
MatsSelInd=1:nMats;
T=size(parYields(:,:,1),1);

% Container for results
warnGov=NaN(T,1);
warnB=NaN(T,1);
warnBBB=NaN(T,1);

ZeroYields=NaN(T,nMats,size(parYields,3));
ZeroOIS=NaN(T,nMats);

% Estimate Zero curv
ParCoupFreq=2;
OutputCompounding=2;
for k=1:numel(names)
    if k ~= numel(names)
        for tt=1:T;
            ttMats=Mats(MatsSelInd)';
            ZeroYields(tt,MatsSelInd,k)=WL_pyld2zeros(parYields(tt,MatsSelInd,k)',ttMats,ParCoupFreq,OutputCompounding);
            iswarn=WL_WarnCount; warnB(tt)=iswarn;
        end
        
        xlswrite('ParYieldsToZeroYieldsDaily.xls',ZeroYields(:,:,k),names{k},'A4');
        
    else
        for tt=1:T;
            ttMats=Mats(MatsSelInd)';
            ZeroOIS(tt,MatsSelInd,1)=WL_pyld2zeros(parOIS(tt,MatsSelInd,1)',ttMats,ParCoupFreq,OutputCompounding);
            iswarn=WL_WarnCount; warnB(tt)=iswarn;
        end
        xlswrite('ParYieldsToZeroYieldsDaily.xls',ZeroOIS,names{k},'A4');
    end
end
spreadsPC=[]; 
spreadsPCNoPt=[]; 


for k=1:numel(names)
    if k ~= numel(names)        
        spreads(:,:,k)=ZeroYields(:,:,k)-ZeroOIS; 
        xlswrite('ParYieldsToZeroYieldsDaily.xls',spreads(:,:,k),['spreads_' names{k}],'A4');
        if k ==1||k ==2||k ==3||k ==4||k ==5||k ==6||k ==8||k ==9||k ==10||k ==11
            spreadsPC=[spreadsPC,spreads(:,[3:9],k)]; 
        end
         if k ==1||k ==2||k ==3||k ==4||k ==5||k ==6||k ==8||k ==10||k ==11
            spreadsPCNoPt=[spreadsPCNoPt,spreads(:,[3:9],k)]; 
         end
         if k == numel(names)-1
             spreads(:,:,k)=ZeroYields(:,:,k)-ZeroYields(:,:,5);
             xlswrite('ParYieldsToZeroYieldsDaily.xls',spreads(:,:,k),['spreads_' names{k}],'A4');
         end
    end
end
meanspr = repmat(mean(spreadsPC),size(spreadsPC,1),1); 
stdspr = repmat(std(spreadsPC),size(spreadsPC,1),1); 
[a pcPt c] = princomp((spreadsPC-meanspr)./stdspr);
meanspr = repmat(mean(spreadsPCNoPt),size(spreadsPCNoPt,1),1); 
stdspr = repmat(std(spreadsPCNoPt),size(spreadsPCNoPt,1),1); 
[a pcPtNoPt c] = princomp((spreadsPCNoPt-meanspr)./stdspr);
xlswrite('ParYieldsToZeroYieldsDaily.xls',[pcPtNoPt(:,1) pcPtNoPt(:,2) ],['spreads_pc_no_pt'],'A4');
xlswrite('ParYieldsToZeroYieldsDaily.xls',[pcPt(:,1) pcPt(:,2)],['spreads_pc_pt'],'A4');
xlswrite('ParYieldsToZeroYieldsDaily.xls',permute(VIX,[1 3 2]),['VIX'],'A4');

% compute spreads



return
% MyOutput=[Dates ZeroYieldsB ZeroYieldsBBB ZeroYieldsGov warnB warnBBB warnGov]; 
% xlswrite('ParYieldsToZeroYieldsExRet.xls',MyOutput,'DataZero_WL','A4');


