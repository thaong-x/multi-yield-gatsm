function out = parToZero(Mats,parYields)
nMats=numel(Mats);
MatsSelInd=1:nMats;
T=size(parYields,1);

% Container for results
warnGov=NaN(T,1);
warnB=NaN(T,1);
warnBBB=NaN(T,1);

ZeroYields=NaN(T,nMats);

% Estimate Zero curv
ParCoupFreq=2;
OutputCompounding=2;
for tt=1:T;
    ttMats=Mats(MatsSelInd)';
    ZeroYields(tt,MatsSelInd)=WL_pyld2zeros(parYields(tt,MatsSelInd)',ttMats,ParCoupFreq,OutputCompounding);
    iswarn=WL_WarnCount; warnB(tt)=iswarn;
end
out = ZeroYields; 
