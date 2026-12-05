function out = fRegExRet(y,x)
whichstats = {'tstat','rsquare'};
[time, nYields, holdingPeriod] = size(y); 

for i = 1:holdingPeriod
    for ii = 1 : nYields
        for iii = 1:size(x,2)
            if all(y(:,ii,i))
            out.(['hp',num2str(i),'mat',num2str(i),'nVar',num2str(i),])  = regstats(y(:,ii,i),x(:,1:iii),'linear',whichstats);
            end
        end
    end
end
end