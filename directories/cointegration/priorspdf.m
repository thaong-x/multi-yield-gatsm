 function [lnPrior  flag]= priorspdf(x, distrInf)
% x         : full parameter vector
% distrInf  :
if size(x,2)>size(x,1), x = x'; end
flag = 0; 
lnPrior = zeros(numel(x),1);
if any(distrInf(:,1)==1)
    [lnPrior(distrInf(:,1)==1) flag]= ...
        lnbetapdf(x(distrInf(:,1)==1),...
        distrInf(distrInf(:,1)==1,2),...
        sqrt(distrInf(distrInf(:,1)==1,3)));
    if (flag)
        lnPrior = -sum(lnPrior);
        return
    end
end
if any(distrInf(:,1)==2)
    [lnPrior(distrInf(:,1)==2) flag]= ...
        lngammapdf(x(distrInf(:,1)==2),...
        distrInf(distrInf(:,1)==2,2),...
        sqrt(distrInf(distrInf(:,1)==2,3)));
    if (flag)
        lnPrior = -sum(lnPrior);
        return
    end
end 
if any(distrInf(:,1)==3)
    [lnPrior(distrInf(:,1)==3) flag]= ...
        lnigammapdf(x(distrInf(:,1)==3),...
        distrInf(distrInf(:,1)==3,2),...
        sqrt(distrInf(distrInf(:,1)==3,3)));
    if (flag)
        lnPrior = -sum(lnPrior);
        return 
    end 
end  
if any(distrInf(:,1)==4)
    [lnPrior(distrInf(:,1)==4)]= ...
        lngaussianpdf(x(distrInf(:,1)==4),...
        distrInf(distrInf(:,1)==4,2),...
        sqrt(distrInf(distrInf(:,1)==4,3)));
end
if any(distrInf(:,1)==5)
    [lnPrior(distrInf(:,1)==5) flag]= ...
        lnuniformpdf(x(distrInf(:,1)==5),...
        distrInf(distrInf(:,1)==5,2),...
        (distrInf(distrInf(:,1)==5,3)));
    if (flag)   
        lnPrior = -sum(lnPrior);
        return
    end
end  
lnPrior = -sum(lnPrior);
end
