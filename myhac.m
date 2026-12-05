function [t, se, pvals] = myhac(y,x)
[~,se,coeff] = hac(x,y,'bandwidth',floor(4*(size(x,1)/100)^(2/9)),'display','off');
% [~,se,coeff] = hac(x,y,'bandwidth',18,'display','off');
t = coeff ./ se;
pvals = NaN(size(t));
df_r = size(x,1)-size(x,2);
pvals(t >= 0) = 2 * (1 - tcdf(t(t>=0), df_r));
pvals(t < 0)  = 2 * tcdf(t(t<0), df_r);

