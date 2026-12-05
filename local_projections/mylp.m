function [irf] = mylp(y,x,w,init,hor)
j_lp = locproj(y,x,w,init,hor,'reg');
j_lp = locproj_conf(j_lp,hor);
irf = ...
    [j_lp.conf(:,1:size(j_lp.conf,2)/2) j_lp.IR j_lp.conf(:,size(j_lp.conf,2)/2+1:end)];
end 