function out  = prmstransf(in,ind,transformation)
% this funtion transform the parameters
out = in; 
switch transformation     
    case 'origin2trs' 
            out(ind==1) = log(in(ind==1)); 
    case 'trs2origin'
            out(ind==1) = exp(in(ind==1)); 
end
    