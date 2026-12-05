function out = lambda1funcCoint(phi,sig,lambda1,j,k)
out       = zeros(k,1); 
sigLambda1= sig(:,4)*lambda1(end,4);
out(1)    = (phi(1,j) - sigLambda1(1))./sig(1,1);
for i = 2:k
    out(i) = (phi(i,j)-(sig(i,1:i-1)*out(1:i-1))- sigLambda1(i))./sig(i,i);
end
end