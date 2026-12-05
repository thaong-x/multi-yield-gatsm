function out = lambda1func(phi,sig,j,k)
out       = zeros(k,1);
out(1)    = phi(1,j)./sig(1,1);
for i = 2:k
    out(i) = (phi(i,j)-(sig(i,1:i-1)*out(1:i-1)))./sig(i,i);
end
end