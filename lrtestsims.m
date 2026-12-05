function [p,LRStatistics] = lrtestsims(R1,R2,dim1,dim2)
T = size(R1,1); 
K = size(R1,2); 
% omega.restricted = 0; 
% omega.unrestricted = 0; 
% for j = 1:K
%     R1(:,j) = R1(:,j) - mean(R1(:,j)); 
% end
% for j = 1:size(R2,2)
%     R2(:,j) = R2(:,j) - mean(R2(:,j)); 
% end

% for j =1: T
%     omega.restricted   = omega.restricted + R1(j,:)'*R1(j,:);
%     omega.unrestricted   = omega.unrestricted + R2(j,:)'*R2(j,:);
% end   
% omega.restricted = (T^-1)*(omega.restricted +omega.restricted')/2;
% omega.unrestricted = (T^-1)*(omega.unrestricted +omega.unrestricted')/2;
% LRStatistics1 = -(T-1-dim1-dim2)*(log(det(omega.unrestricted))-log(det(omega.restricted))); 
LRStatistics = (T-1-dim1-dim2)*(log(det(cov(R1)))-log(det(cov(R2)))); 
p = chi2cdf(LRStatistics,K*dim2);  
% p.p1 = chi2cdf(LRStatistics1,K*dim2); 
 
end
