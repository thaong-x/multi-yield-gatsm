function OUT = varestimateexogshort(y,l,exog)
[N,T] = size(y);
z     = [lagmatrix1(y,l) exog];
if N>T, y=y'; end
[N,T]=size(y);% Number of row and columns of y
OUT.y0    = y(:,1);
OUT.yMean = mean(y,2);
OUT.y     = y(:,(l+1:end));
% if mdl.zeroRestrictions==0 % if no zero restrictions, all parameters are free
OUT.b     = OUT.y*z/(z'*z);% Estimate coefficients
OUT.varianceSum = zeros(N);% Preallocate variance
for j=1:(T-l),% Estimate variance and errors
    OUT.errors(:,j) = OUT.y(:,j)-OUT.b*z(j,:)';
    OUT.varianceSum = OUT.varianceSum + OUT.errors(:,j) * OUT.errors(:,j)';
end
OUT.variance      = ((T-l)^(-1)) * OUT.varianceSum;
[~, OUT.sigma]     = checkcov(OUT.variance,'sqrt');

OUT.errors     = OUT.y-OUT.b*z';
OUT.variance   = cov(OUT.errors',1);
[~, OUT.sigma] = checkcov(OUT.variance,'sqrt');

zzsum = zeros(size(z,2));
for j=1:(T-l),% Estimate Standard Errors
    zzsum = zzsum + z(j,:)' * z(j,:);
end
OUT.stErrors       = sqrt(diag(OUT.variance)*diag(inv(zzsum))');

