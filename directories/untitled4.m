clear
clc

x = -2:.1:2;
y = -2.5:.1:2.5;
for j = 1:size(x,2)
    for jj = 1:size(y,2)
        Z(j,jj) = ex21(x(j),y(jj));
    end
end
                                             