function y = timeperiods(x,z,f)
xMin =  min(x);
xMax =  max(x);
%x    =  xMin:1/4:xMax;
yMin =  floor((xMin - z)*f);
yMax =  floor((xMax - z)*f);
y    =  yMin:yMax + 1;
y = y(2:end);
end