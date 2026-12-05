function data = updateYieldData(option)

dateLast = datenum(option.dateLast, 'yyyy-mm-dd');
dataTemp=xlsread('data\data_last.xlsx');

dateExcelTemp = dataTemp(2:end, 1);
dateMatlabTemp = x2mdate(dateExcelTemp);

indKeepDate = dateMatlabTemp <= dateLast;

yieldTemp = dataTemp(2:end, 2:end);

dataUpdateTemp=xlsread('data\data_update.xlsx');
dateUpdateExcelTemp = dataUpdateTemp(2:end, 1);
dateUpdateMatlabTemp = x2mdate(dateUpdateExcelTemp);
yieldUpdateTemp = dataUpdateTemp(2:end, 2:end);


% Only keep data update after dateLast
dateUpdateExcel = dateUpdateExcelTemp((dateUpdateMatlabTemp>dateLast), :);
dateUpdateMatlab = dateUpdateMatlabTemp((dateUpdateMatlabTemp>dateLast), :);


data.maturity = dataTemp(1, 2:end);

% Transform par coupon bond to zero-coupon bond if necessary
if (strcmp(option.zeroCoupon,'false'))
   yieldUpdateTemp = parToZero(data.maturity, yieldUpdateTemp); 
end


yieldUpdate = yieldUpdateTemp((dateUpdateMatlabTemp>dateLast), :) / ...
              option.scaleFactor;
% When data are reported in percentage points, re-scaling is made
% (scaleFactor = 100 in that case). Otherwise, set scaleFactor = 1


data.date = [dateMatlabTemp(indKeepDate); dateUpdateMatlab];
dateExcel = [dateExcelTemp(indKeepDate); dateUpdateExcel];
data.yields = [yieldTemp(indKeepDate, :); yieldUpdate];

% Organize data to output to Excel
columnHeaders = [{'date string'}, {'date'}, num2cell(data.maturity)];             

outputData = [cellstr(datestr(data.date,'yyyy-mm-dd')), ...
              num2cell(dateExcel), num2cell(data.yields)];
                
outputExcel = [columnHeaders; outputData];
xlswrite('data\data_new.xlsx', outputExcel);
save('data\data_last.mat', 'data');

end