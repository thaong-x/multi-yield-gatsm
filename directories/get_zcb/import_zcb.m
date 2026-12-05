% Country yields

clear 
clc
 

% India 
 data.india.maturities = [0.25,0.5,1:5,7, 10];
 data.india.zcy = parToZero(data.india.maturities, xlsread('BVAL_SOVEREIGN','India','B5420:J7439'))/100;
 data.india.dates_txt = datestr(xlsread('BVAL_SOVEREIGN','India','A5420:A7439')+693960,'dd/mm/yyyy');
 data.india.dates    = xlsread('BVAL_SOVEREIGN','India','A5420:A7439')+693960;
 xlswrite('ZCB_SOVEREIGN.xlsx',data.india.zcy,'India','B5420:J7439')
  
% Brasil 
 data.brasil.maturities = [0.25,0.5,1:5,7:10];
 data.brasil.zcy = parToZero(data.brasil.maturities, xlsread('BVAL_SOVEREIGN','Brazil_USD','B1812:L7439'))/100;
 data.brasil.dates_txt = datestr(xlsread('BVAL_SOVEREIGN','Brazil_USD','A1812:A7439')+693960,'dd/mm/yyyy');
 data.brasil.dates    = xlsread('BVAL_SOVEREIGN','Brazil_USD','A1812:A7439')+693960;
 xlswrite('ZCB_SOVEREIGN.xlsx',data.brasil.zcy,'Brazil_USD','B1812:L7439')
  
% South Africa 
 data.southafrica.maturities = [0.25,0.5,1:5,7:10];
 data.southafrica.zcy = parToZero(data.southafrica.maturities, xlsread('BVAL_SOVEREIGN','South Africa','B1308:L7439'))/100;
 data.southafrica.dates_txt = datestr(xlsread('BVAL_SOVEREIGN','South Africa','A1308:A7439')+693960,'dd/mm/yyyy');
 data.southafrica.dates    = xlsread('BVAL_SOVEREIGN','South Africa','A1308:A7439')+693960;
 xlswrite('ZCB_SOVEREIGN.xlsx',data.southafrica.zcy,'South Africa','B1308:L7439')

 % New_Zealand 
 data.newzealand.maturities = [0.25,0.5,1:5,7:10];
 data.newzealand.zcy = parToZero(data.newzealand.maturities, xlsread('BVAL_SOVEREIGN','New_Zealand','B1308:L7439'))/100;
 data.newzealand.dates_txt = datestr(xlsread('BVAL_SOVEREIGN','New_Zealand','B1308:L7439')+693960,'dd/mm/yyyy');
 data.newzealand.dates    = xlsread('BVAL_SOVEREIGN','New_Zealand','B1308:L7439')+693960;
 xlswrite('ZCB_SOVEREIGN.xlsx',data.newzealand.zcy,'New_Zealand','B1308:L7439')
%% Needs to be adjusted...
 % France 
 data.france.maturities = [0.25,0.5,1:5,7:10];
 data.france.zcy = parToZero(data.france.maturities, xlsread('BVAL_SOVEREIGN','France','B1308:L7439'))/100;
 data.france.dates_txt = datetime(txt(1308:end,1),'InputFormat','dd/MM/yyyy');
 data.france.dates = datenum(txt(1308:7439,1),'dd/mm/yyyy');
 xlswrite('ZCB_SOVEREIGN.xlsx',data.france.zcy,'France','B1308:L7439')

  % Japan 
 data.japan.maturities = [0.25,0.5,1:5,7:10];
 data.japan.zcy = parToZero(data.japan.maturities, xlsread('BVAL_SOVEREIGN','Japan','B1308:L7439'))/100;
 data.japan.dates_txt = datetime(txt(1308:end,1),'InputFormat','dd/MM/yyyy');
 data.japan.dates = datenum(txt(1308:7439,1),'dd/mm/yyyy');
 xlswrite('ZCB_SOVEREIGN.xlsx',data.japan.zcy,'Japan','B1308:L7439')

  % Canada 
 data.canada.maturities = [0.25,0.5,1:5,7:10];
 data.canada.zcy = parToZero(data.canada.maturities, xlsread('BVAL_SOVEREIGN','Canada','B1308:L7439'))/100;
 data.canada.dates_txt = datetime(txt(1308:end,1),'InputFormat','dd/MM/yyyy');
 data.canada.dates = datenum(txt(1308:7439,1),'dd/mm/yyyy');
 xlswrite('ZCB_SOVEREIGN.xlsx',data.canada.zcy,'Canada','B1308:L7439')

  % US 
 data.us.maturities = [0.25,0.5,1:5,7:10];
 data.us.zcy = parToZero(data.us.maturities, xlsread('BVAL_SOVEREIGN','US','B1308:L7439'))/100;
 data.us.dates_txt = datetime(txt(1308:end,1),'InputFormat','dd/MM/yyyy');
 data.us.dates = datenum(txt(1308:7439,1),'dd/mm/yyyy');
 xlswrite('ZCB_SOVEREIGN.xlsx',data.us.zcy,'US','B1308:L7439')

  % UK 
 data.uk.maturities = [0.25,0.5,1:5,7:10];
 data.uk.zcy = parToZero(data.uk.maturities, xlsread('BVAL_SOVEREIGN','UK','B1308:L7439'))/100;
 data.uk.dates_txt = datetime(txt(1308:end,1),'InputFormat','dd/MM/yyyy');
 data.uk.dates = datenum(txt(1308:7439,1),'dd/mm/yyyy');
 xlswrite('ZCB_SOVEREIGN.xlsx',data.uk.zcy,'UK','B1308:L7439')

  % Belgium 
 data.belgium.maturities = [0.25,0.5,1:5,7:10];
 data.belgium.zcy = parToZero(data.belgium.maturities, xlsread('BVAL_SOVEREIGN','Belgium','B1308:L7439'))/100;
 data.belgium.dates_txt = datetime(txt(1308:end,1),'InputFormat','dd/MM/yyyy');
 data.belgium.dates = datenum(txt(1308:7439,1),'dd/mm/yyyy');
 xlswrite('ZCB_SOVEREIGN.xlsx',data.belgium.zcy,'Belgium','B1308:L7439')

  % Germany 
 data.germany.maturities = [0.25,0.5,1:5,7:10];
 data.germany.zcy = parToZero(data.germany.maturities, xlsread('BVAL_SOVEREIGN','Germany','B1308:L7439'))/100;
 data.germany.dates_txt = datetime(txt(1308:end,1),'InputFormat','dd/MM/yyyy');
 data.germany.dates = datenum(txt(1308:7439,1),'dd/mm/yyyy');
 xlswrite('ZCB_SOVEREIGN.xlsx',data.germany.zcy,'Germany','B1308:L7439')


  % Russia 
 data.russia.maturities = [0.25,0.5,1:5,7:10];
 data.russia.zcy = parToZero(data.russia.maturities, xlsread('BVAL_SOVEREIGN','Russia','B4227:L7439'))/100;
 data.russia.dates_txt = datetime(txt(4227:end,1),'InputFormat','dd/MM/yyyy');
 data.russia.dates = datenum(txt(4227:7439,1),'dd/mm/yyyy');
 xlswrite('ZCB_SOVEREIGN.xlsx',data.russia.zcy,'Russia','B4227:L7439')

 
   % Turkey 
 data.turkey.maturities = [0.25,0.5,1:5];
 data.turkey.zcy = parToZero(data.turkey.maturities, xlsread('BVAL_SOVEREIGN','Turkey','B3622:H7439'))/100;
 data.turkey.dates_txt = datetime(txt(3622:end,1),'InputFormat','dd/MM/yyyy');
 data.turkey.dates = datenum(txt(3622:7439,1),'dd/mm/yyyy');
 xlswrite('ZCB_SOVEREIGN.xlsx',data.turkey.zcy,'Turkey','B3622:H7439')

 
   % Mexico 
 data.mexico.maturities = [0.25,0.5,1:5,7:10];
 data.mexico.zcy = parToZero(data.mexico.maturities, xlsread('BVAL_SOVEREIGN','Mexico','B3105:L7439'))/100;
 data.mexico.dates_txt = datetime(txt(3105:end,1),'InputFormat','dd/MM/yyyy');
 data.mexico.dates = datenum(txt(3105:7439,1),'dd/mm/yyyy');
 xlswrite('ZCB_SOVEREIGN.xlsx',data.mexico.zcy,'Mexico','B3105:L7439')


    % Italy 
 data.italy.maturities = [0.25,0.5,1:5,7:10];
 data.italy.zcy = parToZero(data.italy.maturities, xlsread('BVAL_SOVEREIGN','Italy','B1581:L7439'))/100;
 data.italy.dates_txt = datetime(txt(1581:end,1),'InputFormat','dd/MM/yyyy');
 data.italy.dates = datenum(txt(1581:7439,1),'dd/mm/yyyy');
 xlswrite('ZCB_SOVEREIGN.xlsx',data.italy.zcy,'Italy','B1581:L7439')



   % Australia 
 data.australia.maturities = [0.25,0.5,1:5,7:10];
 data.australia.zcy = parToZero(data.australia.maturities, xlsread('BVAL_SOVEREIGN','Australia','B1323:L7439'))/100;
 data.australia.dates_txt = datetime(txt(1323:end,1),'InputFormat','dd/MM/yyyy');
 data.australia.dates = datenum(txt(1323:7439,1),'dd/mm/yyyy');
 xlswrite('ZCB_SOVEREIGN.xlsx',data.australia.zcy,'Australia','B1323:L7439')

 
    % Norway 
 data.norway.maturities = [0.25,0.5,1:5,7:10];
 data.norway.zcy = parToZero(data.norway.maturities, xlsread('BVAL_SOVEREIGN','Norway','B1895:L7439'))/100;
 data.norway.dates_txt = datetime(txt(1895:end,1),'InputFormat','dd/MM/yyyy');
 data.norway.dates = datenum(txt(1895:7439,1),'dd/mm/yyyy');
 xlswrite('ZCB_SOVEREIGN.xlsx',data.norway.zcy,'Norway','B1895:L7439')


    % Thailand 
 data.thailand.maturities = [0.25,0.5,1:5,7:10];
 data.thailand.zcy = parToZero(data.thailand.maturities, xlsread('BVAL_SOVEREIGN','Thailand','B2140:L7439'))/100;
 data.thailand.dates_txt = datetime(txt(2140:end,1),'InputFormat','dd/MM/yyyy');
 data.thailand.dates = datenum(txt(2140:7439,1),'dd/mm/yyyy');
 xlswrite('ZCB_SOVEREIGN.xlsx',data.thailand.zcy,'Thailand','B2140:L7439')

 
    % South_Korea 
 data.southkorea.maturities = [0.25,0.5,1:5,7:10];
 data.southkorea.zcy = parToZero(data.southkorea.maturities, xlsread('BVAL_SOVEREIGN','South_Korea','B2271:L7439'))/100;
 data.southkorea.dates_txt = datetime(txt(2271:end,1),'InputFormat','dd/MM/yyyy');
 data.southkorea.dates = datenum(txt(2271:7439,1),'dd/mm/yyyy');
 xlswrite('ZCB_SOVEREIGN.xlsx',data.southkorea.zcy,'South_Korea','B2271:L7439')

    % China 
 data.china.maturities = [0.25,0.5,1:5,7:10];
 data.china.zcy = parToZero(data.southkorea.maturities, xlsread('BVAL_SOVEREIGN','China','B3125:L7439'))/100;
 data.china.dates_txt = datetime(txt(3125:end,1),'InputFormat','dd/MM/yyyy');
 data.china.dates = datenum(txt(3125:7439,1),'dd/mm/yyyy');
 xlswrite('ZCB_SOVEREIGN.xlsx',data.china.zcy,'China','B3125:L7439')

 % countries = {'Brazil_USD','Russia','Brazil_USD','Turkey','Mexico','Italy',...
%     'Belgium','Germany','Germany','US','UK','Japan','Canada'...
%     ,'Australia','New_Zealand','Norway','Thailand','South_Korea'};
% for j = 1:size(countries)
%     switch countries
%         case 'Turkey'
%             initialNum = 3619; 
%             finalNum   = 7439; 
%             initialTxt = 3619; 
%             finalTxt   = 7439; 
%            data.(countries(j)).maturities = [0.25,0.5,1:5,7:10];
%         otherwise
%            data.(countries(j)).maturities = [0.25,0.5,1:5];
%     end
%            data.(countries(j)).zcy = parToZero([0.25,0.5,1:5,7:10], xlsread('BVAL_SOVEREIGN',countries(j),[initialTxt,num2Str(initialNum)]'B1812:L7439'))/100;
%            data.(countries(j)).maturities_txt = [0.25,0.5,1:5,7:10];
%            data.(countries(j)).maturities_txt = [0.25,0.5,1:5,7:10];
%            data.(countries(j)).maturities_txt = [0.25,0.5,1:5,7:10];
% end

% exceldate = m2xdate(dates.weekly);
