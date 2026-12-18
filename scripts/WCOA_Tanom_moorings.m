% This script loads historical NH-10 temperature data and adds most recent data
% obtained from the OOI thredds server using ooi_thredds_to_python.
% Additional mooring sites identified by WCOA Workshop attendees are also included. 
% Daily climatologies are calculated, smoothed using a Lanczos filter,
% then anomalies are calculated, standardized by the smoothed daily climatology
% of the anomaly standard deviation, then the final product is the 90-day
% running mean smoothed standardized anomaly.
clear; close all 

clim_period = [datetime(2007,1,1) datetime(2025,12,31)];    % Climatology baseline period
plotRange = 'full';                                         % 'full' to plot the full time range 
                                                            % for each dataset; 'clim' to plot only 
                                                            % the climatology period
dataPath = '~/Desktop/NHLine/Temperature/WCOA_Temp_Indicator/data/';
ooiDataPath = '~/Desktop/ooidata/python/output/ctd/';
outputPath = '~/Desktop/NHLine/Temperature/WCOA_Temp_Indicator/output/';

% List mooring sites
siteFlag{1} = 'delmar';             siteName{1} = 'Del Mar';                      
siteFlag{2} = 'monterey';           siteName{2} = 'Monterey';
siteFlag{3} = 'newport';            siteName{3} = 'Newport';                  
siteFlag{4} = 'washington';         siteName{4} = 'Washington';  
%siteFlag{4} = 'puget';             siteName{4} = 'Puget Sound';  

% Additional text tags for figure filenames and titles
siteTag = num2cell(siteFlag); titleTag = num2cell(siteName);

% Set up line colors based on cmocean phase colormap
colors = cmocean('phase',8); 
gold = colors(1,:); red = colors(2,:); magenta = colors(3,:); 
purple = colors(4,:); blue = colors(5,:); green = colors(7,:); 

% Based on assessment of all 6 Puget Sound sites, omit the 2 shallow sites and group other sites based on the 
% amplitude of the seasonal cycle at the surface and the amplitude and phase of the seasonal cycle near the bottom
if any(strcmp(siteFlag,'puget'))
avgNum = 2;                                     % # of Puget Sound sites to plot after averaging sites
                                                % Set avgNum = 6 to plot all Puget Sound sites
avgInd = [1 5; ...                              % Point Wells and Hansville 
          4 6];                                 % Hoodsport and Dabob Bay
elseif any(strcmp(siteFlag,'washington'))
avgNum = 3;                                     % # of Washington sites to process
                                                % Set avgNum = 4 to include all sites
                                                % Order is NDBC 46041, OOI CE07, 
                                                % Cha'ba, and OCNMS CE042
else
avgNum = 1;
end
saveIndexNum = length(siteName);
dailySurf = cell(1,saveIndexNum);
dailyBot = cell(1,saveIndexNum);
dailyTime = cell(1,saveIndexNum);
finalAnomSurf = cell(1,saveIndexNum);
finalAnomBot = cell(1,saveIndexNum);
timeAnom = cell(1,saveIndexNum);

% Set filter types and window lengths for smoothing climatologies and final anomaly product
filterType = 'running_mean';            % 'running_mean' or 'lanczos' filter for daily climatology
                                        % (running mean filter is used for all other smoothing)
filterDirection = 'centered';           % 'centered' or 'trailing' for standardized anomaly filter
                                        % (centered running mean is used for all other smoothing)
winLength = 90;                         % Window length (days) to smooth daily climatology 
                                        % and standard deviation of anomalies 
switch filterDirection
    case 'centered'
        winLengthAnomaly = 30;          % Window length (days) to smooth standardized anomaly (final product) 
    case 'trailing'
        winLengthAnomaly = [30-1, 0];   % Window length (days) to smooth standardized anomaly (final product) 
end
winLengthDaily = 7;                     % Window length (days) to smooth daily temperature values in annual plots
minCoverage = 0.75;                     % Percentage of daily anomaly values that must exist inside  
                                        % the window in order to retain smoothed values for 
                                        % standardized anomaly (final product)
maxGapDays = 30;                        % Maximum gap size (days) of anomalies to be interpolated with 
                                        % smoothing filter so small gaps are filled (gaps that remain are
                                        % (1-minCoverage)*maxGapDays or shorter)
smooth_anomaly_step = 'after';          % Smooth anomalies before standardizing with 'before'
                                        % Smooth anomalies after standardizing with 'after'
saveSiteFigs = false;                    % Flag to save all intermediate figures for each site

fill_surface_oisst = true;             % Flag to fill gaps in surface temperature using OISST

maxGap = 6/24;                          % Maximum allowable gap in data when interpolating to consistent timebase (days)

load(fullfile(outputPath,'oisst_anomalies.mat'),'oisst')

for siteLoop = 1:length(siteFlag)
figurePath = ['~/Desktop/NHLine/Temperature/WCOA_Temp_Indicator/figures/moorings/',siteFlag{siteLoop},'/'];
switch siteFlag{siteLoop}
    case 'delmar'
        surfaceDepth = 5;
        subsurfaceDepth = 70;                           % Depth for mooring subsurface temperature analysis
    case 'monterey'
        surfaceDepth = 1;                               % Surface Del Mar temperature has a long gap in 2026
        subsurfaceDepth = 80;                           % Subsurface depth aligned with other mooring sites isobaths
        %subsurfaceDepth = 300;                          % True bottom depth at M1
    case 'washington'
        subsurfaceDepth = '80-90';
    case 'puget'
        subsurfaceDepth = [80; 35; 25; 79; 79; 80];     % Depth for ORCA moorings subsurface temperature analysis
                                                        % (mooring order is NPBY1, NBPY2, ORCA1, ORCA2, ORCA3, ORCA4)
        if avgNum == 2
            colors = [red;
                      purple];
            siteTag{siteLoop} = {"PointWells_Hansville","Hoodsport_DabobBay"};
            titleTag{siteLoop} = {"Point Wells & Hanville","Hoodsport & Dabob Bay"};
        end
end

switch siteFlag{siteLoop}
    case 'puget'
files = dir(fullfile(dataPath,'/orca/*.nc'));  
files = fullfile({files.folder}, {files.name});
for i = 1:length(files)
    file = files{i};
    time = ncread(file,'cast_start_time')/86400+datenum(1970,1,1);
    depth = ncread(file,'depth');
    temp = ncread(file,'sea_water_temperature'); temp(find(temp < 0)) = NaN;
    ind = find(depth == 5);             
    tempSurfDum{i} = temp(ind,:); timeDum{i} = time;
    ind = find(depth == subsurfaceDepth(i));
    tempBotDum{i} = temp(ind,:);  
clear time depth temp        
end
time = min(cellfun(@(x) min(x, [], 'all'), timeDum)):1/24:max(cellfun(@(x) max(x, [], 'all'), timeDum));
tempS = NaN(length(files),length(time));
tempB = NaN(length(files),length(time));
for i = 1:length(files)
    tempS(i,:) = FillData(timeDum,tempSurfDum,time);
    tempB(i,:) = FillData(timeDum,tempBotDum,time);
end
if avgNum == length(files)
    tempSurf = tempS;
    tempBot = tempB;
else
    tempSurf = NaN(avgNum,length(time));
    tempBot = NaN(avgNum,length(time));
    for i = 1:avgNum
        tempSurf(i,:) = nanmean(tempS(avgInd(i,:),:),1);
        tempBot(i,:) = nanmean(tempB(avgInd(i,:),:),1);
    end
end
clear tempSurfDum tempBotDum timeDum tempS tempB
    case 'washington'
% NDBC 46041 (surface data only)
file = fullfile(dataPath,'capeelizabeth-mooring.nc');
timeS = double(ncread(file,'time'))/86400+datenum(1970,1,1);
tempS = ncread(file,'sea_water_temperature');
timeSurf = timeS(1):1/24:datenum(2026,12,31,23,0,0); 
timeSurf = timeSurf(:); timeBot = timeSurf;
tempSurf = NaN(length(timeSurf),avgNum);
tempBot = NaN(length(timeSurf),avgNum);
tempSurf(:,1) = FillData(timeS,tempS,maxGap,timeSurf);
clear timeS tempS

% OOI CE07 mooring
ooi_files = dir(fullfile(ooiDataPath,'*.nc'));
ooi_files = {ooi_files.name};
fullPaths = cellfun(@(x) fullfile(ooiDataPath, x), ooi_files, 'UniformOutput', false);
fileMetadata = cell2mat(cellfun(@dir, fullPaths, 'UniformOutput', false));
ind = find(contains(ooi_files,'metbk') & contains(ooi_files,'CE07'));
[~, latestIdx] = max([fileMetadata(ind).datenum]); ind = ind(latestIdx);
file = char(fullPaths(ind));
timeS = ncread(file,'time')/86400+datenum(1970,1,1);
tempS = ncread(file,'sea_surface_temperature');
tempS_qc = ncread(file,'sea_surface_temperature_qc_results');
tempS(tempS_qc == 4) = NaN;
if avgNum > 1
tempSurf(:,2) = FillData(timeS,tempS,maxGap,timeSurf);
end
clear tempS timeS tempS_qc

ind = find(contains(ooi_files,'MFD37') & contains(ooi_files,'CE07'));
[~, latestIdx] = max([fileMetadata(ind).datenum]); ind = ind(latestIdx);
file = char(fullPaths(ind));
timeB = ncread(file,'time')/86400+datenum(1970,1,1);
tempB = ncread(file,'sea_water_temperature');
tempB_qc = ncread(file,'sea_water_temperature_qc_results');
tempB(tempB_qc == 4) = NaN;
if avgNum > 1
tempBot(:,2) = FillData(timeB,tempB,maxGap,timeBot);
end
clear tempB timeB tempB_qc

% Cha'ba mooring
% Surface Temperature
file = fullfile(dataPath,'chaba/chaba.txt');
data = readtable(file);
timeS = datenum(data.Var1); 
dt = diff(timeS)*24;
tempS = data.Var7;
if avgNum > 2
tempSurf(:,3) = FillData(timeS,tempS,median(dt)+1,timeSurf);
end
clear tempS timeS data

% Bottom Temperature
file = fullfile(dataPath,'chaba/chaba_sbe37_historic.nc');
timeB = ncread(file,'time')/86400+datenum(1970,1,1);
tempB = ncread(file,'sea_water_temperature');
tempB_qc = ncread(file,'sea_water_temperature_qc_aggregate');
tempB(tempB_qc == 4) = NaN;
% Data quality issues with unrealistic values in these data
tempB(tempB > 10) = NaN;
[ii,ia,~] = unique(timeB);
tempB = FillData(ii,tempB(ia),maxGap,timeBot);
clear tempB_qc ii ia 

file = fullfile(dataPath,'chaba/chaba_wqm_historic.nc');
timeB2 = ncread(file,'time')/86400+datenum(1970,1,1);
tempB2 = ncread(file,'sea_water_temperature');
tempB_qc = ncread(file,'sea_water_temperature_qc_aggregate');
tempB2(tempB_qc == 4) = NaN;
% Data quality issues with unrealistic values in these data
tempB2(tempB2 > 8 | tempB2 < 5) = NaN;
[ii,ia,~] = unique(timeB2);
tempB2 = FillData(ii,tempB2(ia),maxGap,timeBot);
clear tempB_qc ii ia 

file = fullfile(dataPath,'chaba/chaba-mooring.nc');
timeB3 = ncread(file,'time')/86400+datenum(1970,1,1);
depthB3 = ncread(file,'depth');
ind = find(depthB3 >= 80 & depthB3 <= 90);
tempB3 = ncread(file,'sea_water_temperature');
tempB_qc = ncread(file,'sea_water_temperature_qc_aggregate');
tempB3(tempB_qc == 4) = NaN;
timeB3 = timeB3(ind);
tempB3 = tempB3(ind);
tempB3 = FillData(timeB3,tempB3,maxGap,timeBot);
clear tempB_qc in depthB3

% Load crawler mat files to fill in at Cha'ba
years = 2012:2024; timeCat = []; tempCat = [];
for i = 1:length(years)
    file = [fullfile([dataPath,'chaba/NM',num2str(years(i)),'.mat'])];
    load(file)
    timeC = DUST.dtnumI;
    depthC = DUST.z;
    ind = find(depthC >= 80 & depthC <= 90);
    tempC = mean(DUST.tM(ind,:),1,'omitnan');
    timeCat = [timeCat timeC];
    tempCat = [tempCat tempC];
end
[ii,ia,~] = unique(timeCat);
tempCat = FillData(ii,tempCat(ia),maxGap,timeBot);
clear DUST

% Merge Cha'ba time series
bad = find(isnan(tempB) & isfinite(tempB2));
tempB(bad) = tempB2(bad);
bad = find(isnan(tempB) & isfinite(tempB3));
tempB(bad) = tempB3(bad);
bad = find(isnan(tempB) & isfinite(tempCat));
tempB(bad) = tempCat(bad);

tempBot(:,3) = tempB;
clear tempB tempB2 tempB3 timeB timeB2 timeB3 bad

% OCNMS CE042 mooring
file = fullfile(dataPath,'CE042_processed.nc');
time = ncread(file,'time')/24+datenum(2000,1,1); 
temp = ncread(file,'temperature'); 
temp_qc = ncread(file,'temperature_flag'); 
tempS = temp(1,:);
tempB = temp(end,:);
tempS_qc = temp_qc(1,:);
tempB_qc = temp_qc(end,:);
tempS(tempS_qc == 4) = NaN; 
tempB(tempB_qc == 4) = NaN;

if avgNum > 3
tempSurf(:,4) = interp1(time,tempS,timeSurf)';
tempBot(:,4) = interp1(time,tempB,timeBot)';
end

clear time temp temp_qc tempS tempB tempS_qc tempB_qc

tt1 = timetable(datetime(timeSurf,'convertFrom','datenum'), tempSurf);
tt2 = timetable(datetime(timeBot,'convertFrom','datenum'), tempBot);
tt = synchronize(tt1, tt2, 'daily','mean'); 
time = tt.Time; tempSurf = tt.tempSurf'; tempBot = tt.tempBot'; 
clear tt1 tt2 tt

    case 'delmar'
file = fullfile(dataPath,[siteFlag{siteLoop},'-mooring.nc']);
lat = median(ncread(file,'latitude'));
lon = median(ncread(file,'longitude'));
time = ncread(file,'time')/86400+datenum(1970,1,1);
depth = -ncread(file,'z');
temp = ncread(file,'sea_water_temperature');
temp_qc = ncread(file,'sea_water_temperature_qc_agg');
temp(temp_qc == 4) = NaN; temp(temp <= 0) = NaN;
ind = find(depth == surfaceDepth);             
tempSurf = temp(ind); timeSurf = time(ind);
ind = find(depth == subsurfaceDepth);
tempBot = temp(ind);  timeBot = time(ind);
tt1 = timetable(datetime(timeSurf,'convertFrom','datenum'), tempSurf);
tt2 = timetable(datetime(timeBot,'convertFrom','datenum'), tempBot);
tt = synchronize(tt1, tt2, 'daily','mean'); 
time = tt.Time; tempSurf = tt.tempSurf'; tempBot = tt.tempBot'; 
% Fill subsurface Del Mar gaps with CUGN glider line 90
gliderFile = fullfile(dataPath,'CUGN_line_90.nc');
gliderRadiusKm = 25;
gliderHalfWindowHours = 24;
gliderMooringLat = median(ncread(file,'latitude'),'all','omitnan');
gliderMooringLon = median(ncread(file,'longitude'),'all','omitnan');
[dumTime,dumTemp,gliderFilled,gliderN] = ...
    fill_gaps_cugn(gliderMooringLat,gliderMooringLon,time,tempBot,gliderFile, ...
    gliderRadiusKm,gliderHalfWindowHours,'TargetDepthM',subsurfaceDepth);
gliderTimeFilled = dumTime(gliderFilled);
gliderTempFilled = dumTemp(gliderFilled);
tempBot = dumTemp';
clear temp temp_qc tt1 tt2 tt

    case 'monterey'
file = fullfile(dataPath,[siteFlag{siteLoop},'-mooring.nc']);
time = ncread(file,'time')/86400+datenum(1970,1,1);
depth = -ncread(file,'z');
temp = ncread(file,'sea_water_temperature');
temp_qc = ncread(file,'sea_water_temperature_qc_agg');
temp(temp_qc == 4) = NaN; temp(temp <= 0) = NaN;
ind = find(depth == surfaceDepth);             
tempSurf = temp(ind); timeSurf = time(ind);
ind = find(depth == subsurfaceDepth);
tempBot = temp(ind);  timeBot = time(ind);
tt1 = timetable(datetime(timeSurf,'convertFrom','datenum'), tempSurf);
tt2 = timetable(datetime(timeBot,'convertFrom','datenum'), tempBot);
tt = synchronize(tt1, tt2, 'daily','mean'); 
time = tt.Time; tempSurf = tt.tempSurf'; tempBot = tt.tempBot'; 
clear temp temp_qc tt1 tt2 tt

    case 'newport'
% Load temperature from most recent OOI netcdf files 
ooi_files = dir(fullfile(ooiDataPath,'*.nc'));
ooi_files = {ooi_files.name};
fullPaths = cellfun(@(x) fullfile(ooiDataPath, x), ooi_files, 'UniformOutput', false);
fileMetadata = cell2mat(cellfun(@dir, fullPaths, 'UniformOutput', false));

ind = find(contains(ooi_files,'metbk') & contains(ooi_files,'CE02'));
[~, latestIdx] = max([fileMetadata(ind).datenum]); ind = ind(latestIdx);
file = char(fullPaths(ind));
timeS = ncread(file,'time')/86400+datenum(1970,1,1);
tempS = ncread(file,'sea_surface_temperature');
tempS_qc = ncread(file,'sea_surface_temperature_qc_results');
tempS(tempS_qc == 4) = NaN;

ind = find(contains(ooi_files,'LJ0') & contains(ooi_files,'CE02'));
[~, latestIdx] = max([fileMetadata(ind).datenum]); ind = ind(latestIdx);
file = char(fullPaths(ind));
timeB = ncread(file,'time')/86400+datenum(1970,1,1);
tempB = ncread(file,'sea_water_temperature');
tempB_qc = ncread(file,'sea_water_temperature_qc_results');
tempB(tempB_qc == 4) = NaN;
clear tempS_qc tempB_qc latestIdx 

% Fill gaps with NaN and interpolate to hourly timebase
extend_time = floor(min([timeS;timeB])*24)/24:1/24:datenum(2026,12,31,23,0,0);
tempS = FillData(timeS,tempS,maxGap,extend_time);
tempB = FillData(timeB,tempB,maxGap,extend_time);
clear timeS timeB dum ind bad 

% Load original 1997-2021 concatenated time series (identical to published Zenodo file)
file = fullfile(dataPath,'nh10_hourly_data_1997_2021.nc');
time = ncread(file,'time')/86400+datenum(1970,1,1);
temp = ncread(file,'temperature');
ind = min(find(~isnan(temp(:,2))));
time = time(ind:end);
temp = temp(ind:end,:)';

time_new = time(1):1/24:extend_time(end); ind = find(time < extend_time(1));
tempSurf = [nanmean(temp(1:2,ind),1) tempS]; 
tempBot = [nanmean(temp(36:41,ind),1) tempB]; 
time = time_new; 
time = datetime(time,'convertFrom','datenum')';
clear temp tempS tempB timeS timeB extend_time time_new  
end

%% Calculate daily climatology of temperature
TT = timetable(time,tempSurf',tempBot');
TT = renamevars(TT, 'Var1', 'TempSurf'); TT = renamevars(TT, 'Var2', 'TempBot'); 
dailyTT = retime(TT, 'daily', 'mean');
if fill_surface_oisst
    switch siteFlag{siteLoop}
        case 'washington'
    dum(:,1) = oisst.SST{4};
    dum(:,2) = oisst.SST{5};
    dum(:,3) = oisst.SST{6};
    TToisst = timetable(oisst.time,dum); 
    TToisst = renamevars(TToisst, 'Var1', 'SST'); 
    TT = synchronize(dailyTT, TToisst, 'first', 'fillwithmissing');
    A = TT.TempSurf;
    B = TT.SST;
    for i = 1:avgNum
         missing = isnan(A(:,i)) & ~isnan(B(:,i));
         A(missing,i) = B(missing,i);
    end
    otherwise
    TToisst = timetable(oisst.time,oisst.SST{siteLoop}); 
    TToisst = renamevars(TToisst, 'Var1', 'SST'); 
    TT = synchronize(dailyTT, TToisst, 'first', 'fillwithmissing');
    A = TT.TempSurf;
    B = TT.SST;
    missing = isnan(A) & ~isnan(B);
    A(missing) = B(missing);
    end
    dailyTT.TempSurf = A;    
end
include_ind = find(dailyTT.time >= clim_period(1) & dailyTT.time <= clim_period(2));
dayOfYearStr = string(dailyTT.time(include_ind), 'MM-dd');
dailyClimSurf = groupsummary(dailyTT.TempSurf(include_ind,:), dayOfYearStr, 'mean');
dailyClimBot = groupsummary(dailyTT.TempBot(include_ind,:), dayOfYearStr, 'mean');

% Replicate daily climatology in a dummy variable, then apply 
% filter and retain the middle section
SurfDummy = [dailyClimSurf; dailyClimSurf; dailyClimSurf];
BotDummy = [dailyClimBot; dailyClimBot; dailyClimBot];

dt = 1;          % Sampling interval (days)
T = 30;          % Half-window length (days)
N = length(dailyClimSurf);
switch filterType
    case 'running_mean'
        smoothClimSurf = movmean(SurfDummy, winLength, 'omitnan');
        smoothClimBot = movmean(BotDummy, winLength, 'omitnan');
        smoothClimSurf = smoothClimSurf(N+1:2*N,:);
        smoothClimBot = smoothClimBot(N+1:2*N,:);
    case 'lanczos'
% Compute Lanczos filter weights
fc = 1 / T;                     
M  = round(2 * T / dt);         
k  = (-M:M)';
weights = (2 * fc * sinc(2 * fc * k * dt)) .* sinc(k / M);
weights = weights / sum(weights);
filteredData = conv(SurfDummy, weights, 'same');
smoothClimSurf = filteredData(N+1:2*N,:);
filteredData = conv(BotDummy, weights, 'same');
smoothClimBot = filteredData(N+1:2*N,:);
end

% Calulate anomaly from smoothed daily climatology
dayLabels = unique(string(dailyTT.time, 'MM-dd')); 
[~, days] = ismember(string(dailyTT.time, 'MM-dd'), dayLabels);
anomSurf = dailyTT.TempSurf - smoothClimSurf(days,:);
anomBot = dailyTT.TempBot - smoothClimBot(days,:);
clear dailyClimSurf dailyClimBot SurfDummy BotDummy

%% Plot temperature time series and climatology
switch plotRange
    case 'full'
        plot_period = [min(time) datetime(2027,1,1)];   % Display the full period for each dataset                                                                                                                    
    case 'clim'
        plot_period = [clim_period(1) datetime(2027,1,1)];   % Display only the climatology period                                                                                                                    
end

figure(1); clf; set(gcf,'WindowStyle', 'normal') 
subplot(2,1,1); hold on
switch siteFlag{siteLoop}
    case {'puget'}
for i = 1:avgNum
    plot(dailyTT.time,dailyTT.TempSurf(i,:),'color',[colors(i,:) .5],'HandleVisibility','off'); 
end
for i = 1:avgNum
    plot(dailyTT.time,smoothClimSurf(days,i),'color',colors(i,:),'linewidth',2)
end
if avgNum == length(files)
    legend('Point Wells','Carr Inlet','Twanoh','Hoodsport','Hansville','Dabob Bay','Location','NorthWest','box','off')
else
    legend('Point Wells & Hansville','Hoodsport & Dabob Bay','Location','NorthWest','box','off')
end
        case 'washington'
for i = 1:avgNum
    plot(dailyTT.time,dailyTT.TempSurf(:,i),'color',colors(i*2-1,:),'linewidth',1.5); 
    legend('NDBC 46041','OOI CE07','Cha''ba','OCNMS CE042','Location','NorthWest','box','off')
end
    otherwise
plot(dailyTT.time,smoothClimSurf(days),'k','linewidth',1.5)
plot(dailyTT.time,dailyTT.TempSurf,'color',red); 
end
set(gca,'ylim',[6 25],'fontsize',16)
set(gca,'xlim',plot_period)
ylabel('\circC'); box on; grid on
tt = ['Surface Temperature at ',siteName{siteLoop}]; title(tt)
subplot(2,1,2); hold on
switch siteFlag{siteLoop}
    case 'puget'
for i = 1:avgNum
    plot(dailyTT.time,dailyTT.TempBot(:,i),'color',[colors(i,:) .5],'linewidth',1,'HandleVisibility','off'); 
end
for i = 1:avgNum
    plot(dailyTT.time,smoothClimBot(days,i),'color',colors(i,:),'linewidth',2)
end
set(gca,'ylim',[6 15],'fontsize',16)
if avgNum == length(files)
    legend('Point Wells','Carr Inlet','Twanoh','Hoodsport','Hansville','Dabob Bay','Location','NorthWest','box','off')
else
    legend('Point Wells & Hansville','Hoodsport & Dabob Bay','Location','NorthWest','box','off')
end
        case 'washington'
for i = 1:avgNum
    plot(dailyTT.time,dailyTT.TempBot(:,i),'color',colors(i*2-1,:),'linewidth',1.5); 
end
    otherwise
plot(dailyTT.time,smoothClimBot(days),'k','linewidth',1.5)
plot(dailyTT.time,dailyTT.TempBot,'color',red)
end
set(gca,'ylim',[6 25],'fontsize',16)
set(gca,'xlim',plot_period)
ylabel('\circC'); box on; grid on
tt = [num2str(subsurfaceDepth),' m Temperature at ',siteName{siteLoop}]; title(tt)
set(gcf,'color','white')
switch plotRange
    case 'full'
        tt = fullfile(figurePath,['T1_clim_fullTimeRange_',siteFlag{siteLoop},'.png']);
    case 'clim'
        tt = fullfile(figurePath,['T1_clim_',siteFlag{siteLoop},'.png']);
end
if saveSiteFigs; exportgraphics(gcf,tt); end

figure(2); clf; set(gcf,'WindowStyle', 'normal')
subplot(2,1,1); hold on
ind = find(dailyTT.time > datetime(2015,1,1) & dailyTT.time < datetime(2017,1,1));
switch siteFlag{siteLoop}
    case 'puget'
for i = 1:avgNum
    plot(dailyTT.time(ind),dailyTT.TempSurf(ind,i),'color',[colors(i,:) .5],'linewidth',1,'HandleVisibility','off'); 
end
for i = 1:avgNum
    plot(dailyTT.time(ind),smoothClimSurf(days(ind),i),'color',colors(i,:),'linewidth',2)
end
if avgNum == length(files)
    legend('Point Wells','Carr Inlet','Twanoh','Hoodsport','Hansville','Dabob Bay','Location','NorthWest','box','off')
else
    legend('Point Wells & Hansville','Hoodsport & Dabob Bay','Location','NorthWest','box','off')
end
        case 'washington'
for i = 1:avgNum
    plot(dailyTT.time(ind),dailyTT.TempSurf(ind,i),'color',colors(i*2-1,:),'linewidth',2); 
    legend('NDBC 46041','OOI CE07','Cha''ba','OCNMS CE042','Location','NorthWest','box','off')
end
    otherwise
plot(dailyTT.time(ind),smoothClimSurf(days(ind)),'k','linewidth',1.5)
plot(dailyTT.time(ind),dailyTT.TempSurf(ind),'color',red,'linewidth',1.5); 
end
set(gca,'ylim',[6 25],'fontsize',16)
ylabel('\circC'); box on; grid on
tt = ['Surface Temperature at ',siteName{siteLoop}]; title(tt)
subplot(2,1,2); hold on
switch siteFlag{siteLoop}
    case 'puget'
for i = 1:avgNum
    plot(dailyTT.time(ind),dailyTT.TempBot(ind,i),'color',[colors(i,:) .5],'linewidth',1.2,'HandleVisibility','off'); 
end
for i = 1:avgNum
    plot(dailyTT.time(ind),smoothClimBot(days(ind),i),'color',colors(i,:),'linewidth',2)
end
set(gca,'ylim',[6 15],'fontsize',16)
if avgNum == length(files)
    legend('Point Wells','Carr Inlet','Twanoh','Hoodsport','Hansville','Dabob Bay','Location','NorthWest','box','off')
else
    legend('Point Wells & Hansville','Hoodsport & Dabob Bay','Location','NorthWest','box','off')
end
        case 'washington'
for i = 1:avgNum
    plot(dailyTT.time(ind),dailyTT.TempBot(ind,i),'color',colors(i*2-1,:),'linewidth',2); 
end
    otherwise
plot(dailyTT.time(ind),smoothClimBot(days(ind)),'k','linewidth',1.5)
plot(dailyTT.time(ind),dailyTT.TempBot(ind),'color',red,'linewidth',1.5)
end
set(gca,'ylim',[6 25],'fontsize',16)
ylabel('\circC'); box on; grid on
tt = [num2str(subsurfaceDepth),' m Temperature at ',siteName{siteLoop}]; title(tt)
set(gcf,'color','white')
tt = fullfile(figurePath,['T1_clim_20152016_',siteFlag{siteLoop},'.png']);
if saveSiteFigs; exportgraphics(gcf,tt); end

figure(3); clf; set(gcf,'WindowStyle', 'normal')
subplot(2,1,1); hold on
ind = find(dailyTT.time > datetime(2025,1,1) & dailyTT.time < datetime(2027,1,1));
switch siteFlag{siteLoop}
    case 'puget'
for i = 1:avgNum
    plot(dailyTT.time(ind),dailyTT.TempSurf(ind,i),'color',[colors(i,:) .5],'linewidth',1,'HandleVisibility','off'); 
end
for i = 1:avgNum
    plot(dailyTT.time(ind),smoothClimSurf(days(ind),i),'color',colors(i,:),'linewidth',2)
end
if avgNum == length(files)
    legend('Point Wells','Carr Inlet','Twanoh','Hoodsport','Hansville','Dabob Bay','Location','NorthWest','box','off')
else
    legend('Point Wells & Hansville','Hoodsport & Dabob Bay','Location','NorthWest','box','off')
end
        case 'washington'
for i = 1:avgNum
    plot(dailyTT.time(ind),dailyTT.TempSurf(ind,i),'color',colors(i*2-1,:),'linewidth',2); 
    legend('NDBC 46041','OOI CE07','Cha''ba','OCNMS CE042','Location','NorthWest','box','off')
end
    otherwise
plot(dailyTT.time(ind),smoothClimSurf(days(ind)),'k','linewidth',1.5)
plot(dailyTT.time(ind),dailyTT.TempSurf(ind),'color',red,'linewidth',1.5); 
end
set(gca,'ylim',[6 25],'fontsize',16)
ylabel('\circC'); box on; grid on
tt = ['Surface Temperature at ',siteName{siteLoop}]; title(tt)
subplot(2,1,2); hold on
switch siteFlag{siteLoop}
    case 'puget'
for i = 1:avgNum
    plot(dailyTT.time(ind),dailyTT.TempBot(ind,i),'color',[colors(i,:) .5],'linewidth',1.2,'HandleVisibility','off'); 
end
for i = 1:avgNum
    plot(dailyTT.time(ind),smoothClimBot(days(ind),i),'color',colors(i,:),'linewidth',2)
end
set(gca,'ylim',[6 15],'fontsize',16)
if avgNum == length(files)
    legend('Point Wells','Carr Inlet','Twanoh','Hoodsport','Hansville','Dabob Bay','Location','NorthWest','box','off')
else
    legend('Point Wells & Hansville','Hoodsport & Dabob Bay','Location','NorthWest','box','off')
end
        case 'washington'
for i = 1:avgNum
    plot(dailyTT.time(ind),dailyTT.TempBot(ind,i),'color',colors(i*2-1,:),'linewidth',2); 
end
    otherwise
plot(dailyTT.time(ind),smoothClimBot(days(ind)),'k','linewidth',1.5)
plot(dailyTT.time(ind),dailyTT.TempBot(ind),'color',red,'linewidth',1.5)
end
set(gca,'ylim',[6 25],'fontsize',16)
ylabel('\circC'); box on; grid on
tt = [num2str(subsurfaceDepth),' m Temperature at ',siteName{siteLoop}]; title(tt)
set(gcf,'color','white')
tt = fullfile(figurePath,['T1_clim_20252026_',siteFlag{siteLoop},'.png']);
if saveSiteFigs; exportgraphics(gcf,tt); end

%% Calculate daily climatology of standard deviation of anomaly, 
% replicate in a dummy variable, then apply 90-day running mean
% and retain the middle section
dailyStdSurf = groupsummary(anomSurf, string(dailyTT.time, 'MM-dd'), @(x) std(x, 'omitnan'));
dailyStdBot = groupsummary(anomBot, string(dailyTT.time, 'MM-dd'), @(x) std(x, 'omitnan'));
stdDummySurf = [dailyStdSurf; dailyStdSurf; dailyStdSurf];
stdDummyBot = [dailyStdBot; dailyStdBot; dailyStdBot];
smoothStdSurf = movmean(stdDummySurf, winLength, 'omitnan');
smoothStdBot = movmean(stdDummyBot, winLength, 'omitnan');
stdSurf = smoothStdSurf(N+1:2*N,:);       % smoothed standard deviation of anomaly
stdBot = smoothStdBot(N+1:2*N,:);         % smoothed standard deviation of anomaly

%% Plot anomaly and climatology of standard deviation of anomaly
switch siteFlag{siteLoop}
    case 'puget'
        numLoops = 2;
    otherwise
        numLoops = 1;
end
switch siteFlag{siteLoop}
case 'washington'
otherwise
for i = 1:numLoops
figure(4); clf; set(gcf,'WindowStyle', 'normal')
subplot(2,1,1); hold on
plot(dailyTT.time,anomSurf(:,i),'color',blue,'linewidth',1)
fill([dailyTT.time',fliplr(dailyTT.time')],[stdSurf(days,i)',fliplr(-stdSurf(days,i)')],'k','FaceAlpha',0.1,'EdgeColor','none')      
plot(dailyTT.time,dailyStdSurf(days,i),'color',green,'linewidth',1.5)
plot(dailyTT.time,-dailyStdSurf(days,i),'color',green,'linewidth',1)
plot(dailyTT.time,stdSurf(days,i),'k','linewidth',1.5); 
plot(dailyTT.time,-stdSurf(days,i),'k','linewidth',1.5)
yline(0,'k','linewidth',1); box on; grid on
set(gca,'ylim',[-6 6],'fontsize',16)
set(gca,'xlim',plot_period)
ylabel('\circC')
tt = ['Surface Temperature Anomaly and Standard Deviation at ',titleTag{siteLoop}{i}]; title(tt)
subplot(2,1,2); hold on
plot(dailyTT.time,anomBot(:,i),'color',blue,'linewidth',1)
fill([dailyTT.time',fliplr(dailyTT.time')],[stdBot(days,i)',fliplr(-stdBot(days,i)')],'k','FaceAlpha',0.1,'EdgeColor','none','HandleVisibility','off')      
plot(dailyTT.time,dailyStdBot(days,i),'color',green,'linewidth',1.5)
plot(dailyTT.time,-dailyStdBot(days,i),'color',green,'linewidth',1,'HandleVisibility','off')
plot(dailyTT.time,stdBot(days,i),'k','linewidth',1.5); 
plot(dailyTT.time,-stdBot(days,i),'k','linewidth',1.5,'HandleVisibility','off'); 
yline(0,'k','linewidth',1); box on; grid on
set(gca,'ylim',[-6 6],'fontsize',16)
set(gca,'xlim',plot_period)
legend('T Anomaly','T Anomaly Std Clim','T Anomaly Std Clim (Smoothed)','box','off','location','southeast')
ylabel('\circC')
tt = [num2str(subsurfaceDepth),' m Temperature Anomaly and Standard Deviation at ',titleTag{siteLoop}{i}]; title(tt)
set(gcf,'color','white')
switch plotRange
    case 'full'
        tt = fullfile(figurePath,['T2_anomstd_fullTimeRange_',siteFlag{siteLoop},'.png']);
    case 'clim'
        tt = fullfile(figurePath,['T2_anomstd_',char(siteTag{siteLoop}{i}),'.png']);
end
if saveSiteFigs; exportgraphics(gcf,tt); end

figure(5); clf; set(gcf,'WindowStyle', 'normal')
subplot(2,1,1); hold on
ind = find(dailyTT.time > datetime(2015,1,1) & dailyTT.time < datetime(2017,1,1));
plot(dailyTT.time(ind),anomSurf(ind,i),'color',blue,'linewidth',1.5)
fill([dailyTT.time(ind)',fliplr(dailyTT.time(ind)')],[stdSurf(days(ind),i)',fliplr(-stdSurf(days(ind),i)')],'k','FaceAlpha',0.1,'EdgeColor','none')      
plot(dailyTT.time(ind),dailyStdSurf(days(ind),i),'color',green,'linewidth',1.5)
plot(dailyTT.time(ind),-dailyStdSurf(days(ind),i),'color',green,'linewidth',1.5)
plot(dailyTT.time(ind),stdSurf(days(ind),i),'k','linewidth',1.5); 
plot(dailyTT.time(ind),-stdSurf(days(ind),i),'k','linewidth',1.5)
yline(0,'k','linewidth',1); box on; grid on
set(gca,'ylim',[-6 6],'fontsize',16)
set(gca,'xlim',[datetime(2015,1,1) datetime(2017,1,1)])
ylabel('\circC')
tt = ['Surface Temperature Anomaly and Standard Deviation at ',titleTag{siteLoop}{i}]; title(tt)
subplot(2,1,2); hold on
plot(dailyTT.time(ind),anomBot(ind,i),'color',blue,'linewidth',1.5)
fill([dailyTT.time(ind)',fliplr(dailyTT.time(ind)')],[stdBot(days(ind),i)',fliplr(-stdBot(days(ind),i)')],'k','FaceAlpha',0.1,'EdgeColor','none','HandleVisibility','off')      
plot(dailyTT.time(ind),dailyStdBot(days(ind),i),'color',green,'linewidth',1.5)
plot(dailyTT.time(ind),-dailyStdBot(days(ind),i),'color',green,'linewidth',1.5,'HandleVisibility','off')
plot(dailyTT.time(ind),stdBot(days(ind),i),'k','linewidth',1.5); 
plot(dailyTT.time(ind),-stdBot(days(ind),i),'k','linewidth',1.5,'HandleVisibility','off')
yline(0,'k','linewidth',1); box on; grid on
set(gca,'ylim',[-6 6],'fontsize',16)
set(gca,'xlim',[datetime(2015,1,1) datetime(2017,1,1)])
legend('T Anomaly','T Anomaly Std Clim','T Anomaly Std Clim (Smoothed)','box','off','location','southeast')
ylabel('\circC')
tt = [num2str(subsurfaceDepth),' m Temperature Anomaly and Standard Deviation at ',titleTag{siteLoop}{i}]; title(tt)
set(gcf,'color','white')
tt = fullfile(figurePath,['T2_anomstd_20152016_',char(siteTag{siteLoop}{i}),'.png']);
if saveSiteFigs; exportgraphics(gcf,tt); end

figure(6); clf; set(gcf,'WindowStyle', 'normal')
subplot(2,1,1); hold on
ind = find(dailyTT.time > datetime(2025,1,1) & dailyTT.time < datetime(2027,1,1));
plot(dailyTT.time(ind),anomSurf(ind),'color',blue,'linewidth',1.5)
fill([dailyTT.time(ind)',fliplr(dailyTT.time(ind)')],[stdSurf(days(ind),i)',fliplr(-stdSurf(days(ind),i)')],'k','FaceAlpha',0.1,'EdgeColor','none')      
plot(dailyTT.time(ind),dailyStdSurf(days(ind),i),'color',green,'linewidth',1.5)
plot(dailyTT.time(ind),-dailyStdSurf(days(ind),i),'color',green,'linewidth',1.5)
plot(dailyTT.time(ind),stdSurf(days(ind),i),'k','linewidth',1.5); 
plot(dailyTT.time(ind),-stdSurf(days(ind),i),'k','linewidth',1.5)
yline(0,'k','linewidth',1); box on; grid on
set(gca,'ylim',[-6 6],'fontsize',16)
set(gca,'xlim',[datetime(2025,1,1) datetime(2027,1,1)])
ylabel('\circC')
tt = ['Surface Temperature Anomaly and Standard Deviation at ',titleTag{siteLoop}{i}]; title(tt)
subplot(2,1,2); hold on
plot(dailyTT.time(ind),anomBot(ind),'color',blue,'linewidth',1.5)
fill([dailyTT.time(ind)',fliplr(dailyTT.time(ind)')],[stdBot(days(ind),i)',fliplr(-stdBot(days(ind),i)')],'k','FaceAlpha',0.1,'EdgeColor','none','HandleVisibility','off')      
plot(dailyTT.time(ind),dailyStdBot(days(ind),i),'color',green,'linewidth',1.5)
plot(dailyTT.time(ind),-dailyStdBot(days(ind),i),'color',green,'linewidth',1.5,'HandleVisibility','off')
plot(dailyTT.time(ind),stdBot(days(ind),i),'k','linewidth',1.5); 
plot(dailyTT.time(ind),-stdBot(days(ind),i),'k','linewidth',1.5,'HandleVisibility','off')
yline(0,'k','linewidth',1); box on; grid on
set(gca,'ylim',[-6 6],'fontsize',16)
set(gca,'xlim',[datetime(2025,1,1) datetime(2027,1,1)])
legend('T Anomaly','T Anomaly Std Clim','T Anomaly Std Clim (Smoothed)','box','off','location','southeast')
ylabel('\circC')
tt = [num2str(subsurfaceDepth),' m Temperature Anomaly and Standard Deviation at ',titleTag{siteLoop}{i}]; title(tt)
set(gcf,'color','white')
tt = fullfile(figurePath,['T2_anomstd_20252026_',char(siteTag{siteLoop}{i}),'.png']);
if saveSiteFigs; exportgraphics(gcf,tt); end
end
end

%% Standardize anomaly using the smoothed daily climatological variability
minValidPoints = ceil(winLengthAnomaly(1) * minCoverage);

switch smooth_anomaly_step
    case 'before'
        smoothAnomSurf = movmean(anomSurf, winLengthAnomaly, 'omitnan');
        smoothAnomBot  = movmean(anomBot,  winLengthAnomaly, 'omitnan');
        
        smoothAnomSurf(movsum(~isnan(anomSurf), winLengthAnomaly) < minValidPoints) = NaN;
        smoothAnomBot( movsum(~isnan(anomBot),  winLengthAnomaly) < minValidPoints) = NaN;
        
        smoothAnomSurf(getLargeGapMask(anomSurf, maxGapDays)) = NaN;
        smoothAnomBot( getLargeGapMask(anomBot,  maxGapDays)) = NaN;
        
        stdAnomSurf = smoothAnomSurf;
        stdAnomBot  = smoothAnomBot;
        
        % Standardize anomaly with smoothed std climatology
        smoothAnomSurf = smoothAnomSurf ./ stdSurf(days);
        smoothAnomBot  = smoothAnomBot  ./ stdBot(days);

    case 'after'
        stdAnomSurf = anomSurf ./ stdSurf(days,:);
        stdAnomBot  = anomBot  ./ stdBot(days,:);

        % Average standardized, unsmoothed anomalies at WA sites
        switch siteFlag{siteLoop}
            case 'washington'
                stdAnomSurf = mean(stdAnomSurf,2,'omitnan');
                stdAnomBot = mean(stdAnomBot,2,'omitnan');
                anomSurf = mean(anomSurf,2,'omitnan');
                anomBot = mean(anomBot,2,'omitnan');
        end
        
        smoothAnomSurf = movmean(stdAnomSurf, winLengthAnomaly, 'omitnan');
        smoothAnomBot  = movmean(stdAnomBot,  winLengthAnomaly, 'omitnan');
        
        smoothAnomSurf(movsum(~isnan(stdAnomSurf), winLengthAnomaly) < minValidPoints) = NaN;
        smoothAnomBot( movsum(~isnan(stdAnomBot),  winLengthAnomaly) < minValidPoints) = NaN;
        
        smoothAnomSurf(getLargeGapMask(stdAnomSurf, maxGapDays)) = NaN;
        smoothAnomBot( getLargeGapMask(stdAnomBot,  maxGapDays)) = NaN;
end
clear dailyStdSurf dailyStdBot stdDummySurf stdDummyBot 

%% Plot standardized anomaly
switch siteFlag{siteLoop}
    case 'puget'
        numLoops = 2;
    otherwise
        numLoops = 1;
end
for i = 1:numLoops
figure(7); clf; set(gcf,'WindowStyle', 'normal')
subplot(2,1,1)
plot(dailyTT.time,zeros(size(dailyTT.time)),'k','linewidth',1.5,'HandleVisibility','off'); hold on
plot(dailyTT.time,anomSurf(:,i),'color',blue,'linewidth',1.5); 
plot(dailyTT.time,stdAnomSurf(:,i),'color',green,'linewidth',1.5)
plot(dailyTT.time,smoothAnomSurf(:,i),'color',magenta,'linewidth',2); 
set(gca,'ylim',[-6 6],'fontsize',16); box on; grid on
set(gca,'xlim',plot_period)
tt = ['Surface Standardized Temperature Anomaly at ',titleTag{siteLoop}{i}];title(tt)
subplot(2,1,2)
plot(dailyTT.time,zeros(size(dailyTT.time)),'k','linewidth',1.5,'HandleVisibility','off'); hold on
plot(dailyTT.time,anomBot(:,i),'color',blue,'linewidth',1.5); 
plot(dailyTT.time,stdAnomBot(:,i),'color',green,'linewidth',1.5)
plot(dailyTT.time,smoothAnomBot(:,i),'color',magenta,'linewidth',2); 
switch smooth_anomaly_step
    case 'before'
        legend('T Anomaly (\circC)','Smoothed T Anomaly (\circC)','Standardized Smoothed T Anomaly (\sigma)','box','off','location','southeast')
    case 'after'
        legend('T Anomaly (\circC)','Standardized T Anomaly (\sigma)','Smoothed Standardized T Anomaly (\sigma)','box','off','location','southeast')
end
set(gca,'ylim',[-6 6],'fontsize',16); box on; grid on
set(gca,'xlim',plot_period)
tt = [num2str(subsurfaceDepth),' m Standardized Temperature Anomaly at ', titleTag{siteLoop}{i}]; title(tt);
set(gcf,'color','white')
switch filterDirection
    case 'centered'
        switch plotRange
            case 'full'
        tt = fullfile(figurePath,['T3_standardAnom_fullTimeRange_',num2str(winLengthAnomaly),'dayCenteredFilter_',char(siteTag{siteLoop}{i}),'.png']);
            case 'clim'
        tt = fullfile(figurePath,['T3_standardAnom_',num2str(winLengthAnomaly),'dayCenteredFilter_',char(siteTag{siteLoop}{i}),'.png']);
        end
        case 'trailing'
        tt = fullfile(figurePath,['T3_standardAnom_',num2str(winLengthAnomaly(1)+1),'dayTrailingFilter_',char(siteTag{siteLoop}{i}),'.png']);
end
if saveSiteFigs; exportgraphics(gcf,tt); end

figure(8); clf; set(gcf,'WindowStyle', 'normal')
ind = find(dailyTT.time > datetime(2015,1,1) & dailyTT.time < datetime(2017,1,1));
subplot(2,1,1)
plot(dailyTT.time,zeros(size(dailyTT.time)),'k','linewidth',1.5,'HandleVisibility','off'); hold on
plot(dailyTT.time(ind),anomSurf(ind,i),'color',blue,'linewidth',1.5); 
plot(dailyTT.time(ind),stdAnomSurf(ind,i),'color',green,'linewidth',1.5)
plot(dailyTT.time(ind),smoothAnomSurf(ind,i),'color',magenta,'linewidth',2); 
set(gca,'ylim',[-6 6],'fontsize',16); box on; grid on
set(gca,'xlim',[datetime(2015,1,1) datetime(2017,1,1)])
tt = ['Surface Standardized Temperature Anomaly at ', titleTag{siteLoop}{i}]; title(tt);
subplot(2,1,2)
plot(dailyTT.time,zeros(size(dailyTT.time)),'k','linewidth',1.5,'HandleVisibility','off'); hold on
plot(dailyTT.time(ind),anomBot(ind,i),'color',blue,'linewidth',1.5); 
plot(dailyTT.time(ind),stdAnomBot(ind,i),'color',green,'linewidth',1.5)
plot(dailyTT.time(ind),smoothAnomBot(ind,i),'color',magenta,'linewidth',2); 
switch smooth_anomaly_step
    case 'before'
        legend('T Anomaly (\circC)','Smoothed T Anomaly (\circC)','Standardized Smoothed T Anomaly (\sigma)','box','off','location','southeast')
    case 'after'
        legend('T Anomaly (\circC)','Standardized T Anomaly (\sigma)','Smoothed Standardized T Anomaly (\sigma)','box','off','location','southeast')
end
set(gca,'ylim',[-6 6],'fontsize',16); box on; grid on
set(gca,'xlim',[datetime(2015,1,1) datetime(2017,1,1)])
tt = [num2str(subsurfaceDepth),' m Standardized Temperature Anomaly at ', titleTag{siteLoop}{i}]; title(tt);
set(gcf,'color','white')
switch filterDirection
    case 'centered'
        tt = fullfile(figurePath,['T3_standardAnom_20152016_',num2str(winLengthAnomaly),'dayCenteredFilter_',char(siteTag{siteLoop}{i}),'.png']);
    case 'trailing'
        tt = fullfile(figurePath,['T3_standardAnom_20152016_',num2str(winLengthAnomaly(1)+1),'dayTrailingFilter_',char(siteTag{siteLoop}{i}),'.png']);
end
if saveSiteFigs; exportgraphics(gcf,tt); end

figure(9); clf; set(gcf,'WindowStyle', 'normal')
ind = find(dailyTT.time > datetime(2025,1,1) & dailyTT.time < datetime(2027,1,1));
subplot(2,1,1)
plot(dailyTT.time,zeros(size(dailyTT.time)),'k','linewidth',1.5,'HandleVisibility','off'); hold on
plot(dailyTT.time(ind),anomSurf(ind,i),'color',blue,'linewidth',1.5); 
plot(dailyTT.time(ind),stdAnomSurf(ind,i),'color',green,'linewidth',1.5)
plot(dailyTT.time(ind),smoothAnomSurf(ind,i),'color',magenta,'linewidth',2); 
set(gca,'ylim',[-6 12],'fontsize',16); box on; grid on
set(gca,'xlim',[datetime(2025,1,1) datetime(2027,1,1)])
tt = ['Surface Standardized Temperature Anomaly at ', titleTag{siteLoop}{i}]; title(tt);
subplot(2,1,2)
plot(dailyTT.time,zeros(size(dailyTT.time)),'k','linewidth',1.5,'HandleVisibility','off'); hold on
yline(0,'k','linewidth',1.5,'HandleVisibility','off'); hold on
plot(dailyTT.time(ind),anomBot(ind,i),'color',blue,'linewidth',1.5); 
plot(dailyTT.time(ind),stdAnomBot(ind,i),'color',green,'linewidth',1.5)
plot(dailyTT.time(ind),smoothAnomBot(ind,i),'color',magenta,'linewidth',2); 
switch smooth_anomaly_step
    case 'before'
        legend('T Anomaly (\circC)','Smoothed T Anomaly (\circC)','Standardized Smoothed T Anomaly (\sigma)','box','off','location','southeast')
    case 'after'
        legend('T Anomaly (\circC)','Standardized T Anomaly (\sigma)','Smoothed Standardized T Anomaly (\sigma)','box','off','location','southeast')
end
set(gca,'ylim',[-6 12],'fontsize',16); box on; grid on
set(gca,'xlim',[datetime(2025,1,1) datetime(2027,1,1)])
tt = [num2str(subsurfaceDepth),' m Standardized Temperature Anomaly at ', titleTag{siteLoop}{i}]; title(tt);
set(gcf,'color','white')
switch filterDirection
    case 'centered'
        tt = fullfile(figurePath,['T3_standardAnom_20252026_',num2str(winLengthAnomaly),'dayCenteredFilter_',char(siteTag{siteLoop}{i}),'.png']);
    case 'trailing'
        tt = fullfile(figurePath,['T3_standardAnom_20252026_',num2str(winLengthAnomaly(1)+1),'dayTrailingFilter_',char(siteTag{siteLoop}{i}),'.png']);
end
if saveSiteFigs; exportgraphics(gcf,tt); end

%% Save smoothed standardized anomaly and daily temp values for each site for comparison plots
switch siteFlag{siteLoop}
      case 'washington'
        dailySurf{siteLoop+i-1} = mean(dailyTT.TempSurf,2,'omitnan');
        dailyBot{siteLoop+i-1} = mean(dailyTT.TempBot,2,'omitnan');
    otherwise
        dailySurf{siteLoop+i-1} = dailyTT.TempSurf;
        dailyBot{siteLoop+i-1} = dailyTT.TempBot;
end
dailyTime{siteLoop+i-1} = dailyTT.time;
finalAnomSurf{siteLoop+i-1} = smoothAnomSurf(:,i);
finalAnomBot{siteLoop+i-1} = smoothAnomBot(:,i);
timeAnom{siteLoop+i-1} = dailyTT.time;
end
end

%% Calculate Quarterly and Annual Means of standardized smoothed anomalies at all sites
timeBase = min(cellfun(@(x) min(x, [], 'all'), timeAnom)):1:max(cellfun(@(x) max(x, [], 'all'), timeAnom)); 
timeBase = timeBase(:);
switch plotRange
    case 'full'
        plot_period = [timeBase(1) datetime(2027,1,1)];                                                                                                                       
end
AnomSurfInt = cellfun(@(x, y) interp1(x, y, timeBase),timeAnom,finalAnomSurf,'UniformOutput',false);
AnomBotInt = cellfun(@(x, y) interp1(x, y, timeBase),timeAnom,finalAnomBot,'UniformOutput',false);
TTsurf = timetable(timeBase, [AnomSurfInt{:}],'VariableNames',{'AnomSurf'});
TTbot = timetable(timeBase, [AnomBotInt{:}],'VariableNames',{'AnomBot'});

TTsurfQuarterly = retime(TTsurf,'quarterly','mean');
TTbotQuarterly = retime(TTbot,'quarterly','mean');
TTsurfAnnual = retime(TTsurf,'yearly','mean');
TTbotAnnual = retime(TTbot,'yearly','mean');
ind = find(timeBase >= datetime(2026,1,1) & timeBase <= datetime(2026,12,31));
surfMean = mean(TTsurf.AnomSurf(ind,:),1,'omitnan');
botMean = mean(TTbot.AnomBot(ind,:),1,'omitnan');
validCount = sum(~isnan(TTsurf.AnomSurf(ind,:)), 1);
surfCum = sum(TTsurf.AnomSurf(ind,:),1,'omitnan') .* (length(ind)./validCount);
validCount = sum(~isnan(TTbot.AnomBot(ind,:)), 1);
botCum = sum(TTbot.AnomBot(ind,:),1,'omitnan') .* (length(ind)./validCount);
ind = find(timeBase >= datetime(2026,1,1) & timeBase <= datetime(2026,3,31));
surfQ1Mean = mean(TTsurf.AnomSurf(ind,:),1,'omitnan');
botQ1Mean = mean(TTbot.AnomBot(ind,:),1,'omitnan');
validCount = sum(~isnan(TTsurf.AnomSurf(ind,:)), 1);
surfQ1Cum = sum(TTsurf.AnomSurf(ind,:),1,'omitnan') .* (length(ind)./validCount);
validCount = sum(~isnan(TTbot.AnomBot(ind,:)), 1);
botQ1Cum = sum(TTbot.AnomBot(ind,:),1,'omitnan') .* (length(ind)./validCount);
ind = find(timeBase >= datetime(2026,4,1) & timeBase <= datetime(2026,6,30));
surfQ2Mean = mean(TTsurf.AnomSurf(ind,:),1,'omitnan');
botQ2Mean = mean(TTbot.AnomBot(ind,:),1,'omitnan');
validCount = sum(~isnan(TTsurf.AnomSurf(ind,:)), 1);
surfQ2Cum = sum(TTsurf.AnomSurf(ind,:),1,'omitnan') .* (length(ind)./validCount);
validCount = sum(~isnan(TTbot.AnomBot(ind,:)), 1);
botQ2Cum = sum(TTbot.AnomBot(ind,:),1,'omitnan') .* (length(ind)./validCount);
ind = find(timeBase >= datetime(2026,7,1) & timeBase <= datetime(2026,9,30));
surfQ3Mean = mean(TTsurf.AnomSurf(ind,:),1,'omitnan');
botQ3Mean = mean(TTbot.AnomBot(ind,:),1,'omitnan');
validCount = sum(~isnan(TTsurf.AnomSurf(ind,:)), 1);
surfQ3Cum = sum(TTsurf.AnomSurf(ind,:),1,'omitnan') .* (length(ind)./validCount);
validCount = sum(~isnan(TTbot.AnomBot(ind,:)), 1);
botQ3Cum = sum(TTbot.AnomBot(ind,:),1,'omitnan') .* (length(ind)./validCount);
ind = find(timeBase >= datetime(2026,10,1) & timeBase <= datetime(2026,12,31));
surfQ4Mean = mean(TTsurf.AnomSurf(ind,:),1,'omitnan');
botQ4Mean = mean(TTbot.AnomBot(ind,:),1,'omitnan');
validCount = sum(~isnan(TTsurf.AnomSurf(ind,:)), 1);
surfQ4Cum = sum(TTsurf.AnomSurf(ind,:),1,'omitnan') .* (length(ind)./validCount);
validCount = sum(~isnan(TTbot.AnomBot(ind,:)), 1);
botQ4Cum = sum(TTbot.AnomBot(ind,:),1,'omitnan') .* (length(ind)./validCount);

%% Plot anomalies for all sites and print mean/cumulative anomaly values for 2026
figurePath = [fileparts(strip(figurePath, 'right', filesep)), filesep];
figure(10); clf; set(gcf,'WindowStyle', 'normal')
ax1 = subplot(2,1,1); colororder(ax1,[gold; red; blue; green; purple]); hold(ax1,'on')
plot(ax1, dailyTT.time,zeros(size(dailyTT.time)),'k','linewidth',1.5,'HandleVisibility','off'); 
plot(ax1, TTsurf.timeBase,TTsurf.AnomSurf,'linewidth',1.5); 
set(gca,'xlim',plot_period,'ylim',[-5 5],'ytick',-5:1:5,'fontsize',16); box on; grid on;
ylabel('Standard Deviations')
title('Daily Surface Standardized Temperature Anomaly');
ax2 = subplot(2,1,2); colororder(ax2,[gold; red; blue; green; purple]); hold(ax2,'on')
plot(ax2, dailyTT.time,zeros(size(dailyTT.time)),'k','linewidth',1.5,'HandleVisibility','off'); 
plot(ax2, TTbot.timeBase,TTbot.AnomBot,'linewidth',1.5); 
legend(string([titleTag{:}]),'location','north','box','off','orientation','horizontal')
set(gca,'xlim',plot_period,'ylim',[-5 5],'ytick',-5:1:5,'fontsize',16); box on; grid on;
ylabel('Standard Deviations')
title('Daily Subsurface (70-90 m) Standardized Temperature Anomaly');
set(gcf,'color','white')
switch plotRange
    case 'full'
        tt = fullfile(figurePath,'DailyAnomAllSites_fullTimeRange.png'); exportgraphics(gcf,tt); 
    case 'clim'
        tt = fullfile(figurePath,'DailyAnomAllSites.png'); exportgraphics(gcf,tt); 
end

if ~fill_surface_oisst
figure(11); clf; set(gcf,'WindowStyle', 'normal','position',[515 700 1394 420])
ind = find(TTsurf.timeBase > datetime(2015,1,1) & TTsurf.timeBase < datetime(2017,1,1)); TTtemp = TTsurf(ind,:);
ind = find(oisst.daily.timeBase > datetime(2015,1,1) & oisst.daily.timeBase < datetime(2017,1,1)); TToisst = oisst.daily(ind,:);
ax1 = subplot(1,1,1); colororder(ax1,[red; blue; green; purple]); hold(ax1,'on')
plot(ax1, dailyTT.time,zeros(size(dailyTT.time)),'k','linewidth',1.5,'HandleVisibility','off'); 
p1 = plot(ax1, TTtemp.timeBase,TTtemp.AnomSurf,'linewidth',2); 
p2 = plot(ax1, TToisst.timeBase,TToisst.AnomSurf,'--','linewidth',2,'HandleVisibility','off'); 
set(p1, {'Color'}, num2cell(ax1.ColorOrder(1:numel(p1), :), 2))
set(p2, {'Color'}, num2cell(ax1.ColorOrder(1:numel(p2), :), 2))
legend(string([titleTag{:}]),'location','south','box','off','orientation','horizontal')
set(gca,'xlim',[datetime(2015,1,1) datetime(2017,1,1)])
set(gca,'ylim',[-5 5],'ytick',-5:1:5,'fontsize',16); box on; grid on;
ylabel('Standard Deviations')
title('Daily Standardized Temperature Anomaly');
set(gcf,'color','white')
tt = fullfile(figurePath,'DailyAnomAllSites_20152016_moorings_oisst.png'); exportgraphics(gcf,tt); 

figure(12); clf; set(gcf,'WindowStyle', 'normal','position',[515 700 1394 420])
ind = find(TTsurf.timeBase > datetime(2025,1,1) & TTsurf.timeBase < datetime(2027,1,1)); TTtemp = TTsurf(ind,:);
ind = find(oisst.daily.timeBase > datetime(2025,1,1) & oisst.daily.timeBase < datetime(2027,1,1)); TToisst = oisst.daily(ind,:);
ax1 = subplot(1,1,1); colororder(ax1,[red; blue; green; purple]); hold(ax1,'on')
plot(ax1, dailyTT.time,zeros(size(dailyTT.time)),'k','linewidth',1.5,'HandleVisibility','off'); 
p1 = plot(ax1, TTtemp.timeBase,TTtemp.AnomSurf,'linewidth',2); 
p2 = plot(ax1, TToisst.timeBase,TToisst.AnomSurf,'--','linewidth',2,'HandleVisibility','off'); 
set(p1, {'Color'}, num2cell(ax1.ColorOrder(1:numel(p1), :), 2))
set(p2, {'Color'}, num2cell(ax1.ColorOrder(1:numel(p2), :), 2))
legend(string([titleTag{:}]),'location','south','box','off','orientation','horizontal')
set(gca,'xlim',[datetime(2025,1,1) datetime(2027,1,1)])
set(gca,'ylim',[-5 5],'ytick',-5:1:5,'fontsize',16); box on; grid on;
ylabel('Standard Deviations')
title('Daily Standardized Temperature Anomaly');
set(gcf,'color','white')
tt = fullfile(figurePath,'DailyAnomAllSites_20252026_moorings_oisst.png'); exportgraphics(gcf,tt); 
end

figure(13); clf; set(gcf,'WindowStyle', 'normal')
ax1 = subplot(2,1,1); colororder(ax1,[gold; red; blue; green; purple]); hold(ax1,'on')
plot(ax1, dailyTT.time,zeros(size(dailyTT.time)),'k','linewidth',1.5,'HandleVisibility','off'); 
h1 = plot(ax1, TTsurfQuarterly.timeBase,TTsurfQuarterly.AnomSurf,'.-','linewidth',1.5,'MarkerSize', 15); 
legend(string([titleTag{:}]),'location','south','box','off','orientation','horizontal')
set(gca,'xlim',plot_period,'ylim',[-3 3],'fontsize',16); box on; grid on;
ylabel('Standard Deviations')
title('Quarterly Mean Surface Standardized Temperature Anomaly');
leftVals  = [surfQ1Mean; surfQ2Mean; surfQ3Mean; surfQ4Mean].';
rightVals = [surfQ1Cum;  surfQ2Cum;  surfQ3Cum;  surfQ4Cum].';
addSideStats(ax1, h1, leftVals, rightVals, {'2026 Mean', '(\sigma)'}, {'2026 Cumul.', '(\sigma·days)'});
ax2 = subplot(2,1,2); colororder(ax2,[gold; red; blue; green; purple]); hold(ax2,'on')
plot(ax2, dailyTT.time,zeros(size(dailyTT.time)),'k','linewidth',1.5,'HandleVisibility','off'); 
h2 = plot(ax2, TTbotQuarterly.timeBase,TTbotQuarterly.AnomBot,'.-','linewidth',1.5,'MarkerSize', 15); 
set(gca,'xlim',plot_period,'ylim',[-3 3],'fontsize',16); box on; grid on;
ylabel('Standard Deviations')
title('Quarterly Mean Subsurface (70-90 m) Standardized Temperature Anomaly');
leftVals  = [botQ1Mean; botQ2Mean; botQ3Mean; botQ4Mean].';
rightVals = [botQ1Cum;  botQ2Cum;  botQ3Cum;  botQ4Cum].';
addSideStats(ax2, h2, leftVals, rightVals, {'2026 Mean', '(\sigma)'}, {'2026 Cumul.', '(\sigma·days)'});
set(gcf,'color','white')
switch plotRange
    case 'full'
        tt = fullfile(figurePath,'QuarterlyAnomAllSites_fullTimeRange.png'); exportgraphics(gcf,tt); 
    case 'clim'
        tt = fullfile(figurePath,'QuarterlyAnomAllSites.png'); exportgraphics(gcf,tt); 
end

figure(14); clf; set(gcf,'WindowStyle', 'normal')
ax1 = subplot(2,1,1); colororder(ax1,[gold; red; blue; green; purple]); hold(ax1,'on')
plot(ax1, dailyTT.time,zeros(size(dailyTT.time)),'k','linewidth',1.5,'HandleVisibility','off'); 
h1 = plot(ax1, TTsurfAnnual.timeBase,TTsurfAnnual.AnomSurf,'.-','linewidth',1.5,'MarkerSize', 15); 
legend(string([titleTag{:}]),'location','south','box','off','orientation','horizontal')
set(gca,'xlim',plot_period,'ylim',[-3 3],'fontsize',16); box on; grid on;
ylabel('Standard Deviations')
title('Annual Mean Surface Standardized Temperature Anomaly');
addSideStats(ax1, h1, surfMean, surfCum, {'2026 Mean', '(\sigma)'}, {'2026 Cumul.', '(\sigma·days)'});
ax2 = subplot(2,1,2); colororder(ax2,[gold; red; blue; green; purple]); hold(ax2,'on')
plot(ax2, dailyTT.time,zeros(size(dailyTT.time)),'k','linewidth',1.5,'HandleVisibility','off'); 
h2 = plot(ax2, TTbotAnnual.timeBase,TTbotAnnual.AnomBot,'.-','linewidth',1.5,'MarkerSize', 15); 
set(gca,'xlim',plot_period,'ylim',[-3 3],'fontsize',16); box on; grid on;
ylabel('Standard Deviations')
title('Annual Mean Subsurface (70-90 m) Standardized Temperature Anomaly');
addSideStats(ax2, h2, botMean, botCum, {'2026 Mean', '(\sigma)'}, {'2026 Cumul.', '(\sigma·days)'});
set(gcf,'color','white')
switch plotRange
    case 'full'
        tt = fullfile(figurePath,'AnnualAnomAllSites_fullTimeRange.png'); exportgraphics(gcf,tt); 
    case 'clim'
        tt = fullfile(figurePath,'AnnualAnomAllSites.png'); exportgraphics(gcf,tt); 
end

%% Plots of all daily temps from all sites with 2026 highlighted
t_start = max(cellfun(@min, dailyTime));
t_end   = datetime(2026,12,31);
t_common = (t_start:1:t_end)'; 
t_days = datenum(t_common);

% Interpolate to common timebase for all sites and interpolate over gaps if fillGaps = true
fillGaps = false;
interpSurf = cellfun(@(t, y) interp1(t, y, t_common, 'linear'), dailyTime, dailySurf, 'UniformOutput', false);
interpBot = cellfun(@(t, y) interp1(t, y, t_common, 'linear'), dailyTime, dailyBot, 'UniformOutput', false);
if fillGaps
    surfGap = 8;
    interpSurf = cellfun(@(x) fillmissing(x, 'linear', 'MaxGap', surfGap, 'SamplePoints', t_days, 'EndValues', 'none'), ...
                            interpSurf, 'UniformOutput', false);
    botGap = 31;
    interpBot  = cellfun(@(x) fillmissing(x, 'linear', 'MaxGap', botGap, 'SamplePoints', t_days, 'EndValues', 'none'), ...
                            interpBot, 'UniformOutput', false);
end

% Calculate mean over all surface data, all bottom data, and all surface and bottom data
dim = ndims(interpSurf{1}) + 1;
meanSurf = mean(cat(dim, interpSurf{:}), dim, 'omitnan');
cutoff_idx = find(~isnan(interpSurf{1}), 1, 'last');
meanSurf(cutoff_idx + 1 : end) = NaN;

meanBot = mean(cat(dim, interpBot{:}), dim, 'omitnan');
cutoff_idx = find(~isnan(interpBot{1}), 1, 'last');
meanBot(cutoff_idx + 1 : end) = NaN;

% Require # of sites be available to report mean
surfSites = 3;
botSites = 2;
interpMatrix = [interpSurf{:}]; 
valid_count = sum(~isnan(interpMatrix), 2);
meanSurf(valid_count < surfSites) = NaN;
interpMatrix = [interpBot{:}]; 
valid_count = sum(~isnan(interpMatrix), 2);
meanBot(valid_count < botSites) = NaN;

meanTotal = mean([meanSurf meanBot],2,'omitnan');

smoothMeanSurf = movmean(meanSurf,winLengthDaily,'omitnan');
smoothMeanBot = movmean(meanBot,winLengthDaily,'omitnan');
smoothMeanTotal = movmean(meanTotal,winLengthDaily,'omitnan');    

plotSurfBotSeparate = true;
smoothDailyTemp = false;
years = unique(year(t_common)); refYear = years(end);
figure(15);clf; set(gcf,'WindowStyle', 'normal')
for i = 1:length(years)
ind = find(t_common >= datetime(years(i),1,1) & t_common <= datetime(years(i),12,31));
ax1 = subplot(2,1,1); hold(ax1,'on');
t_plot = datetime(refYear, month(t_common(ind)), day(t_common(ind)), ...
                      hour(t_common(ind)), minute(t_common(ind)), second(t_common(ind)));
if smoothDailyTemp
if plotSurfBotSeparate
    plot(ax1,t_plot,smoothMeanSurf(ind),'color',[.75 .75 .75],'HandleVisibility','off')
    plot(ax1,t_plot,smoothMeanBot(ind),'--','color',[.75 .75 .75],'HandleVisibility','off')
else
    plot(ax1,t_plot,smoothMeanTotal(ind),'color',[.75 .75 .75],'HandleVisibility','off')
end
else
if plotSurfBotSeparate
    plot(ax1,t_plot,meanSurf(ind),'color',[.75 .75 .75],'HandleVisibility','off')
    plot(ax1,t_plot,meanBot(ind),'--','color',[.75 .75 .75],'HandleVisibility','off')
else
    plot(ax1,t_plot,meanTotal(ind),'color',[.75 .75 .75],'HandleVisibility','off')
end
end
end
if smoothDailyTemp
if plotSurfBotSeparate
    plot(ax1,t_plot,smoothMeanSurf(ind),'color',red,'linewidth',2)
    plot(ax1,t_plot,smoothMeanBot(ind),'--','color',red,'linewidth',2)
else
    plot(ax1,t_plot,smoothMeanTotal(ind),'color',red,'linewidth',2)
end
else
if plotSurfBotSeparate
    plot(ax1,t_plot,meanSurf(ind),'color',red,'linewidth',2)
    plot(ax1,t_plot,meanBot(ind),'--','color',red,'linewidth',2)
else
    plot(ax1,t_plot,meanTotal(ind),'color',red,'linewidth',2)
end
end
xlim(ax1, [datetime(refYear,1,1) datetime(refYear+1,1,1)])
xticks(ax1, datetime(refYear, 1:13, 1)); xtickformat(ax1, 'MMM')
xsecondarylabel(ax1, Visible='off')
ylabel('\circC')
if plotSurfBotSeparate
    legend('2026 Surface Mean','2026 Subsurface Mean (70-90 m)','location','northwest','box','off')
end
set(ax1,'fontsize',16); grid on; box on;
title('Daily Temperature, 2006-2026')
ax2 = subplot(2,1,2); hold(ax2,'on')
%cmap = cmocean('haline',4); cmap(4,:) = [0.9290, 0.6940, 0.1250]; 
cmap = cmocean('dense',5); cmap = cmap(2:5,:); cmap = flipud(cmap);
if smoothDailyTemp
plot(ax2,t_common(ind),movmean(interpSurf{1}(ind),winLengthDaily,'omitnan'),'color',cmap(1,:),'linewidth',2)
plot(ax2,t_common(ind),movmean(interpSurf{2}(ind),winLengthDaily,'omitnan'),'color',cmap(2,:),'linewidth',2)
plot(ax2,t_common(ind),movmean(interpSurf{3}(ind),winLengthDaily,'omitnan'),'color',cmap(3,:),'linewidth',2)
plot(ax2,t_common(ind),movmean(interpSurf{4}(ind),winLengthDaily,'omitnan'),'color',cmap(4,:),'linewidth',2)
plot(ax2,t_common(ind),movmean(interpBot{1}(ind),winLengthDaily,'omitnan'),'--','color',cmap(1,:),'linewidth',2)
plot(ax2,t_common(ind),movmean(interpBot{2}(ind),winLengthDaily,'omitnan'),'--','color',cmap(2,:),'linewidth',2)
plot(ax2,t_common(ind),movmean(interpBot{3}(ind),winLengthDaily,'omitnan'),'--','color',cmap(3,:),'linewidth',2)
plot(ax2,t_common(ind),movmean(interpBot{4}(ind),winLengthDaily,'omitnan'),'--','color',cmap(4,:),'linewidth',2)
else
plot(ax2,t_common(ind),interpSurf{1}(ind),'color',cmap(1,:),'linewidth',2)
plot(ax2,t_common(ind),interpSurf{2}(ind),'color',cmap(2,:),'linewidth',2)
plot(ax2,t_common(ind),interpSurf{3}(ind),'color',cmap(3,:),'linewidth',2)
plot(ax2,t_common(ind),interpSurf{4}(ind),'color',cmap(4,:),'linewidth',2)
plot(ax2,t_common(ind),interpBot{1}(ind),'--','color',cmap(1,:),'linewidth',2)
plot(ax2,t_common(ind),interpBot{2}(ind),'--','color',cmap(2,:),'linewidth',2)
plot(ax2,t_common(ind),interpBot{3}(ind),'--','color',cmap(3,:),'linewidth',2)
plot(ax2,t_common(ind),interpBot{4}(ind),'--','color',cmap(4,:),'linewidth',2)
end
xsecondarylabel(ax2, Visible='off')
ylabel('\circC')
l = legend(ax2,siteName,'location','northwest','box','off'); l.Direction = 'reverse';
set(ax2,'fontsize',16); grid on; box on;
title('Daily Temperature, 2026')
set(gcf,'color','white')
if smoothDailyTemp
if plotSurfBotSeparate
    tt = fullfile(figurePath,'DailyTempAllYears_SurfBotSeparate_Smoothed.png'); exportgraphics(gcf,tt); 
else
    tt = fullfile(figurePath,'DailyTempAllYears_Smoothed.png'); exportgraphics(gcf,tt); 
end
else
if plotSurfBotSeparate
    tt = fullfile(figurePath,'DailyTempAllYears_SurfBotSeparate.png'); exportgraphics(gcf,tt); 
else
    tt = fullfile(figurePath,'DailyTempAllYears.png'); exportgraphics(gcf,tt); 
end
end

%% Show Your Stripes Stacked Diagram from South to North
figSurf = plotStandardizedStripes(TTsurf, siteName, ...
    'Surface Temperature Standardized Anomalies)', ...
    [TTsurf.Properties.RowTimes(1), datetime(2027, 1, 1)]);
    tt = fullfile(figurePath,'ShowYourStripes_Surf.png'); exportgraphics(gcf,tt); 

figSurf2026 = plotStandardizedStripes(TTsurf, siteName, ...
    'Surface Temperature Standardized Anomalies, 2026', ...
    [datetime(2026, 1, 1), datetime(2027, 1, 1)]);
    tt = fullfile(figurePath,'ShowYourStripes_Surf2026.png'); exportgraphics(gcf,tt); 

figBot = plotStandardizedStripes(TTbot, siteName, ...
    'Subsurface (70-90 m) Temperature Standardized Anomalies', ...
    [TTbot.Properties.RowTimes(1), datetime(2027, 1, 1)]);
    tt = fullfile(figurePath,'ShowYourStripes_Bot.png'); exportgraphics(gcf,tt); 

figBot2026 = plotStandardizedStripes(TTbot, siteName, ...
    'Subsurface (70-90 m) Temperature Standardized Anomalies, 2026', ...
    [datetime(2026, 1, 1), datetime(2027, 1, 1)]);
    tt = fullfile(figurePath,'ShowYourStripes_Bot2026.png'); exportgraphics(gcf,tt); 


%% Save output to .mat file
save(fullfile(outputPath,'mooring_anomalies.mat'),'TTsurf','TTbot',...
    'TTsurfQuarterly','TTbotQuarterly','TTsurfAnnual','TTbotAnnual')

function fig = plotStandardizedStripes(TT, siteName, plotTitle, dateRange)
    
    % Extract time vector and transpose data matrix to [nSites x nTime]
    tVec = TT.Properties.RowTimes;
    anomMatrix = TT{:, :}'; 
    nSites = size(anomMatrix, 1);
    tNum = datenum(tVec);
    xMin = datenum(dateRange(1));
    xMax = datenum(dateRange(2));

    if nargin < 4 || isempty(dateRange)
        dateRange = [tVec(1), datetime(2027, 1, 1)];
    end
            
    % Define "Show Your Stripes" Colormap (ColorBrewer RdBu 11-class) 
    stripesRGB = [
        5,   48,  97;
        33,  102, 172;
        67,  147, 195;
        146, 197, 222;
        209, 229, 240;
        247, 247, 247;
        253, 219, 199;
        244, 165, 130;
        214, 96,  77;
        178, 24,  43;
        103, 0,   31
    ] / 255;
    stripesCmap = interp1(linspace(0, 1, size(stripesRGB, 1)), stripesRGB, linspace(0, 1, 256));
    
    fig = figure('Color', 'w', 'Position', [100, 100, 1150, 580]);
    t = tiledlayout(nSites, 1, 'TileSpacing', 'none', 'Padding', 'compact');
    

    spanDays = days(dateRange(2) - dateRange(1));
    if spanDays >= 400
        % Symmetric z-score limits
        cLimits = [-2.5, 2.5];
    else
        % Symmetric z-score limits
        cLimits = [-5,5];
    end
        
    % Plot from North down to South 
    for i = nSites:-1:1
        ax = nexttile;
        
        h = imagesc(tNum, 1, anomMatrix(i, :));
        
        % Render missing data (NaNs) as light gray
        set(h, 'AlphaData', ~isnan(anomMatrix(i, :)));
        set(ax, 'Color', [1 1 1]);

        colormap(ax, stripesCmap);
        clim(ax, cLimits);
        
        set(ax, 'YTick', [], 'Box', 'off', 'TickLength', [0 0]);
        ax.YAxis.Visible = 'off';
        xlim(ax, [xMin, xMax]);
        
        % Place site label to the left of each stripe bar
        xOffset = (xMax - xMin) * 0.012;
        text(ax, xMin - xOffset, 1, siteName{i}, ...
            'HorizontalAlignment', 'right', ...
            'VerticalAlignment', 'middle', ...
            'FontSize', 14, ...
            'FontWeight', 'bold', ...
            'Color', [0.15 0.15 0.15]);
        
        % Show Year ticks only on the bottom-most site (Del Mar)
        if i > 1
            ax.XAxis.Visible = 'off';
        else
            ax.XAxis.Visible = 'on';
            set(ax, 'XColor', [0.15 0.15 0.15], 'LineWidth', 1);

            if spanDays <= 400
            % Single-year: label the 1st of each month 
            monthTicks = dateshift(dateRange(1), 'start', 'month'):calmonths(1):dateRange(2);
            set(ax, 'XTick', datenum(monthTicks), ...
                        'XTickLabel', datestr(monthTicks, 'mmm'), ...
                        'FontSize', 14, 'LineWidth', 1, 'TickDir', 'out');
            else
            % Multi-year: label Jan 1 of each year
            yearTicks = datetime(1990:5:2025, 1, 1);
            set(ax, 'XTick', datenum(yearTicks), ...
                    'XTickLabel', datestr(yearTicks, 'yyyy'), ...
                    'FontSize', 14, 'LineWidth', 1, 'TickDir', 'out');
            end
        end
        
        % Thin white divider line between stacked sites
        if i < nSites
            yline(ax, 0.5, 'w-', 'LineWidth', 1.5);
        end
    end
    
    % Left margin adjustment for site labels
    t.OuterPosition = [0.15, 0.02, 0.83, 0.94];
    
    title(t, plotTitle, 'FontSize', 14, 'FontWeight', 'bold');
    
    cb = colorbar;
    cb.Layout.Tile = 'east';
    cb.Label.String = 'Standardized Temperature Anomaly (\sigma)';
    cb.Label.FontSize = 14;
end

function addSideStats(ax, lineHandles, leftVals, rightVals, leftHeader, rightHeader)
    % Convert tables/timetables to arrays
    if istable(leftVals) || istimetable(leftVals), leftVals = table2array(leftVals); end
    if istable(rightVals) || istimetable(rightVals), rightVals = table2array(rightVals); end

    n = numel(lineHandles);
    % Expanded vertical extent to give multi-line blocks plenty of breathing room
    yPos = linspace(0.8, 0.05, n);

    % Center X positions for left and right margin columns
    xLeft  = -0.095;
    xRight = 1.055;

    % Headers centered at xLeft and xRight
    text(ax, xLeft, 0.96, leftHeader, 'Units', 'normalized', ...
        'FontSize', 11, 'FontWeight', 'bold', ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
    text(ax, xRight, 0.96, rightHeader, 'Units', 'normalized', ...
        'FontSize', 11, 'FontWeight', 'bold', ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');

    % Determine row count safely for cell arrays, 1D vectors, or 2D matrices
    nLeft  = getRowCount(leftVals, n);
    nRight = getRowCount(rightVals, n);

    for k = 1:min([n, nLeft, nRight])
        c = lineHandles(k).Color;

        % Extract the k-th row/element
        lRow = getRowValues(leftVals, k, n);
        rRow = getRowValues(rightVals, k, n);

        % Slightly smaller font when stacking 4 lines vertically
        lFontSize = getFontSize(lRow);
        rFontSize = getFontSize(rRow);

        % Format vertically (newline-separated, no commas) with '-' for NaNs
        leftStr  = formatStatStack(lRow, '%.1f', '-');
        rightStr = formatStatStack(rRow, '%.0f', '-');

        % LEFT SIDE: Centered directly under leftHeader
        text(ax, xLeft, yPos(k), leftStr, 'Units', 'normalized', ...
            'Color', c, 'FontSize', lFontSize, 'FontWeight', 'bold', ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');

        % RIGHT SIDE: Centered directly under rightHeader
        text(ax, xRight, yPos(k), rightStr, 'Units', 'normalized', ...
            'Color', c, 'FontSize', rFontSize, 'FontWeight', 'bold', ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
    end
end

function str = formatStatStack(rowVals, fmtSpec, nanText)
    parts = compose(fmtSpec, rowVals);
    parts(isnan(rowVals)) = {char(nanText)};
    str = strjoin(parts, newline);
end

function fs = getFontSize(rowVals)
    if numel(rowVals) > 1
        fs = 12; 
    else
        fs = 16; 
    end
end

function count = getRowCount(vals, nLines)
    if iscell(vals)
        count = numel(vals);
    elseif isvector(vals) && numel(vals) == nLines
        count = numel(vals);
    else
        count = size(vals, 1);
    end
end

function rowVals = getRowValues(vals, k, nLines)
    if iscell(vals)
        rowVals = vals{k};
    elseif isvector(vals) && numel(vals) == nLines
        rowVals = vals(k);
    else
        rowVals = vals(k, :);
    end
end

function largeGapMask = getLargeGapMask(data, maxGapDays)
    isMissing    = isnan(data(:));
    edges        = diff([false; isMissing; false]);
    gapStarts    = find(edges == 1);
    gapEnds      = find(edges == -1) - 1;
    gapLengths   = gapEnds - gapStarts + 1;
    largeGapMask = false(size(data));
    for k = 1:numel(gapLengths)
        if gapLengths(k) > maxGapDays
            largeGapMask(gapStarts(k):gapEnds(k)) = true;
        end
    end
end

function dataOut = FillData(timeIn, dataIn, maxGap, timeOut)
    valid = ~isnan(timeIn) & ~isnan(dataIn);
    timeIn = timeIn(valid);
    dataIn = dataIn(valid);
    [timeIn, sortIdx] = sort(timeIn);
    dataIn = dataIn(sortIdx);

    dataOut = interp1(timeIn, dataIn, timeOut);

    bad = find(diff(timeIn) > maxGap); 
    for i = 1:length(bad)
        ind = timeOut > timeIn(bad(i)) & timeOut < timeIn(bad(i)+1);
        dataOut(ind) = NaN;
    end
end