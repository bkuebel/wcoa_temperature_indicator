% This script loads historical NH-10 temperature data and adds most recent data
% obtained from the OOI thredds server using ooi_thredds_to_python.
% Additional mooring sites identified by WCOA Workshop attendees are also included. 
% Daily climatologies are calculated, smoothed using a Lanczos filter,
% then anomalies are calculated, standardized by the smoothed daily climatology
% of the anomaly standard deviation, then the final product is the 90-day
% running mean smoothed standardized anomaly.
clear; close all 

clim_period = [datetime(2007,1,1) datetime(2026,12,31)];    % Climatology baseline time decided at 
                                                            % WCOA Temperature Indicator Workshop
plot_period = [datetime(2007,1,1) datetime(2026,12,31)];   % Time period to be displayed on plots                                                                                                                    

dataPath = '~/Desktop/NHLine/Temperature/WCOA_Temp_Indicator/data/';
ooiDataPath = '~/Desktop/ooidata/python/output/ctd/';

% List mooring sites
siteFlag{1} = 'delMar';     siteName{1} = 'Del Mar';                      
siteFlag{2} = 'monterey';   siteName{2} = 'Monterey';
siteFlag{3} = 'newport';    siteName{3} = 'Newport';                  
siteFlag{4} = 'puget';      siteName{4} = 'Puget Sound';  

% Additional text tags for figure filenames and titles
siteTag = num2cell(siteFlag); titleTag = num2cell(siteName);

% Set up line colors based on cmocean phase colormap
colors = cmocean('phase',8); 
gold = colors(1,:); red = colors(2,:); magenta = colors(3,:); 
purple = colors(4,:); blue = colors(5,:); green = colors(7,:); 

% Based on assessment of all 6 Puget Sound sites, omit the 2 shallow sites and group other sites based on the 
% amplitude of the seasonal cycle at the surface and the amplitude and phase of the seasonal cycle near the bottom
avgNum = 2;                                     % # of Puget Sound sites to plot after averaging sites
                                                % Set avgNum = 6 to plot all Puget Sound sites
avgInd = [1 5; ...                              % Point Wells and Hansville 
          4 6];                                 % Hoodsport and Dabob Bay

saveIndexNum = length(siteName) + avgNum - 1;
finalAnomSurf = cell(1,saveIndexNum);
finalAnomBot = cell(1,saveIndexNum);
timeAnom = cell(1,saveIndexNum);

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
minCoverage = 0.75;                     % Percentage of daily anomaly values that must exist inside  
                                        % the window in order to retain smoothed values for 
                                        % standardized anomaly (final product)
maxGapDays = 30;                        % Maximum gap size (days) of anomalies to be interpolated with 
                                        % smoothing filter so small gaps are filled
smooth_anomaly_step = 'after';          % Smooth anomalies before standardizing with 'before'
                                        % Smooth anomalies after standardizing with 'after'
saveSiteFigs = true;                    % Flag to save all intermediate figures for each site

for siteLoop = 1:length(siteFlag)
figurePath = ['~/Desktop/NHLine/Temperature/WCOA_Temp_Indicator/figures/moorings/',siteFlag{siteLoop},'/'];
switch siteFlag{siteLoop}
    case 'delMar'
        subsurfaceDepth = 70;                           % Depth for mooring subsurface temperature analysis
    case 'monterey'
        subsurfaceDepth = 300;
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
maxGap = 1.5;
time = min(cellfun(@(x) min(x, [], 'all'), timeDum)):1/24:max(cellfun(@(x) max(x, [], 'all'), timeDum));
tempS = NaN(length(files),length(time));
tempB = NaN(length(files),length(time));
for i = 1:length(files)
    bad = find(timeDum{i}(2:end)-timeDum{i}(1:end-1) > maxGap); 
    dum = interp1(timeDum{i},tempSurfDum{i},time);
    for j = 1:length(bad)
        ind = find(time > timeDum{i}(bad(j)) & time < timeDum{i}(bad(j)+1));
        dum(ind) = NaN;
    end
    tempS(i,:) = dum; 
    dum = interp1(timeDum{i},tempBotDum{i},time);
    for j = 1:length(bad)
        ind = find(time > timeDum{i}(bad(j)) & time < timeDum{i}(bad(j)+1));
        dum(ind) = NaN;
    end
    tempB(i,:) = dum; 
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
    case 'delMar'
file = fullfile(dataPath,'del_mar_mooring.nc');
time = ncread(file,'time')/86400+datenum(1970,1,1);
depth = -ncread(file,'z');
temp = ncread(file,'sea_water_temperature');
temp_qc = ncread(file,'sea_water_temperature_qc_agg');
temp(temp_qc == 4) = NaN;
ind = find(depth == 5);             % Surface Del Mar temperature has a long gap in 2026
tempSurf = temp(ind); timeSurf = time(ind);
ind = find(depth == subsurfaceDepth);
tempBot = temp(ind);  timeBot = time(ind);
time = min(time):1:max(time);
tt1 = timetable(datetime(timeSurf,'convertFrom','datenum'), tempSurf);
tt2 = timetable(datetime(timeBot,'convertFrom','datenum'), tempBot);
tt = synchronize(tt1, tt2, datetime(time,'convertFrom','datenum')); 
tempSurf = tt.tempSurf'; tempBot = tt.tempBot';
clear temp temp_qc tt1 tt2 tt
    case 'monterey'
file = fullfile(dataPath,'m1-mooring-historic-temp.nc');
time1 = ncread(file,'time')/86400+datenum(1970,1,1);
depth = -ncread(file,'z');
temp = ncread(file,'sea_water_temperature');
temp_qc = ncread(file,'sea_water_temperature_qc_agg');
temp(temp_qc == 4) = NaN;
ind = find(depth == 1);             
tempSurf1 = temp(ind); timeSurf1 = time1(ind);
ind = find(depth == subsurfaceDepth);
tempBot1 = temp(ind);  timeBot1 = time1(ind);

file = fullfile(dataPath,'m1-mooring-realtime-temp.nc');
time2 = ncread(file,'time')/86400+datenum(1970,1,1);
depth = -ncread(file,'z');
temp = ncread(file,'sea_water_temperature');
temp_qc = ncread(file,'sea_water_temperature_qc_agg');
temp(temp_qc == 4) = NaN;
ind = find(depth == 1);             
tempSurf2 = temp(ind); timeSurf2 = time2(ind);
ind = find(depth == subsurfaceDepth);
tempBot2 = temp(ind);  timeBot2 = time2(ind);
tempBot2(find(tempBot2 > 15)) = NaN;

timeSurf = [timeSurf1; timeSurf2];
timeBot = [timeBot1; timeBot2];
tempSurf = [tempSurf1; tempSurf2];
tempBot = [tempBot1; tempBot2];
tt1 = timetable(datetime(timeSurf,'convertFrom','datenum'), tempSurf);
tt2 = timetable(datetime(timeBot,'convertFrom','datenum'), tempBot);
tt1 = retime(tt1, 'daily', 'mean');
tt2 = retime(tt2, 'daily', 'mean');
tt = [tt1, tt2];  time = datenum(tt.Time)';
tempSurf = tt.tempSurf'; tempBot = tt.tempBot';
clear temp temp_qc tt1 tt2 tt timeSurf1 timeSurf2 timeBot1 timeBot2 tempSurf1 tempSurf2 tempBot1 tempBot2
    case 'newport'
% Load temperature from most recent OOI netcdf files 
ooi_files = dir(fullfile(ooiDataPath,'*.nc'));
ooi_files = {ooi_files.name};
fullPaths = cellfun(@(x) fullfile(ooiDataPath, x), ooi_files, 'UniformOutput', false);
fileMetadata = cell2mat(cellfun(@dir, fullPaths, 'UniformOutput', false));

ind = find(contains(ooi_files,'metbk') & contains(ooi_files,'CE02'));
[~, latestIdx] = max([fileMetadata(ind).datenum]); ind = ind(latestIdx);
file = char(fullPaths(ind));
time_sbd = ncread(file,'time')/86400+datenum(1970,1,1);
temp_sbd = ncread(file,'sea_surface_temperature');
temp_sbd_qc = ncread(file,'sea_surface_temperature_qc_results');
temp_sbd(temp_sbd_qc == 4) = NaN;

ind = find(contains(ooi_files,'LJ0') & contains(ooi_files,'CE02'));
[~, latestIdx] = max([fileMetadata(ind).datenum]); ind = ind(latestIdx);
file = char(fullPaths(ind));
time_mfn = ncread(file,'time')/86400+datenum(1970,1,1);
temp_mfn = ncread(file,'sea_water_temperature');
temp_mfn_qc = ncread(file,'sea_water_temperature_qc_results');
temp_mfn(temp_mfn_qc == 4) = NaN;
clear temp_sbd_qc temp_mfn_qc latestIdx 

% Fill gaps with NaN and interpolate to hourly timebase
maxGap = 1.5;
extend_time = floor(min([time_sbd;time_mfn])*24)/24:1/24:datenum(2026,12,31,23,0,0);
bad = find(time_sbd(2:end)-time_sbd(1:end-1) > maxGap); 
dum = interp1(time_sbd,temp_sbd,extend_time);
for i = 1:length(bad)
    ind = find(extend_time > time_sbd(bad(i)) & extend_time < time_sbd(bad(i)+1));
    dum(ind) = NaN;
end
temp_sbd = dum; 
bad = find(time_mfn(2:end)-time_mfn(1:end-1) > maxGap); 
dum = interp1(time_mfn,temp_mfn,extend_time);
for i = 1:length(bad)
    ind = find(extend_time > time_mfn(bad(i)) & extend_time < time_mfn(bad(i)+1));
    dum(ind) = NaN;
end
temp_mfn = dum; 
clear time_sbd time_mfn dum ind bad maxGap

% Load original 1997-2021 concatenated time series (identical to published Zenodo file)
file = fullfile(dataPath,'nh10_hourly_data_1997_2021.nc');
time = ncread(file,'time')/86400+datenum(1970,1,1);
temp = ncread(file,'temperature');
ind = min(find(~isnan(temp(:,2))));
time = time(ind:end);
temp = temp(ind:end,:)';

time_new = time(1):1/24:extend_time(end); ind = find(time < extend_time(1));
tempSurf = [nanmean(temp(1:2,ind),1) temp_sbd]; 
tempBot = [nanmean(temp(36:41,ind),1) temp_mfn]; 
time = time_new; 
clear temp temp_sbd temp_mfn time_sbd time_mfn extend_time time_new  
end

% Calculate daily climatology of temperature
TT = timetable(datetime(time,'convertfrom','datenum')',tempSurf',tempBot');
TT = renamevars(TT, 'Var1', 'TempSurf'); TT = renamevars(TT, 'Var2', 'TempBot'); 
dailyTT = retime(TT, 'daily', 'mean');
include_ind = find(dailyTT.Time >= clim_period(1) & dailyTT.Time <= clim_period(2));
dayOfYearStr = string(dailyTT.Time(include_ind), 'MM-dd');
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
dayLabels = unique(string(dailyTT.Time, 'MM-dd')); 
[~, days] = ismember(string(dailyTT.Time, 'MM-dd'), dayLabels);
anomSurf = dailyTT.TempSurf - smoothClimSurf(days,:);
anomBot = dailyTT.TempBot - smoothClimBot(days,:);
clear dailyClimSurf dailyClimBot SurfDummy BotDummy
%%
% Plot temperature time series and climatology
dt_time = datetime(time,'convertfrom','datenum');
figure(1); clf; set(gcf,'WindowStyle', 'normal')
subplot(2,1,1); hold on
switch siteFlag{siteLoop}
    case 'puget'
for i = 1:avgNum
    plot(dt_time,tempSurf(i,:),'color',[colors(i,:) .5],'HandleVisibility','off'); 
end
for i = 1:avgNum
    plot(dailyTT.Time,smoothClimSurf(days,i),'color',colors(i,:),'linewidth',2)
end
if avgNum == length(files)
    legend('Point Wells','Carr Inlet','Twanoh','Hoodsport','Hansville','Dabob Bay','Location','NorthWest','box','off')
else
    legend('Point Wells & Hansville','Hoodsport & Dabob Bay','Location','NorthWest','box','off')
end
    otherwise
plot(dailyTT.Time,smoothClimSurf(days),'k','linewidth',1.5)
plot(dt_time,tempSurf,'color',red); 
end
set(gca,'ylim',[6 25],'fontsize',16)
set(gca,'xlim',plot_period)
ylabel('\circC'); box on; grid on
tt = ['Surface Temperature at ',siteName{siteLoop}]; title(tt)
subplot(2,1,2); hold on
switch siteFlag{siteLoop}
    case 'puget'
for i = 1:avgNum
    plot(dt_time,tempBot(i,:),'color',[colors(i,:) .5],'linewidth',1,'HandleVisibility','off'); 
end
for i = 1:avgNum
    plot(dailyTT.Time,smoothClimBot(days,i),'color',colors(i,:),'linewidth',2)
end
set(gca,'ylim',[6 15],'fontsize',16)
if avgNum == length(files)
    legend('Point Wells','Carr Inlet','Twanoh','Hoodsport','Hansville','Dabob Bay','Location','NorthWest','box','off')
else
    legend('Point Wells & Hansville','Hoodsport & Dabob Bay','Location','NorthWest','box','off')
end
    otherwise
plot(dailyTT.Time,smoothClimBot(days),'k','linewidth',1.5)
plot(dt_time,tempBot,'color',red)
set(gca,'ylim',[6 25],'fontsize',16)
end
set(gca,'xlim',plot_period)
ylabel('\circC'); box on; grid on
tt = ['Bottom Temperature at ',siteName{siteLoop}]; title(tt)
set(gcf,'color','white')
tt = fullfile(figurePath,['T1_clim_',siteFlag{siteLoop},'.png']);
if saveSiteFigs; exportgraphics(gcf,tt); end

figure(2); clf; set(gcf,'WindowStyle', 'normal')
subplot(2,1,1); hold on
ind1 = find(dailyTT.Time > datetime(2015,1,1) & dailyTT.Time < datetime(2017,1,1));
ind2 = find(dt_time > datetime(2015,1,1) & dt_time < datetime(2017,1,1));
switch siteFlag{siteLoop}
    case 'puget'
for i = 1:avgNum
    plot(dt_time(ind2),tempSurf(i,ind2),'color',[colors(i,:) .5],'linewidth',1,'HandleVisibility','off'); 
end
for i = 1:avgNum
    plot(dailyTT.Time(ind1),smoothClimSurf(days(ind1),i),'color',colors(i,:),'linewidth',2)
end
if avgNum == length(files)
    legend('Point Wells','Carr Inlet','Twanoh','Hoodsport','Hansville','Dabob Bay','Location','NorthWest','box','off')
else
    legend('Point Wells & Hansville','Hoodsport & Dabob Bay','Location','NorthWest','box','off')
end
    otherwise
plot(dailyTT.Time(ind1),smoothClimSurf(days(ind1)),'k','linewidth',1.5)
plot(dt_time(ind2),tempSurf(ind2),'color',red,'linewidth',1.5); 
end
set(gca,'ylim',[6 25],'fontsize',16)
ylabel('\circC'); box on; grid on
tt = ['Surface Temperature at ',siteName{siteLoop}]; title(tt)
subplot(2,1,2); hold on
switch siteFlag{siteLoop}
    case 'puget'
for i = 1:avgNum
    plot(dt_time(ind2),tempBot(i,ind2),'color',[colors(i,:) .5],'linewidth',1.2,'HandleVisibility','off'); 
end
for i = 1:avgNum
    plot(dailyTT.Time(ind1),smoothClimBot(days(ind1),i),'color',colors(i,:),'linewidth',2)
end
set(gca,'ylim',[6 15],'fontsize',16)
if avgNum == length(files)
    legend('Point Wells','Carr Inlet','Twanoh','Hoodsport','Hansville','Dabob Bay','Location','NorthWest','box','off')
else
    legend('Point Wells & Hansville','Hoodsport & Dabob Bay','Location','NorthWest','box','off')
end
    otherwise
plot(dailyTT.Time(ind1),smoothClimBot(days(ind1)),'k','linewidth',1.5)
plot(dt_time(ind2),tempBot(ind2),'color',red,'linewidth',1.5)
set(gca,'ylim',[6 25],'fontsize',16)
end
ylabel('\circC'); box on; grid on
tt = ['Bottom Temperature at ',siteName{siteLoop}]; title(tt)
set(gcf,'color','white')
tt = fullfile(figurePath,['T1_clim_20152016_',siteFlag{siteLoop},'.png']);
if saveSiteFigs; exportgraphics(gcf,tt); end

figure(3); clf; set(gcf,'WindowStyle', 'normal')
subplot(2,1,1); hold on
ind1 = find(dailyTT.Time > datetime(2025,1,1) & dailyTT.Time < datetime(2027,1,1));
ind2 = find(dt_time > datetime(2025,1,1) & dt_time < datetime(2027,1,1));
switch siteFlag{siteLoop}
    case 'puget'
for i = 1:avgNum
    plot(dt_time(ind2),tempSurf(i,ind2),'color',[colors(i,:) .5],'linewidth',1,'HandleVisibility','off'); 
end
for i = 1:avgNum
    plot(dailyTT.Time(ind1),smoothClimSurf(days(ind1),i),'color',colors(i,:),'linewidth',2)
end
if avgNum == length(files)
    legend('Point Wells','Carr Inlet','Twanoh','Hoodsport','Hansville','Dabob Bay','Location','NorthWest','box','off')
else
    legend('Point Wells & Hansville','Hoodsport & Dabob Bay','Location','NorthWest','box','off')
end
    otherwise
plot(dailyTT.Time(ind1),smoothClimSurf(days(ind1)),'k','linewidth',1.5)
plot(dt_time(ind2),tempSurf(ind2),'color',red,'linewidth',1.5); 
end
set(gca,'ylim',[6 25],'fontsize',16)
ylabel('\circC'); box on; grid on
tt = ['Surface Temperature at ',siteName{siteLoop}]; title(tt)
subplot(2,1,2); hold on
switch siteFlag{siteLoop}
    case 'puget'
for i = 1:avgNum
    plot(dt_time(ind2),tempBot(i,ind2),'color',[colors(i,:) .5],'linewidth',1.2,'HandleVisibility','off'); 
end
for i = 1:avgNum
    plot(dailyTT.Time(ind1),smoothClimBot(days(ind1),i),'color',colors(i,:),'linewidth',2)
end
set(gca,'ylim',[6 15],'fontsize',16)
if avgNum == length(files)
    legend('Point Wells','Carr Inlet','Twanoh','Hoodsport','Hansville','Dabob Bay','Location','NorthWest','box','off')
else
    legend('Point Wells & Hansville','Hoodsport & Dabob Bay','Location','NorthWest','box','off')
end
    otherwise
plot(dailyTT.Time(ind1),smoothClimBot(days(ind1)),'k','linewidth',1.5)
plot(dt_time(ind2),tempBot(ind2),'color',red,'linewidth',1.5)
set(gca,'ylim',[6 25],'fontsize',16)
end
ylabel('\circC'); box on; grid on
tt = ['Bottom Temperature at ',siteName{siteLoop}]; title(tt)
set(gcf,'color','white')
tt = fullfile(figurePath,['T1_clim_20252026_',siteFlag{siteLoop},'.png']);
if saveSiteFigs; exportgraphics(gcf,tt); end
%%
% Calculate daily climatology of standard deviation of anomaly, 
% replicate in a dummy variable, then apply 90-day running mean
% and retain the middle section
dailyStdSurf = groupsummary(anomSurf, string(dailyTT.Time, 'MM-dd'), @(x) std(x, 'omitnan'));
dailyStdBot = groupsummary(anomBot, string(dailyTT.Time, 'MM-dd'), @(x) std(x, 'omitnan'));
stdDummySurf = [dailyStdSurf; dailyStdSurf; dailyStdSurf];
stdDummyBot = [dailyStdBot; dailyStdBot; dailyStdBot];
smoothStdSurf = movmean(stdDummySurf, winLength, 'omitnan');
smoothStdBot = movmean(stdDummyBot, winLength, 'omitnan');
stdSurf = smoothStdSurf(N+1:2*N,:);       % smoothed standard deviation of anomaly
stdBot = smoothStdBot(N+1:2*N,:);         % smoothed standard deviation of anomaly

switch siteFlag{siteLoop}
    case 'puget'
        numLoops = 2;
    otherwise
        numLoops = 1;
end
for i = 1:numLoops
figure(4); clf; set(gcf,'WindowStyle', 'normal')
subplot(2,1,1); hold on
plot(dailyTT.Time,anomSurf(:,i),'color',blue,'linewidth',1)
fill([dailyTT.Time',fliplr(dailyTT.Time')],[stdSurf(days,i)',fliplr(-stdSurf(days,i)')],'k','FaceAlpha',0.1,'EdgeColor','none')      
plot(dailyTT.Time,dailyStdSurf(days,i),'color',green,'linewidth',1.5)
plot(dailyTT.Time,-dailyStdSurf(days,i),'color',green,'linewidth',1)
plot(dailyTT.Time,stdSurf(days,i),'k','linewidth',1.5); 
plot(dailyTT.Time,-stdSurf(days,i),'k','linewidth',1.5)
yline(0,'k','linewidth',1); box on; grid on
set(gca,'ylim',[-6 6],'fontsize',16)
set(gca,'xlim',plot_period)
ylabel('\circC')
tt = ['Surface Temperature Anomaly and Standard Deviation at ',titleTag{siteLoop}{i}]; title(tt)
subplot(2,1,2); hold on
plot(dailyTT.Time,anomBot(:,i),'color',blue,'linewidth',1)
fill([dailyTT.Time',fliplr(dailyTT.Time')],[stdBot(days,i)',fliplr(-stdBot(days,i)')],'k','FaceAlpha',0.1,'EdgeColor','none','HandleVisibility','off')      
plot(dailyTT.Time,dailyStdBot(days,i),'color',green,'linewidth',1.5)
plot(dailyTT.Time,-dailyStdBot(days,i),'color',green,'linewidth',1,'HandleVisibility','off')
plot(dailyTT.Time,stdBot(days,i),'k','linewidth',1.5); 
plot(dailyTT.Time,-stdBot(days,i),'k','linewidth',1.5,'HandleVisibility','off'); 
yline(0,'k','linewidth',1); box on; grid on
set(gca,'ylim',[-6 6],'fontsize',16)
set(gca,'xlim',plot_period)
legend('T Anomaly','T Anomaly Std Clim','T Anomaly Std Clim (Smoothed)','box','off','location','southeast')
ylabel('\circC')
tt = ['Bottom Temperature Anomaly and Standard Deviation at ',titleTag{siteLoop}{i}]; title(tt)
set(gcf,'color','white')
tt = fullfile(figurePath,['T2_anomstd_',char(siteTag{siteLoop}{i}),'.png']);
if saveSiteFigs; exportgraphics(gcf,tt); end

figure(5); clf; set(gcf,'WindowStyle', 'normal')
subplot(2,1,1); hold on
ind = find(dailyTT.Time > datetime(2015,1,1) & dailyTT.Time < datetime(2017,1,1));
plot(dailyTT.Time(ind),anomSurf(ind,i),'color',blue,'linewidth',1.5)
fill([dailyTT.Time(ind)',fliplr(dailyTT.Time(ind)')],[stdSurf(days(ind),i)',fliplr(-stdSurf(days(ind),i)')],'k','FaceAlpha',0.1,'EdgeColor','none')      
plot(dailyTT.Time(ind),dailyStdSurf(days(ind),i),'color',green,'linewidth',1.5)
plot(dailyTT.Time(ind),-dailyStdSurf(days(ind),i),'color',green,'linewidth',1.5)
plot(dailyTT.Time(ind),stdSurf(days(ind),i),'k','linewidth',1.5); 
plot(dailyTT.Time(ind),-stdSurf(days(ind),i),'k','linewidth',1.5)
yline(0,'k','linewidth',1); box on; grid on
set(gca,'ylim',[-6 6],'fontsize',16)
set(gca,'xlim',[datetime(2015,1,1) datetime(2017,1,1)])
ylabel('\circC')
tt = ['Surface Temperature Anomaly and Standard Deviation at ',titleTag{siteLoop}{i}]; title(tt)
subplot(2,1,2); hold on
plot(dailyTT.Time(ind),anomBot(ind,i),'color',blue,'linewidth',1.5)
fill([dailyTT.Time(ind)',fliplr(dailyTT.Time(ind)')],[stdBot(days(ind),i)',fliplr(-stdBot(days(ind),i)')],'k','FaceAlpha',0.1,'EdgeColor','none','HandleVisibility','off')      
plot(dailyTT.Time(ind),dailyStdBot(days(ind),i),'color',green,'linewidth',1.5)
plot(dailyTT.Time(ind),-dailyStdBot(days(ind),i),'color',green,'linewidth',1.5,'HandleVisibility','off')
plot(dailyTT.Time(ind),stdBot(days(ind),i),'k','linewidth',1.5); 
plot(dailyTT.Time(ind),-stdBot(days(ind),i),'k','linewidth',1.5,'HandleVisibility','off')
yline(0,'k','linewidth',1); box on; grid on
set(gca,'ylim',[-6 6],'fontsize',16)
set(gca,'xlim',[datetime(2015,1,1) datetime(2017,1,1)])
legend('T Anomaly','T Anomaly Std Clim','T Anomaly Std Clim (Smoothed)','box','off','location','southeast')
ylabel('\circC')
tt = ['Bottom Temperature Anomaly and Standard Deviation at ',titleTag{siteLoop}{i}]; title(tt)
set(gcf,'color','white')
tt = fullfile(figurePath,['T2_anomstd_20152016_',char(siteTag{siteLoop}{i}),'.png']);
if saveSiteFigs; exportgraphics(gcf,tt); end

figure(6); clf; set(gcf,'WindowStyle', 'normal')
subplot(2,1,1); hold on
ind = find(dailyTT.Time > datetime(2025,1,1) & dailyTT.Time < datetime(2027,1,1));
plot(dailyTT.Time(ind),anomSurf(ind),'color',blue,'linewidth',1.5)
fill([dailyTT.Time(ind)',fliplr(dailyTT.Time(ind)')],[stdSurf(days(ind),i)',fliplr(-stdSurf(days(ind),i)')],'k','FaceAlpha',0.1,'EdgeColor','none')      
plot(dailyTT.Time(ind),dailyStdSurf(days(ind),i),'color',green,'linewidth',1.5)
plot(dailyTT.Time(ind),-dailyStdSurf(days(ind),i),'color',green,'linewidth',1.5)
plot(dailyTT.Time(ind),stdSurf(days(ind),i),'k','linewidth',1.5); 
plot(dailyTT.Time(ind),-stdSurf(days(ind),i),'k','linewidth',1.5)
yline(0,'k','linewidth',1); box on; grid on
set(gca,'ylim',[-6 6],'fontsize',16)
set(gca,'xlim',[datetime(2025,1,1) datetime(2027,1,1)])
ylabel('\circC')
tt = ['Surface Temperature Anomaly and Standard Deviation at ',titleTag{siteLoop}{i}]; title(tt)
subplot(2,1,2); hold on
plot(dailyTT.Time(ind),anomBot(ind),'color',blue,'linewidth',1.5)
fill([dailyTT.Time(ind)',fliplr(dailyTT.Time(ind)')],[stdBot(days(ind),i)',fliplr(-stdBot(days(ind),i)')],'k','FaceAlpha',0.1,'EdgeColor','none','HandleVisibility','off')      
plot(dailyTT.Time(ind),dailyStdBot(days(ind),i),'color',green,'linewidth',1.5)
plot(dailyTT.Time(ind),-dailyStdBot(days(ind),i),'color',green,'linewidth',1.5,'HandleVisibility','off')
plot(dailyTT.Time(ind),stdBot(days(ind),i),'k','linewidth',1.5); 
plot(dailyTT.Time(ind),-stdBot(days(ind),i),'k','linewidth',1.5,'HandleVisibility','off')
yline(0,'k','linewidth',1); box on; grid on
set(gca,'ylim',[-6 6],'fontsize',16)
set(gca,'xlim',[datetime(2025,1,1) datetime(2027,1,1)])
legend('T Anomaly','T Anomaly Std Clim','T Anomaly Std Clim (Smoothed)','box','off','location','southeast')
ylabel('\circC')
tt = ['Bottom Temperature Anomaly and Standard Deviation at ',titleTag{siteLoop}{i}]; title(tt)
set(gcf,'color','white')
tt = fullfile(figurePath,['T2_anomstd_20252026_',char(siteTag{siteLoop}{i}),'.png']);
if saveSiteFigs; exportgraphics(gcf,tt); end
end
%%
% Standardize anomaly using the smoothed daily climatological variability
% and smooth standardized anomaly with running mean filter
minValidPoints = ceil(winLengthAnomaly(1) * minCoverage);
switch smooth_anomaly_step
    case 'before'
smoothAnomSurf = movmean(anomSurf, winLengthAnomaly, 'omitnan');
smoothAnomBot = movmean(anomBot, winLengthAnomaly, 'omitnan');
validCount = movsum(~isnan(anomSurf), winLengthAnomaly);
smoothAnomSurf(validCount < minValidPoints) = NaN;
validCount = movsum(~isnan(anomBot), winLengthAnomaly);
smoothAnomBot(validCount < minValidPoints) = NaN;
% Retain NaNs for any gaps larger than maxGapDays
isMissing  = isnan(anomSurf(:)); 
edges      = diff([false; isMissing; false]);
gapStarts  = find(edges == 1);
gapEnds    = find(edges == -1) - 1;
gapLengths = gapEnds - gapStarts + 1;
largeGapMask = false(size(anomSurf));
for k = 1:numel(gapLengths)
    if gapLengths(k) > maxGapDays
        largeGapMask(gapStarts(k):gapEnds(k)) = true;
    end
end
smoothAnomSurf(largeGapMask) = NaN;

isMissing  = isnan(anomBot(:)); 
edges      = diff([false; isMissing; false]);
gapStarts  = find(edges == 1);
gapEnds    = find(edges == -1) - 1;
gapLengths = gapEnds - gapStarts + 1;
largeGapMask = false(size(anomBot));
for k = 1:numel(gapLengths)
    if gapLengths(k) > maxGapDays
        largeGapMask(gapStarts(k):gapEnds(k)) = true;
    end
end
smoothAnomBot(largeGapMask) = NaN;
stdAnomSurf = smoothAnomSurf;
stdAnomBot = smoothAnomBot;
% Standardize anomaly with smoothed std climatology
smoothAnomSurf = smoothAnomSurf ./ stdSurf(days);
smoothAnomBot = smoothAnomBot ./ stdBot(days);

    case 'after'
stdAnomSurf = anomSurf ./ stdSurf(days);
stdAnomBot = anomBot ./ stdBot(days);
smoothAnomSurf = movmean(stdAnomSurf, winLengthAnomaly, 'omitnan');
smoothAnomBot = movmean(stdAnomBot, winLengthAnomaly, 'omitnan');
validCount = movsum(~isnan(stdAnomSurf), winLengthAnomaly);
smoothAnomSurf(validCount < minValidPoints | isnan(stdAnomSurf)) = NaN;
validCount = movsum(~isnan(stdAnomBot), winLengthAnomaly);
smoothAnomBot(validCount < minValidPoints | isnan(stdAnomBot)) = NaN;
% Retain NaNs for any gaps larger than maxGapDays
isMissing  = isnan(anomSurf(:)); 
edges      = diff([false; isMissing; false]);
gapStarts  = find(edges == 1);
gapEnds    = find(edges == -1) - 1;
gapLengths = gapEnds - gapStarts + 1;
largeGapMask = false(size(anomSurf));
for k = 1:numel(gapLengths)
    if gapLengths(k) > maxGapDays
        largeGapMask(gapStarts(k):gapEnds(k)) = true;
    end
end
smoothAnomSurf(largeGapMask) = NaN;

isMissing  = isnan(anomBot(:)); 
edges      = diff([false; isMissing; false]);
gapStarts  = find(edges == 1);
gapEnds    = find(edges == -1) - 1;
gapLengths = gapEnds - gapStarts + 1;
largeGapMask = false(size(anomBot));
for k = 1:numel(gapLengths)
    if gapLengths(k) > maxGapDays
        largeGapMask(gapStarts(k):gapEnds(k)) = true;
    end
end
smoothAnomBot(largeGapMask) = NaN;
end
clear dailyStdSurf dailyStdBot stdDummySurf stdDummyBot 

switch siteFlag{siteLoop}
    case 'puget'
        numLoops = 2;
    otherwise
        numLoops = 1;
end
for i = 1:numLoops
figure(7); clf; set(gcf,'WindowStyle', 'normal')
subplot(2,1,1)
yline(0,'k','linewidth',1.5,'HandleVisibility','off'); hold on
plot(dailyTT.Time,anomSurf(:,i),'color',blue,'linewidth',1.5); 
plot(dailyTT.Time,stdAnomSurf(:,i),'color',green,'linewidth',1.5)
plot(dailyTT.Time,smoothAnomSurf(:,i),'color',magenta,'linewidth',2); 
set(gca,'ylim',[-6 6],'fontsize',16); box on; grid on
set(gca,'xlim',plot_period)
tt = ['Surface Standardized Temperature Anomaly at ',titleTag{siteLoop}{i}];title(tt)
subplot(2,1,2)
yline(0,'k','linewidth',1.5,'HandleVisibility','off'); hold on
plot(dailyTT.Time,anomBot(:,i),'color',blue,'linewidth',1.5); 
plot(dailyTT.Time,stdAnomSurf(:,i),'color',green,'linewidth',1.5)
plot(dailyTT.Time,smoothAnomBot(:,i),'color',magenta,'linewidth',2); 
switch smooth_anomaly_step
    case 'before'
        legend('T Anomaly','T Anomaly (Smoothed)','Standardized T Anomaly (Smoothed)','box','off','location','southeast')
    case 'after'
        legend('T Anomaly','Standardized T Anomaly','Standardized T Anomaly (Smoothed)','box','off','location','southeast')
end
set(gca,'ylim',[-6 6],'fontsize',16); box on; grid on
set(gca,'xlim',plot_period)
tt = ['Bottom Standardized Temperature Anomaly at ', titleTag{siteLoop}{i}]; title(tt);
set(gcf,'color','white')
switch filterDirection
    case 'centered'
        tt = fullfile(figurePath,['T3_standardAnom_',num2str(winLengthAnomaly),'dayCenteredFilter_',char(siteTag{siteLoop}{i}),'.png']);
    case 'trailing'
        tt = fullfile(figurePath,['T3_standardAnom_',num2str(winLengthAnomaly(1)+1),'dayTrailingFilter_',char(siteTag{siteLoop}{i}),'.png']);
end
if saveSiteFigs; exportgraphics(gcf,tt); end

figure(8); clf; set(gcf,'WindowStyle', 'normal')
ind = find(dailyTT.Time > datetime(2015,1,1) & dailyTT.Time < datetime(2017,1,1));
subplot(2,1,1)
yline(0,'k','linewidth',1.5,'HandleVisibility','off'); hold on
plot(dailyTT.Time(ind),anomSurf(ind,i),'color',blue,'linewidth',1.5); 
plot(dailyTT.Time(ind),stdAnomSurf(ind,i),'color',green,'linewidth',1.5)
plot(dailyTT.Time(ind),smoothAnomSurf(ind,i),'color',magenta,'linewidth',2); 
set(gca,'ylim',[-6 6],'fontsize',16); box on; grid on
set(gca,'xlim',[datetime(2015,1,1) datetime(2017,1,1)])
tt = ['Surface Standardized Temperature Anomaly at ', titleTag{siteLoop}{i}]; title(tt);
subplot(2,1,2)
yline(0,'k','linewidth',1.5,'HandleVisibility','off'); hold on
plot(dailyTT.Time(ind),anomBot(ind,i),'color',blue,'linewidth',1.5); 
plot(dailyTT.Time(ind),stdAnomBot(ind,i),'color',green,'linewidth',1.5)
plot(dailyTT.Time(ind),smoothAnomBot(ind,i),'color',magenta,'linewidth',2); 
switch smooth_anomaly_step
    case 'before'
        legend('T Anomaly','T Anomaly (Smoothed)','Standardized T Anomaly (Smoothed)','box','off','location','southeast')
    case 'after'
        legend('T Anomaly','Standardized T Anomaly','Standardized T Anomaly (Smoothed)','box','off','location','southeast')
end
set(gca,'ylim',[-6 6],'fontsize',16); box on; grid on
set(gca,'xlim',[datetime(2015,1,1) datetime(2017,1,1)])
tt = ['Bottom Standardized Temperature Anomaly at ', titleTag{siteLoop}{i}]; title(tt);
set(gcf,'color','white')
switch filterDirection
    case 'centered'
        tt = fullfile(figurePath,['T3_standardAnom_20152016_',num2str(winLengthAnomaly),'dayCenteredFilter_',char(siteTag{siteLoop}{i}),'.png']);
    case 'trailing'
        tt = fullfile(figurePath,['T3_standardAnom_20152016_',num2str(winLengthAnomaly(1)+1),'dayTrailingFilter_',char(siteTag{siteLoop}{i}),'.png']);
end
if saveSiteFigs; exportgraphics(gcf,tt); end

figure(9); clf; set(gcf,'WindowStyle', 'normal')
ind = find(dailyTT.Time > datetime(2025,1,1) & dailyTT.Time < datetime(2027,1,1));
subplot(2,1,1)
yline(0,'k','linewidth',1.5,'HandleVisibility','off'); hold on
plot(dailyTT.Time(ind),anomSurf(ind,i),'color',blue,'linewidth',1.5); 
plot(dailyTT.Time(ind),stdAnomSurf(ind,i),'color',green,'linewidth',1.5)
plot(dailyTT.Time(ind),smoothAnomSurf(ind,i),'color',magenta,'linewidth',2); 
set(gca,'ylim',[-6 12],'fontsize',16); box on; grid on
set(gca,'xlim',[datetime(2025,1,1) datetime(2027,1,1)])
tt = ['Surface Standardized Temperature Anomaly at ', titleTag{siteLoop}{i}]; title(tt);
subplot(2,1,2)
yline(0,'k','linewidth',1.5,'HandleVisibility','off'); hold on
plot(dailyTT.Time(ind),anomBot(ind,i),'color',blue,'linewidth',1.5); 
plot(dailyTT.Time(ind),stdAnomBot(ind,i),'color',green,'linewidth',1.5)
plot(dailyTT.Time(ind),smoothAnomBot(ind,i),'color',magenta,'linewidth',2); 
switch smooth_anomaly_step
    case 'before'
        legend('T Anomaly','T Anomaly (Smoothed)','Standardized T Anomaly (Smoothed)','box','off','location','southeast')
    case 'after'
        legend('T Anomaly','Standardized T Anomaly','Standardized T Anomaly (Smoothed)','box','off','location','southeast')
end
set(gca,'ylim',[-6 12],'fontsize',16); box on; grid on
set(gca,'xlim',[datetime(2025,1,1) datetime(2027,1,1)])
tt = ['Bottom Standardized Temperature Anomaly at ', titleTag{siteLoop}{i}]; title(tt);
set(gcf,'color','white')
switch filterDirection
    case 'centered'
        tt = fullfile(figurePath,['T3_standardAnom_20252026_',num2str(winLengthAnomaly),'dayCenteredFilter_',char(siteTag{siteLoop}{i}),'.png']);
    case 'trailing'
        tt = fullfile(figurePath,['T3_standardAnom_20252026_',num2str(winLengthAnomaly(1)+1),'dayTrailingFilter_',char(siteTag{siteLoop}{i}),'.png']);
end
if saveSiteFigs; exportgraphics(gcf,tt); end
% Save smoothed standardized anomaly for each site to plot second step
% indicators at multiple sites together
finalAnomSurf{siteLoop+i-1} = smoothAnomSurf(:,i);
finalAnomBot{siteLoop+i-1} = smoothAnomBot(:,i);
timeAnom{siteLoop+i-1} = dailyTT.Time;
end
end
%%
timeBase = min(cellfun(@(x) min(x, [], 'all'), timeAnom)):1:max(cellfun(@(x) max(x, [], 'all'), timeAnom)); timeBase = timeBase(:);
AnomSurfInt = cellfun(@(x, y) interp1(x, y, timeBase),timeAnom,finalAnomSurf,'UniformOutput',false);
AnomBotInt = cellfun(@(x, y) interp1(x, y, timeBase),timeAnom,finalAnomBot,'UniformOutput',false);
TTsurf = timetable(timeBase, [AnomSurfInt{:}],'VariableNames',{'AnomSurf'});
TTbot = timetable(timeBase, [AnomBotInt{:}],'VariableNames',{'AnomBot'});
TTsurfAnnual = retime(TTsurf,'yearly','mean');
TTbotAnnual = retime(TTbot,'yearly','mean');
ind = find(timeBase >= datetime(2026,1,1) & timeBase <= datetime(2026,12,31));
surfMean = mean(TTsurf.AnomSurf(ind,:),1,'omitnan');
botMean = mean(TTbot.AnomBot(ind,:),1,'omitnan');
surfCum = sum(TTsurf.AnomSurf(ind,:),1,'omitnan');
botCum = sum(TTbot.AnomBot(ind,:),1,'omitnan');

figure(10); clf; set(gcf,'WindowStyle', 'normal')
subplot(2,1,1)
yline(0,'k','linewidth',1.5,'HandleVisibility','off'); hold on
plot(timeBase,TTsurf.AnomSurf(:,1),'color',gold,'linewidth',1.5); 
plot(timeBase,TTsurf.AnomSurf(:,2),'color',red,'linewidth',1.5); 
plot(timeBase,TTsurf.AnomSurf(:,3),'color',purple,'linewidth',1.5); 
plot(timeBase,TTsurf.AnomSurf(:,4),'color',blue,'linewidth',1.5); 
plot(timeBase,TTsurf.AnomSurf(:,5),'color',green,'linewidth',1.5); 
set(gca,'xlim',plot_period,'ylim',[-5 5],'ytick',-5:1:5,'fontsize',16); box on; grid on;
title('Daily Surface Standardized Temperature Anomaly');
subplot(2,1,2)
yline(0,'k','linewidth',1.5,'HandleVisibility','off'); hold on
plot(timeBase,TTbot.AnomBot(:,1),'color',gold,'linewidth',1.5); 
plot(timeBase,TTbot.AnomBot(:,2),'color',red,'linewidth',1.5); 
plot(timeBase,TTbot.AnomBot(:,3),'color',purple,'linewidth',1.5); 
plot(timeBase,TTbot.AnomBot(:,4),'color',blue,'linewidth',1.5); 
plot(timeBase,TTbot.AnomBot(:,5),'color',green,'linewidth',1.5); 
legend(string([titleTag{:}]),'location','north','box','off','orientation','horizontal')
set(gca,'xlim',plot_period,'ylim',[-5 5],'ytick',-5:1:5,'fontsize',16); box on; grid on;
title('Daily Bottom Standardized Temperature Anomaly');
set(gcf,'color','white')
tt = fullfile(figurePath,'DailyAnomAllSites.png'); exportgraphics(gcf,tt); 

figure(11); clf; set(gcf,'WindowStyle', 'normal')
ax1 = subplot(2,1,1); colororder(ax1,[gold; red; purple; blue; green])
yline(0,'k','linewidth',1.5,'HandleVisibility','off'); hold(ax1,'on')
h1 = plot(ax1, TTsurfAnnual.timeBase,TTsurfAnnual.AnomSurf,'.-','linewidth',1.5,'MarkerSize', 15); 
legend(string([titleTag{:}]),'location','south','box','off','orientation','horizontal')
set(gca,'xlim',plot_period,'ylim',[-3 3],'fontsize',16); box on; grid on;
title('Annual Mean Surface Standardized Temperature Anomaly');
addSideStats(ax1, h1, surfMean, surfCum, {'2026 Mean', '(°C)'}, {'2026 Cumul.', '(°C·d)'});
ax2 = subplot(2,1,2); colororder(ax2,[gold; red; purple; blue; green])
yline(0,'k','linewidth',1.5,'HandleVisibility','off'); hold(ax2,'on')
h2 = plot(ax2, TTbotAnnual.timeBase,TTbotAnnual.AnomBot,'.-','linewidth',1.5,'MarkerSize', 15); 
set(gca,'xlim',plot_period,'ylim',[-3 3],'fontsize',16); box on; grid on;
title('Annual Mean Bottom Standardized Temperature Anomaly');
addSideStats(ax2, h2, botMean, botCum, {'2026 Mean', '(°C)'}, {'2026 Cumul.', '(°C·d)'});
set(gcf,'color','white')
tt = fullfile(figurePath,'AnnualAnomAllSites.png'); exportgraphics(gcf,tt); 

function addSideStats(ax, lineHandles, leftVals, rightVals, leftHeader, rightHeader)
    if iscell(leftVals), leftVals = [leftVals{:}]; end
    if iscell(rightVals), rightVals = [rightVals{:}]; end
    if istable(leftVals) || istimetable(leftVals), leftVals = table2array(leftVals); end
    if istable(rightVals) || istimetable(rightVals), rightVals = table2array(rightVals); end

    leftVals = leftVals(:);
    rightVals = rightVals(:);
    n = numel(lineHandles);
    yPos = linspace(0.88, 0.12, n);

    % Center X positions for left and right margin columns
    xLeft  = -0.095;
    xRight = 1.055;

    % Headers centered at xLeft and xRight
    text(ax, xLeft, 1.02, leftHeader, 'Units', 'normalized', ...
        'FontSize', 11, 'FontWeight', 'bold', ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
    text(ax, xRight, 1.02, rightHeader, 'Units', 'normalized', ...
        'FontSize', 11, 'FontWeight', 'bold', ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');

    for k = 1:min([n, numel(leftVals), numel(rightVals)])
        c = lineHandles(k).Color;

        % LEFT SIDE: Centered directly under leftHeader
        text(ax, xLeft, yPos(k), sprintf('%.2f', leftVals(k)), 'Units', 'normalized', ...
            'Color', c, 'FontSize', 12, 'FontWeight', 'bold', ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');

        % RIGHT SIDE: Centered directly under rightHeader
        text(ax, xRight, yPos(k), sprintf('%.1f', rightVals(k)), 'Units', 'normalized', ...
            'Color', c, 'FontSize', 12, 'FontWeight', 'bold', ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
    end
end
