% This script loads historical OISST data downloaded at grid points 
% nearest the pre-selected mooring sites using download_oisst.py. 
% Daily climatologies are calculated, smoothed using a Lanczos filter,
% then anomalies are calculated, standardized by the smoothed daily climatology
% of the anomaly standard deviation, then the final product is the 90-day
% running mean smoothed standardized anomaly.

clear; close all 

clim_period = [datetime(2007,1,1) datetime(2026,12,31)];    % Climatology baseline time decided at 
                                                            % WCOA Temperature Indicator Workshop
plot_period = [datetime(1981,9,1) datetime(2026,12,31)];    % Time period to be displayed on plots                                                          

dataPath = '~/Desktop/NHLine/Temperature/WCOA_Temp_Indicator/data/';

% List mooring sites
siteFlag{1} = 'delMar';     siteName{1} = 'Del Mar';                      
siteFlag{2} = 'monterey';   siteName{2} = 'Monterey';
siteFlag{3} = 'newport';    siteName{3} = 'Newport';                  
%siteFlag{4} = 'puget';      siteName{4} = 'Puget Sound';  

% Additional text tags for figure filenames and titles
siteTag = siteFlag; titleTag = siteName;

% Set up line colors based on cmocean phase colormap
colors = cmocean('phase',8); 
gold = colors(1,:); red = colors(2,:); magenta = colors(3,:); 
purple = colors(4,:); blue = colors(5,:); green = colors(7,:); 

finalAnomSurf = cell(1,length(siteFlag));
timeAnom = cell(1,length(siteFlag));

% Choose filters for smoothing of climatology and anomaly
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

for siteLoop = 1:length(siteFlag)
figurePath = ['~/Desktop/NHLine/Temperature/WCOA_Temp_Indicator/figures/oisst/',siteFlag{siteLoop},'/'];
file = fullfile(dataPath,['oisst_',siteFlag{siteLoop},'.csv']);
TT = readtable(file);

% Calculate daily climatology of temperature
include_ind = find(TT.time >= clim_period(1) & TT.time <= clim_period(2));
dayOfYearStr = string(TT.time(include_ind), 'MM-dd');
dailyClimSurf = groupsummary(TT.sst(include_ind,:), dayOfYearStr, 'mean');

% Replicate daily climatology in a dummy variable, then apply 
% filter and retain the middle section
SurfDummy = [dailyClimSurf; dailyClimSurf; dailyClimSurf];

dt = 1;          % Sampling interval (days)
T = 30;          % Half-window length (days)
N = length(dailyClimSurf);
switch filterType
    case 'running_mean'
        smoothClimSurf = movmean(SurfDummy, winLength, 'omitnan');
        smoothClimSurf = smoothClimSurf(N+1:2*N,:);
    case 'lanczos'
% Compute Lanczos filter weights
fc = 1 / T;                     
M  = round(2 * T / dt);         
k  = (-M:M)';
weights = (2 * fc * sinc(2 * fc * k * dt)) .* sinc(k / M);
weights = weights / sum(weights);
filteredData = conv(SurfDummy, weights, 'same');
smoothClimSurf = filteredData(N+1:2*N,:);
end

% Calulate anomaly from smoothed daily climatology
dayLabels = unique(string(TT.time, 'MM-dd')); 
[~, days] = ismember(string(TT.time, 'MM-dd'), dayLabels);
anomSurf = TT.sst - smoothClimSurf(days,:);
clear dailyClimSurf SurfDummy

% Plot temperature time series and climatology
figure(1); clf; set(gcf,'WindowStyle', 'normal','position',[515 700 1394 420]); hold on
plot(TT.time,smoothClimSurf(days),'k','linewidth',1.5)
plot(TT.time,TT.sst,'color',red); 
set(gca,'ylim',[6 25],'fontsize',16)
set(gca,'xlim',plot_period)
ylabel('\circC'); box on; grid on
tt = ['OISST at ',siteName{siteLoop}]; title(tt)
set(gcf,'color','white')
tt = fullfile(figurePath,['T1_clim_',siteFlag{siteLoop},'_oisst.png']);
exportgraphics(gcf,tt)

figure(2); clf; set(gcf,'WindowStyle', 'normal','position',[515 700 1394 420]); hold on
ind1 = find(TT.time > datetime(2015,1,1) & TT.time < datetime(2017,1,1));
ind2 = find(TT.time > datetime(2015,1,1) & TT.time < datetime(2017,1,1));
plot(TT.time(ind1),smoothClimSurf(days(ind1)),'k','linewidth',1.5)
plot(TT.time(ind2),TT.sst(ind2),'color',red,'linewidth',1.5); 
set(gca,'ylim',[6 25],'fontsize',16)
ylabel('\circC'); box on; grid on
tt = ['OISST at ',siteName{siteLoop}]; title(tt)
set(gcf,'color','white')
tt = fullfile(figurePath,['T1_clim_20152016_',siteFlag{siteLoop},'_oisst.png']);
exportgraphics(gcf,tt)

figure(2); clf; set(gcf,'WindowStyle', 'normal','position',[515 700 1394 420]); hold on
ind1 = find(TT.time > datetime(2025,1,1) & TT.time < datetime(2027,1,1));
ind2 = find(TT.time > datetime(2025,1,1) & TT.time < datetime(2027,1,1));
plot(TT.time(ind1),smoothClimSurf(days(ind1)),'k','linewidth',1.5)
plot(TT.time(ind2),TT.sst(ind2),'color',red,'linewidth',1.5); 
set(gca,'ylim',[6 25],'fontsize',16)
ylabel('\circC'); box on; grid on
tt = ['OISST at ',siteName{siteLoop}]; title(tt)
set(gcf,'color','white')
tt = fullfile(figurePath,['T1_clim_20252026_',siteFlag{siteLoop},'.png']);
exportgraphics(gcf,tt)

% Calculate daily climatology of standard deviation of anomaly, 
% replicate in a dummy variable, then apply 90-day running mean
% and retain the middle section
dailyStdSurf = groupsummary(anomSurf, string(TT.time, 'MM-dd'), @(x) std(x, 'omitnan'));
stdDummySurf = [dailyStdSurf; dailyStdSurf; dailyStdSurf];
smoothStdSurf = movmean(stdDummySurf, winLength, 'omitnan');
stdSurf = smoothStdSurf(N+1:2*N,:);       % smoothed standard deviation of anomaly

figure(4); clf; set(gcf,'WindowStyle', 'normal','position',[515 700 1394 420]); hold on
plot(TT.time,anomSurf,'color',blue,'linewidth',1)
fill([TT.time',fliplr(TT.time')],[stdSurf(days)',fliplr(-stdSurf(days)')],'k','FaceAlpha',0.1,'EdgeColor','none')      
plot(TT.time,dailyStdSurf(days),'color',green,'linewidth',1.5)
plot(TT.time,-dailyStdSurf(days),'color',green,'linewidth',1)
plot(TT.time,stdSurf(days),'k','linewidth',1.5); 
plot(TT.time,-stdSurf(days),'k','linewidth',1.5)
yline(0,'k','linewidth',1); box on; grid on
set(gca,'ylim',[-6 6],'fontsize',16)
set(gca,'xlim',plot_period)
ylabel('\circC')
tt = ['OISST Anomaly and Standard Deviation at ',titleTag{siteLoop}]; title(tt)
set(gcf,'color','white')
tt = fullfile(figurePath,['T2_anomstd_',siteTag{siteLoop},'_oisst.png']);
exportgraphics(gcf,tt)

figure(5); clf; set(gcf,'WindowStyle', 'normal','position',[515 700 1394 420]); hold on
ind = find(TT.time > datetime(2015,1,1) & TT.time < datetime(2017,1,1));
plot(TT.time(ind),anomSurf(ind),'color',blue,'linewidth',1.5)
fill([TT.time(ind)',fliplr(TT.time(ind)')],[stdSurf(days(ind))',fliplr(-stdSurf(days(ind))')],'k','FaceAlpha',0.1,'EdgeColor','none')      
plot(TT.time(ind),dailyStdSurf(days(ind)),'color',green,'linewidth',1.5)
plot(TT.time(ind),-dailyStdSurf(days(ind)),'color',green,'linewidth',1.5)
plot(TT.time(ind),stdSurf(days(ind)),'k','linewidth',1.5); 
plot(TT.time(ind),-stdSurf(days(ind)),'k','linewidth',1.5)
yline(0,'k','linewidth',1); box on; grid on
set(gca,'ylim',[-6 6],'fontsize',16)
set(gca,'xlim',[datetime(2015,1,1) datetime(2017,1,1)])
ylabel('\circC')
tt = ['OISST Anomaly and Standard Deviation at ',titleTag{siteLoop}]; title(tt)
set(gcf,'color','white')
tt = fullfile(figurePath,['T2_anomstd_20152016_',siteTag{siteLoop},'_oisst.png']);
exportgraphics(gcf,tt)

figure(6); clf; set(gcf,'WindowStyle', 'normal','position',[515 700 1394 420]); hold on
ind = find(TT.time > datetime(2025,1,1) & TT.time < datetime(2027,1,1));
plot(TT.time(ind),anomSurf(ind),'color',blue,'linewidth',1.5)
fill([TT.time(ind)',fliplr(TT.time(ind)')],[stdSurf(days(ind))',fliplr(-stdSurf(days(ind))')],'k','FaceAlpha',0.1,'EdgeColor','none')      
plot(TT.time(ind),dailyStdSurf(days(ind)),'color',green,'linewidth',1.5)
plot(TT.time(ind),-dailyStdSurf(days(ind)),'color',green,'linewidth',1.5)
plot(TT.time(ind),stdSurf(days(ind)),'k','linewidth',1.5); 
plot(TT.time(ind),-stdSurf(days(ind)),'k','linewidth',1.5)
yline(0,'k','linewidth',1); box on; grid on
set(gca,'ylim',[-6 6],'fontsize',16)
set(gca,'xlim',[datetime(2025,1,1) datetime(2027,1,1)])
ylabel('\circC')
tt = ['OISST Anomaly and Standard Deviation at ',titleTag{siteLoop}]; title(tt)
set(gcf,'color','white')
tt = fullfile(figurePath,['T2_anomstd_20252026_',siteTag{siteLoop},'_oisst.png']);
exportgraphics(gcf,tt)

% Standardize anomaly using the smoothed daily climatological variability
% and smooth standardized anomaly with running mean filter
minValidPoints = ceil(winLengthAnomaly(1) * minCoverage);
switch smooth_anomaly_step
    case 'before'
smoothAnomSurf = movmean(anomSurf, winLengthAnomaly, 'omitnan');
validCount = movsum(~isnan(anomSurf), winLengthAnomaly);
smoothAnomSurf(validCount < minValidPoints) = NaN;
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
% Standardize anomaly with smoothed std climatology
smoothAnomSurf = smoothAnomSurf ./ stdSurf(days);

    case 'after'
stdAnomSurf = anomSurf ./ stdSurf(days);
smoothAnomSurf = movmean(stdAnomSurf, winLengthAnomaly, 'omitnan');
validCount = movsum(~isnan(stdAnomSurf), winLengthAnomaly);
smoothAnomSurf(validCount < minValidPoints | isnan(stdAnomSurf)) = NaN;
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
end
clear dailyStdSurf stdDummySurf 

figure(7); clf; set(gcf,'WindowStyle', 'normal','position',[515 700 1394 420]); 
yline(0,'k','linewidth',1.5,'HandleVisibility','off'); hold on
plot(TT.time,anomSurf,'color',blue,'linewidth',1.5); 
plot(TT.time,stdAnomSurf,'color',green,'linewidth',1.5)
plot(TT.time,smoothAnomSurf,'color',magenta,'linewidth',2); 
set(gca,'ylim',[-6 6],'fontsize',16); box on; grid on
set(gca,'xlim',plot_period)
tt = ['Standardized OISST Anomaly at ',titleTag{siteLoop}];title(tt)
set(gcf,'color','white')
switch filterDirection
    case 'centered'
        tt = fullfile(figurePath,['T3_standardAnom_',num2str(winLengthAnomaly),'dayCenteredFilter_',siteTag{siteLoop},'_oisst.png']);
    case 'trailing'
        tt = fullfile(figurePath,['T3_standardAnom_',num2str(winLengthAnomaly(1)+1),'dayTrailingFilter_',siteTag{siteLoop},'_oisst.png']);
end
exportgraphics(gcf,tt)

figure(8); clf; set(gcf,'WindowStyle', 'normal','position',[515 700 1394 420])
ind = find(TT.time > datetime(2015,1,1) & TT.time < datetime(2017,1,1));
yline(0,'k','linewidth',1.5,'HandleVisibility','off'); hold on
plot(TT.time(ind),anomSurf(ind),'color',blue,'linewidth',1.5); 
plot(TT.time(ind),stdAnomSurf(ind),'color',green,'linewidth',1.5)
plot(TT.time(ind),smoothAnomSurf(ind),'color',magenta,'linewidth',2); 
set(gca,'ylim',[-6 6],'fontsize',16); box on; grid on
set(gca,'xlim',[datetime(2015,1,1) datetime(2017,1,1)])
tt = ['Standardized OISST Anomaly at ', titleTag{siteLoop}]; title(tt);
set(gcf,'color','white')
switch filterDirection
    case 'centered'
        tt = fullfile(figurePath,['T3_standardAnom_20152016_',num2str(winLengthAnomaly),'dayCenteredFilter_',siteTag{siteLoop},'_oisst.png']);
    case 'trailing'
        tt = fullfile(figurePath,['T3_standardAnom_20152016_',num2str(winLengthAnomaly(1)+1),'dayTrailingFilter_',siteTag{siteLoop},'_oisst.png']);
end
exportgraphics(gcf,tt)

figure(9); clf; set(gcf,'WindowStyle', 'normal','position',[515 700 1394 420])
ind = find(TT.time > datetime(2025,1,1) & TT.time < datetime(2027,1,1));
yline(0,'k','linewidth',1.5,'HandleVisibility','off'); hold on
plot(TT.time(ind),anomSurf(ind),'color',blue,'linewidth',1.5); 
plot(TT.time(ind),stdAnomSurf(ind),'color',green,'linewidth',1.5)
plot(TT.time(ind),smoothAnomSurf(ind),'color',magenta,'linewidth',2); 
set(gca,'ylim',[-6 6],'fontsize',16); box on; grid on
set(gca,'xlim',[datetime(2025,1,1) datetime(2027,1,1)])
tt = ['Standardized OISST Anomaly at ', titleTag{siteLoop}]; title(tt);
set(gcf,'color','white')
switch filterDirection
    case 'centered'
        tt = fullfile(figurePath,['T3_standardAnom_20252026_',num2str(winLengthAnomaly),'dayCenteredFilter_',siteTag{siteLoop},'_oisst.png']);
    case 'trailing'
        tt = fullfile(figurePath,['T3_standardAnom_20252026_',num2str(winLengthAnomaly(1)+1),'dayTrailingFilter_',siteTag{siteLoop},'_oisst.png']);
end
exportgraphics(gcf,tt)
% Save smoothed standardized anomaly for each site to plot second step
% indicators at multiple sites together
finalAnomSurf{siteLoop} = smoothAnomSurf;
timeAnom{siteLoop} = TT.time;
end
%%
timeBase = min(cellfun(@(x) min(x, [], 'all'), timeAnom)):1:max(cellfun(@(x) max(x, [], 'all'), timeAnom)); timeBase = timeBase(:);
AnomSurfInt = cellfun(@(x, y) interp1(x, y, timeBase),timeAnom,finalAnomSurf,'UniformOutput',false);
TTsurf = timetable(timeBase, [AnomSurfInt{:}],'VariableNames',{'AnomSurf'});
TTsurfAnnual = retime(TTsurf,'yearly','mean');
ind = find(timeBase >= datetime(2026,1,1) & timeBase <= datetime(2026,12,31));
surfMean = mean(TTsurf.AnomSurf(ind,:),1,'omitnan');
surfCum = sum(TTsurf.AnomSurf(ind,:),1,'omitnan');

figure(10); clf; set(gcf,'WindowStyle', 'normal','position',[515 700 1394 420])
ax1 = subplot(1,1,1); colororder(ax1,[gold; red; purple; blue; green])
yline(0,'k','linewidth',1.5,'HandleVisibility','off'); hold on
plot(ax1, TTsurf.timeBase,TTsurf.AnomSurf,'linewidth',1.5,'MarkerSize', 15); 
legend(titleTag,'location','south','box','off','orientation','horizontal')
set(gca,'xlim',plot_period,'ylim',[-5 5],'ytick',-5:1:5,'fontsize',16); box on; grid on;
title('Daily OISST Standardized Temperature Anomaly');
set(gcf,'color','white')
tt = fullfile(figurePath,'DailyAnomAllSites.png'); exportgraphics(gcf,tt); 

figure(11); clf; set(gcf,'WindowStyle', 'normal','position',[515 700 1394 420])
ax1 = subplot(1,1,1); colororder(ax1,[gold; red; purple; blue; green])
yline(0,'k','linewidth',1.5,'HandleVisibility','off'); hold(ax1,'on')
h1 = plot(ax1, TTsurfAnnual.timeBase,TTsurfAnnual.AnomSurf,'.-','linewidth',1.5,'MarkerSize', 15); 
legend(titleTag,'location','south','box','off','orientation','horizontal')
set(gca,'xlim',plot_period,'ylim',[-3 3],'fontsize',16); box on; grid on;
title('Annual Mean OISST Standardized Temperature Anomaly');
addSideStats(ax1, h1, surfMean, surfCum, {'2026 Mean', '(°C)'}, {'2026 Cumul.', '(°C·d)'});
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
    yPos = linspace(0.75, 0.3, n);

    % Center X positions for left and right margin columns
    xLeft  = -0.095;
    xRight = 1.055;

    % Headers centered at xLeft and xRight
    text(ax, xLeft, .9, leftHeader, 'Units', 'normalized', ...
        'FontSize', 11, 'FontWeight', 'bold', ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
    text(ax, xRight, .9, rightHeader, 'Units', 'normalized', ...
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