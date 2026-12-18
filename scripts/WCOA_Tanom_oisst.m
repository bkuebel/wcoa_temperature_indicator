% This script loads historical OISST data downloaded at grid points 
% nearest the pre-selected mooring sites using download_oisst.py. 
% Daily climatologies are calculated, smoothed using a Lanczos filter,
% then anomalies are calculated, standardized by the smoothed daily climatology
% of the anomaly standard deviation, then the final product is the 90-day
% running mean smoothed standardized anomaly.

clear; close all 

clim_period = [datetime(2007,1,1) datetime(2026,12,31)];    % Climatology baseline time decided at 
                                                            % WCOA Temperature Indicator Workshop
plotRange = 'clim';                                         % 'full' to plot the full time range 
                                                            % for each dataset; 'clim' to plot only 
                                                            % the climatology period
dataPath = '~/Desktop/NHLine/Temperature/WCOA_Temp_Indicator/data/';
outputPath = '~/Desktop/NHLine/Temperature/WCOA_Temp_Indicator/output/';

% List mooring sites
siteFlag{1} = 'delmar';         siteName{1} = 'Del Mar';                      
siteFlag{2} = 'monterey';       siteName{2} = 'Monterey';
siteFlag{3} = 'newport';        siteName{3} = 'Newport';                  
siteFlag{4} = 'capeelizabeth';  siteName{4} = 'Cape Elizabeth'; 
siteFlag{5} = 'graysharbor';    siteName{5} = 'Grays Harbor';
siteFlag{6} = 'chaba';          siteName{6} = 'Cha''ba';

% Additional text tags for figure filenames and titles
siteTag = siteFlag; titleTag = siteName;
combineSites = 4:6;             % WA sites to be averaged together

% Set up line colors based on cmocean phase colormap
colors = cmocean('phase',8); 
gold = colors(1,:); red = colors(2,:); magenta = colors(3,:); 
purple = colors(4,:); blue = colors(5,:); green = colors(7,:); 

finalAnomSurf = cell(1,length(siteFlag));
timeAnom = cell(1,length(siteFlag));
dailySST = cell(1,length(siteFlag));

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
file = fullfile(dataPath,[siteFlag{siteLoop},'-oisst.csv']);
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
switch plotRange
    case 'full'
        plot_period = [min(TT.time) clim_period(2)];   % Display the full period for each dataset                                                                                                                    
    case 'clim'
        plot_period = clim_period;   % Display only the climatology period                                                                                                                    
end
figure(1); clf; set(gcf,'WindowStyle', 'normal','position',[515 700 1394 420]); hold on
plot(TT.time,smoothClimSurf(days),'k','linewidth',1.5)
plot(TT.time,TT.sst,'color',red); 
set(gca,'ylim',[6 25],'fontsize',16)
set(gca,'xlim',plot_period)
ylabel('\circC'); box on; grid on
tt = ['OISST at ',siteName{siteLoop}]; title(tt)
set(gcf,'color','white')
switch plotRange
    case 'full'
        tt = fullfile(figurePath,['T1_clim_fullTimeRange_',siteFlag{siteLoop},'_oisst.png']);
    case 'clim'
        tt = fullfile(figurePath,['T1_clim_',siteFlag{siteLoop},'_oisst.png']);
end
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
switch smooth_anomaly_step
    case 'before'
        legend('T Anomaly (\circC)','Smoothed T Anomaly (\circC)','Standardized Smoothed T Anomaly (\sigma)','box','off','location','southeast')
    case 'after'
        legend('T Anomaly (\circC)','Standardized T Anomaly (\sigma)','Smoothed Standardized T Anomaly (\sigma)','box','off','location','southeast')
end
set(gca,'ylim',[-6 6],'fontsize',16); box on; grid on
set(gca,'xlim',plot_period)
tt = ['Standardized OISST Anomaly at ',titleTag{siteLoop}];title(tt)
set(gcf,'color','white')
switch filterDirection
    case 'centered'
        switch plotRange
            case 'full'
        tt = fullfile(figurePath,['T3_standardAnom_fullTimeRange_',num2str(winLengthAnomaly),'dayCenteredFilter_',char(siteTag{siteLoop}),'_oisst.png']);
            case 'clim'
        tt = fullfile(figurePath,['T3_standardAnom_',num2str(winLengthAnomaly),'dayCenteredFilter_',siteTag{siteLoop},'_oisst.png']);
        end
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
switch smooth_anomaly_step
    case 'before'
        legend('T Anomaly (\circC)','Smoothed T Anomaly (\circC)','Standardized Smoothed T Anomaly (\sigma)','box','off','location','southeast')
    case 'after'
        legend('T Anomaly (\circC)','Standardized T Anomaly (\sigma)','Smoothed Standardized T Anomaly (\sigma)','box','off','location','southeast')
end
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
switch smooth_anomaly_step
    case 'before'
        legend('T Anomaly (\circC)','Smoothed T Anomaly (\circC)','Standardized Smoothed T Anomaly (\sigma)','box','off','location','southeast')
    case 'after'
        legend('T Anomaly (\circC)','Standardized T Anomaly (\sigma)','Smoothed Standardized T Anomaly (\sigma)','box','off','location','southeast')
end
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
dailySST{siteLoop} = TT.sst;
end

%% Calculate Quarterly and Annual Means of standardized smoothed anomalies at all sites
timeBase = min(cellfun(@(x) min(x, [], 'all'), timeAnom)):1:max(cellfun(@(x) max(x, [], 'all'), timeAnom)); timeBase = timeBase(:);
timeBase = timeBase(:);
switch plotRange
    case 'full'
        plot_period = [timeBase(1) clim_period(2)];                                                                                                                       
end
AnomSurfInt = cellfun(@(x, y) interp1(x, y, timeBase),timeAnom,finalAnomSurf,'UniformOutput',false);
SST = cellfun(@(x, y) interp1(x, y, timeBase),timeAnom,dailySST,'UniformOutput',false);

% Average Washington sites together
combinedAnom = mean(cat(2,AnomSurfInt{combineSites}),2,'omitnan');
newAnomSurfInt = AnomSurfInt(1:combineSites(1)-1);
newAnomSurfInt{combineSites(1)} = combinedAnom;
AnomSurfInt = newAnomSurfInt;

TTsurf = timetable(timeBase, [AnomSurfInt{:}],'VariableNames',{'AnomSurf'});
TTsurfQuarterly = retime(TTsurf,'quarterly','mean');
TTsurfAnnual = retime(TTsurf,'yearly','mean');
ind = find(timeBase >= datetime(2026,1,1) & timeBase <= datetime(2026,12,31));
surfMean = mean(TTsurf.AnomSurf(ind,:),1,'omitnan');
validCount = sum(~isnan(TTsurf.AnomSurf(ind,:)), 1);
surfCum = sum(TTsurf.AnomSurf(ind,:),1,'omitnan') .* (length(ind)./validCount);
ind = find(timeBase >= datetime(2026,1,1) & timeBase <= datetime(2026,3,31));
surfQ1Mean = mean(TTsurf.AnomSurf(ind,:),1,'omitnan');
validCount = sum(~isnan(TTsurf.AnomSurf(ind,:)), 1);
surfQ1Cum = sum(TTsurf.AnomSurf(ind,:),1,'omitnan') .* (length(ind)./validCount);
ind = find(timeBase >= datetime(2026,4,1) & timeBase <= datetime(2026,6,30));
surfQ2Mean = mean(TTsurf.AnomSurf(ind,:),1,'omitnan');
validCount = sum(~isnan(TTsurf.AnomSurf(ind,:)), 1);
surfQ2Cum = sum(TTsurf.AnomSurf(ind,:),1,'omitnan') .* (length(ind)./validCount);
ind = find(timeBase >= datetime(2026,7,1) & timeBase <= datetime(2026,9,30));
surfQ3Mean = mean(TTsurf.AnomSurf(ind,:),1,'omitnan');
validCount = sum(~isnan(TTsurf.AnomSurf(ind,:)), 1);
surfQ3Cum = sum(TTsurf.AnomSurf(ind,:),1,'omitnan') .* (length(ind)./validCount);
ind = find(timeBase >= datetime(2026,10,1) & timeBase <= datetime(2026,12,31));
surfQ4Mean = mean(TTsurf.AnomSurf(ind,:),1,'omitnan');
validCount = sum(~isnan(TTsurf.AnomSurf(ind,:)), 1);
surfQ4Cum = sum(TTsurf.AnomSurf(ind,:),1,'omitnan') .* (length(ind)./validCount);

figurePath = [fileparts(strip(figurePath, 'right', filesep)), filesep];
figure(10); clf; set(gcf,'WindowStyle', 'normal','position',[515 700 1394 420])
ax1 = subplot(1,1,1); colororder(ax1,[red; blue; green; purple; gold])
yline(0,'k','linewidth',1.5,'HandleVisibility','off'); hold on
plot(ax1, TTsurf.timeBase,TTsurf.AnomSurf,'linewidth',1.5); 
legend(titleTag,'location','south','box','off','orientation','horizontal')
set(gca,'xlim',plot_period,'ylim',[-5 5],'ytick',-5:1:5,'fontsize',16); box on; grid on;
ylabel('Standard Deviations')
title('Daily OISST Standardized Temperature Anomaly');
set(gcf,'color','white')
switch plotRange
    case 'full'
        tt = fullfile(figurePath,'DailyAnomAllSites_fullTimeRange_oisst.png'); exportgraphics(gcf,tt); 
    case 'clim'
        tt = fullfile(figurePath,'DailyAnomAllSites_oisst.png'); exportgraphics(gcf,tt); 
end

figure(11); clf; set(gcf,'WindowStyle', 'normal','position',[515 700 1394 420])
ind = find(TTsurf.timeBase > datetime(2025,1,1) & TTsurf.timeBase < datetime(2027,1,1)); TTtemp = TTsurf(ind,:);
ax1 = subplot(1,1,1); colororder(ax1,[red; blue; green; purple; gold])
yline(0,'k','linewidth',1.5,'HandleVisibility','off'); hold on
plot(ax1, TTtemp.timeBase,TTtemp.AnomSurf,'linewidth',1.5); 
legend(titleTag,'location','south','box','off','orientation','horizontal')
set(gca,'xlim',[datetime(2025,1,1) datetime(2027,1,1)])
set(gca,'ylim',[-5 5],'ytick',-5:1:5,'fontsize',16); box on; grid on;
ylabel('Standard Deviations')
title('Daily OISST Standardized Temperature Anomaly');
set(gcf,'color','white')
tt = fullfile(figurePath,'DailyAnomAllSites_20252026_oisst.png'); exportgraphics(gcf,tt); 

figure(12); clf; set(gcf,'WindowStyle', 'normal','position',[515 700 1394 420])
ax1 = subplot(1,1,1); colororder(ax1,[red; blue; green; purple; gold])
yline(0,'k','linewidth',1.5,'HandleVisibility','off'); hold(ax1,'on')
h1 = plot(ax1, TTsurfQuarterly.timeBase,TTsurfQuarterly.AnomSurf,'.-','linewidth',1.5,'MarkerSize', 15); 
legend(titleTag,'location','south','box','off','orientation','horizontal')
set(gca,'xlim',plot_period,'ylim',[-3 3],'fontsize',16); box on; grid on;
ylabel('Standard Deviations')
title('Quarterly Mean Surface Standardized Temperature Anomaly');
leftVals  = [surfQ1Mean; surfQ2Mean; surfQ3Mean; surfQ4Mean].';
rightVals = [surfQ1Cum;  surfQ2Cum;  surfQ3Cum;  surfQ4Cum].';
addSideStats(ax1, h1, leftVals, rightVals, {'2026 Mean', '(\sigma)'}, {'2026 Cumul.', '(\sigma·days)'});
set(gcf,'color','white')
switch plotRange
    case 'full'
        tt = fullfile(figurePath,'QuarterlyAnomAllSites_fullTimeRange_oisst.png'); exportgraphics(gcf,tt); 
    case 'clim'
        tt = fullfile(figurePath,'QuarterlyAnomAllSites_oisst.png'); exportgraphics(gcf,tt); 
end

figure(13); clf; set(gcf,'WindowStyle', 'normal','position',[515 700 1394 420])
ax1 = subplot(1,1,1); colororder(ax1,[red; blue; green; purple; gold])
yline(0,'k','linewidth',1.5,'HandleVisibility','off'); hold(ax1,'on')
h1 = plot(ax1, TTsurfAnnual.timeBase,TTsurfAnnual.AnomSurf,'.-','linewidth',1.5,'MarkerSize', 15); 
legend(titleTag,'location','south','box','off','orientation','horizontal')
set(gca,'xlim',plot_period,'ylim',[-3 3],'fontsize',16); box on; grid on;
ylabel('Standard Deviations')
title('Annual Mean OISST Standardized Temperature Anomaly');
addSideStats(ax1, h1, surfMean, surfCum, {'2026 Mean', '(°C)'}, {'2026 Cumul.', '(°C·d)'});
set(gcf,'color','white')
switch plotRange
    case 'full'
        tt = fullfile(figurePath,'AnnualAnomAllSites_fullTimeRange_oisst.png'); exportgraphics(gcf,tt); 
    case 'clim'
        tt = fullfile(figurePath,'AnnualAnomAllSites_oisst.png'); exportgraphics(gcf,tt); 
end

% Save output to compare with surface mooring results
oisst.SST = SST;
oisst.time = timeBase;
oisst.daily = TTsurf;
oisst.quarterly = TTsurfQuarterly;
oisst.annual = TTsurfAnnual;
save(fullfile(outputPath,'oisst_anomalies.mat'),'oisst')

function addSideStats(ax, lineHandles, leftVals, rightVals, leftHeader, rightHeader)
    % Convert tables/timetables to arrays
    if istable(leftVals) || istimetable(leftVals), leftVals = table2array(leftVals); end
    if istable(rightVals) || istimetable(rightVals), rightVals = table2array(rightVals); end

    n = numel(lineHandles);
    % Expanded vertical extent to give multi-line blocks plenty of breathing room
    yPos = linspace(0.8, 0.2, n);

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
