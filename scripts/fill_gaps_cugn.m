function [time_daily, temp_daily, gliderFilled, gliderN, diagnostics] = ...
    fill_gaps_cugn(mooringLat, mooringLon, time_bot, temp_bot, ncfile, ...
    maxDistKm, maxTimeHours, varargin)
%FILL_GAPS_CUGN Match QC'd, depth-binned glider profiles to mooring days.
% [t,T,filled,N,D] = fill_gaps_cugn(lat,lon,time,temp,file,radiusKm,halfWindowHours)
% requires explicit spatial and temporal limits; neither is inferred from
% glider speed. Each profile must meet BOTH limits (inclusive). Time offsets
% are relative to noon UTC of each target day, not its midnight label.
%
% Name-value options:
%   TargetDepthM - Exact positive-down bin center in meters (default 70).
%   MinProfiles  - Minimum qualifying profiles for an estimate (default 1).
%   Verbose      - Print fill counts and filled dates (default true).
%
% Input times must be datetime. Unzoned mooring times are interpreted as UTC;
% zoned times are converted to UTC BEFORE computing daily means. Missing
% mooring daily means alone are filled. Already-QC'd glider temperatures are
% used without additional QC filtering, vertical interpolation, extrapolation,
% speed corrections, or bias adjustment.
%
% Each estimate is an equal-weight mean of qualifying finite profiles. N
% counts all qualifying profiles, even below MinProfiles or on observed days.
% D is a daily timetable containing original/estimated temperature, distances,
% signed/absolute time offsets, sample temperature SD, temporal span, and source
% profile indices. Diagnostics describe ALL matches, not just filled days.
% Spread is NOT an uncertainty interval; nearby profiles are correlated.
% A profile can contribute to multiple days when search windows overlap.
%
% File variables: time, lat, lon (one value per profile), depth (bin centers),
% temperature (profile x depth or depth x profile). CF time units must be
% seconds/minutes/hours/days since an ISO date/time in UTC, with a Gregorian
% calendar. Missing the requested depth bin is an error, not a nearest-bin
% substitution. Compare candidate limits using evaluate_cugn_search first.

validateattributes(mooringLat, {'numeric'}, ...
    {'real','finite','scalar','>=',-90,'<=',90}, mfilename, 'mooringLat');
validateattributes(mooringLon, {'numeric'}, ...
    {'real','finite','scalar','>=',-180,'<=',180}, mfilename, 'mooringLon');
validateattributes(maxDistKm, {'numeric'}, ...
    {'real','finite','scalar','positive'}, mfilename, 'maxDistKm');
validateattributes(maxTimeHours, {'numeric'}, ...
    {'real','finite','scalar','nonnegative'}, mfilename, 'maxTimeHours');
p = inputParser;
addParameter(p, 'TargetDepthM', 70, @(x) isnumeric(x) && isreal(x) && ...
    isscalar(x) && isfinite(x) && x >= 0);
addParameter(p, 'MinProfiles', 1, @(x) isnumeric(x) && isscalar(x) && ...
    isreal(x) && isfinite(x) && x >= 1 && x == fix(x));
addParameter(p, 'Verbose', true, @(x) islogical(x) && isscalar(x));
parse(p, varargin{:});

if ~isdatetime(time_bot) || isempty(time_bot) || ~isvector(time_bot) || ...
        any(isnat(time_bot(:)))
    error('fill_gaps_cugn:InvalidTime', ...
        'time_bot must be a nonempty datetime vector without NaT.');
end
validateattributes(temp_bot, {'numeric'}, {'real','vector'}, mfilename, 'temp_bot');
time_bot = time_bot(:);
temp_bot = double(temp_bot(:));
if numel(time_bot) ~= numel(temp_bot) || any(isinf(temp_bot))
    error('fill_gaps_cugn:InvalidTemperature', ...
        'Temperature must match time in length and contain finite values or NaN.');
end
time_bot.TimeZone = 'UTC';
mooringTT = sortrows(timetable(time_bot, temp_bot, ...
    'VariableNames', {'Temperature'}));
mooringDaily = retime(mooringTT, 'daily', 'mean');
time_daily = mooringDaily.Properties.RowTimes;
original = mooringDaily.Temperature;
targetTime = time_daily + hours(12);

depth = double(ncread(ncfile, 'depth'));
depthInfo = ncinfo(ncfile, 'depth');
if ~isvector(depth) || numel(depthInfo.Dimensions) ~= 1
    error('fill_gaps_cugn:DepthShape', 'depth must be a vector of bin centers.');
end
depthIndex = find(abs(depth(:) - p.Results.TargetDepthM) < 1e-6);
if numel(depthIndex) ~= 1
    error('fill_gaps_cugn:MissingDepth', ...
        'Expected exactly one depth bin centered at %g m.', p.Results.TargetDepthM);
end
timeInfo = ncinfo(ncfile, 'time');
if numel(timeInfo.Dimensions) ~= 1
    error('fill_gaps_cugn:TimeShape', 'time must have one profile dimension.');
end
tempInfo = ncinfo(ncfile, 'temperature');
dimNames = {tempInfo.Dimensions.Name};
depthDim = find(strcmp(dimNames, depthInfo.Dimensions.Name));
profileDim = find(strcmp(dimNames, timeInfo.Dimensions.Name));
if numel(dimNames) ~= 2 || numel(depthDim) ~= 1 || ...
        numel(profileDim) ~= 1 || depthDim == profileDim
    error('fill_gaps_cugn:TemperatureShape', ...
        'temperature must have the time/profile and depth dimensions.');
end
start = ones(1, 2);
count = tempInfo.Size;
start(depthDim) = depthIndex;
count(depthDim) = 1;
temperature = double(ncread(ncfile, 'temperature', start, count));
temperature = temperature(:);
lat = double(ncread(ncfile, 'lat'));
lon = double(ncread(ncfile, 'lon'));
rawTime = double(ncread(ncfile, 'time'));
lat = lat(:);
lon = lon(:);
rawTime = rawTime(:);
if any([numel(lat), numel(lon), numel(temperature)] ~= numel(rawTime))
    error('fill_gaps_cugn:ProfileShape', ...
        'lat, lon, time, and selected temperature must have equal lengths.');
end
gliderTime = decodeTime(ncfile, timeInfo, rawTime);
a = sin(deg2rad(lat - mooringLat) / 2).^2 + ...
    cosd(mooringLat) .* cosd(lat) .* sin(deg2rad(lon - mooringLon) / 2).^2;
distance = 2 * 6371 * asin(sqrt(min(1, max(0, a))));
valid = isfinite(temperature) & isfinite(rawTime) & ~isnat(gliderTime) & ...
    isfinite(lat) & abs(lat) <= 90 & isfinite(lon) & ...
    lon >= -180 & lon <= 360 & distance <= maxDistKm;
sourceIndices = find(valid);
gliderTime = gliderTime(valid);
temperature = temperature(valid);
distance = distance(valid);

n = numel(time_daily);
estimate = nan(n, 1);
gliderN = zeros(n, 1);
minDistance = nan(n, 1);
meanDistance = nan(n, 1);
maxDistance = nan(n, 1);
meanOffset = nan(n, 1);
meanAbsOffset = nan(n, 1);
maxAbsOffset = nan(n, 1);
temperatureSD = nan(n, 1);
spanHours = nan(n, 1);
profileIndices = cell(n, 1);
for k = 1:n
    offsets = hours(gliderTime - targetTime(k));
    match = abs(offsets) <= maxTimeHours;
    gliderN(k) = nnz(match);
    profileIndices{k} = sourceIndices(match);
    if ~any(match)
        continue
    end
    values = temperature(match);
    d = distance(match);
    dt = offsets(match);
    minDistance(k) = min(d);
    meanDistance(k) = mean(d);
    maxDistance(k) = max(d);
    meanOffset(k) = mean(dt);
    meanAbsOffset(k) = mean(abs(dt));
    maxAbsOffset(k) = max(abs(dt));
    spanHours(k) = max(dt) - min(dt);
    if numel(values) > 1
        temperatureSD(k) = std(values);
    end
    if gliderN(k) >= p.Results.MinProfiles
        estimate(k) = mean(values);
    end
end
temp_daily = original;
gliderFilled = isnan(original) & isfinite(estimate);
temp_daily(gliderFilled) = estimate(gliderFilled);
diagnostics = timetable(time_daily, original, estimate, gliderN, ...
    minDistance, meanDistance, maxDistance, meanOffset, meanAbsOffset, ...
    maxAbsOffset, temperatureSD, spanHours, profileIndices, ...
    'VariableNames', {'OriginalTemperature','GliderTemperature','NProfiles', ...
    'MinDistanceKm','MeanDistanceKm','MaxDistanceKm','MeanOffsetHours', ...
    'MeanAbsOffsetHours','MaxAbsOffsetHours','TemperatureSD', ...
    'SpanHours','ProfileIndices'});
diagnostics.Properties.UserData = struct('TargetDepthM', p.Results.TargetDepthM, ...
    'MaxDistKm', maxDistKm, 'MaxTimeHours', maxTimeHours, ...
    'MinProfiles', p.Results.MinProfiles, 'TimeReference', 'noon UTC');
if ~any(isfinite(estimate))
    warning('fill_gaps_cugn:NoMatches', ...
        'No daily estimates meet the distance, time, depth, and profile-count criteria.');
end
if p.Results.Verbose
    fprintf('CUGN (%g m, <= %g km, +/- %g h from noon UTC): %d of %d missing days filled.\n', ...
        p.Results.TargetDepthM, maxDistKm, maxTimeHours, ...
        nnz(gliderFilled), nnz(isnan(original)));
    for k = find(gliderFilled)'
        fprintf('  %s  (T = %.2f deg C, mean dist: %.1f km, n = %d)\n', ...
            char(time_daily(k), 'yyyy-MM-dd'), estimate(k), ...
            meanDistance(k), gliderN(k));
    end
end
end

function time = decodeTime(ncfile, info, values)
names = {info.Attributes.Name};
if any(strcmp(names, 'calendar'))
    calendar = string(ncreadatt(ncfile, 'time', 'calendar'));
    if ~any(strcmpi(calendar, {'standard','gregorian','proleptic_gregorian'}))
        error('fill_gaps_cugn:Calendar', 'Unsupported time calendar: %s.', calendar);
    end
end
units = char(ncreadatt(ncfile, 'time', 'units'));
parts = regexpi(strtrim(units), ...
    '^(seconds?|minutes?|hours?|days?) since (.+)$', 'tokens', 'once');
if isempty(parts)
    error('fill_gaps_cugn:TimeUnits', 'Unsupported CF time units: %s.', units);
end
epochText = strtrim(parts{2});
epochText = regexprep(epochText, '(Z| UTC|[+]00:00)$', '');
epochText = strrep(epochText, 'T', ' ');
if ~isempty(regexp(epochText, '^\d{4}-\d{2}-\d{2}$', 'once'))
    epochText = [epochText ' 00:00:00'];
end
if isempty(regexp(epochText, ...
        '^\d{4}-\d{2}-\d{2} \d{2}:\d{2}:\d{2}(\.\d+)?$', 'once'))
    error('fill_gaps_cugn:TimeEpoch', ...
        'Expected an ISO UTC time origin; received %s.', parts{2});
end
epoch = datetime(epochText, 'InputFormat', 'yyyy-MM-dd HH:mm:ss', 'TimeZone', 'UTC');
switch lower(parts{1})
    case {'second','seconds'}
        scale = 1;
    case {'minute','minutes'}
        scale = 60;
    case {'hour','hours'}
        scale = 3600;
    case {'day','days'}
        scale = 86400;
end
values(~isfinite(values)) = NaN;
time = epoch + seconds(values * scale);
end
