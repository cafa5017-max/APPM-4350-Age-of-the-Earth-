%% Something to work from to develop heat maps


function LaunchHeatExplorer(params)
% LaunchHeatExplorer  Interactive view of conductive cooling of a sphere.
%
% Save as LaunchHeatExplorer.m and run:
%   LaunchHeatExplorer()          % default Kelvin-style parameters
%   LaunchHeatExplorer(params)    % override any field from FillDefaults
%
% Tabs:
%   3D sphere - cutaway sphere coloured by temperature (drag to rotate)
%   Profiles  - temperature vs depth, and surface gradient vs time
%
% To use your own solution, replace TemperatureField and SurfaceGradient
% (marked "PLUG IN YOUR SOLUTION" below). Everything else can stay as is.

if nargin < 1
    params = struct();
end
params = FillDefaults(params);

% ---- Precompute the solution on a depth-time grid -------------------------
model.secondsPerMyr = 1e6 * 365.25 * 24 * 3600;
model.times = logspace(log10(params.tMinMyr), log10(params.tMaxMyr), params.numTimes) ...
    * model.secondsPerMyr;                                    % s (log-spaced)
u = linspace(0, 1, params.numDepths).';
model.depths = (params.R - 1) * u.^3;                         % m, dense near surface
model.T = TemperatureField(params, model.depths, model.times); % numDepths x numTimes
model.G = SurfaceGradient(params, model.times);                % 1 x numTimes (K/m)
model.ageSeconds = FindAge(params, model);

% ---- Window and controls ---------------------------------------------------
fig = figure('Name', 'Heat Diffusion Explorer', ...
    'NumberTitle', 'off', ...
    'Color', 'w', ...
    'MenuBar', 'none', ...
    'ToolBar', 'figure', ...
    'Position', [60, 60, 1300, 820], ...
    'CloseRequestFcn', @(src, ~) CloseExplorer(src));

controlPanel = uipanel('Parent', fig, ...
    'Units', 'normalized', ...
    'Position', [0.02, 0.87, 0.96, 0.11], ...
    'BackgroundColor', 'w', ...
    'BorderType', 'line', ...
    'HighlightColor', [0.82 0.82 0.82]);

infoText = uicontrol(controlPanel, 'Style', 'text', ...
    'String', '', ...
    'Units', 'normalized', ...
    'Position', [0.01, 0.52, 0.98, 0.38], ...
    'BackgroundColor', 'w', ...
    'ForegroundColor', [0.12 0.12 0.12], ...
    'HorizontalAlignment', 'left', ...
    'FontWeight', 'bold', ...
    'FontSize', 11);

playButton = uicontrol(controlPanel, 'Style', 'togglebutton', ...
    'String', 'Play', ...
    'Units', 'normalized', ...
    'Position', [0.01, 0.08, 0.08, 0.38], ...
    'FontWeight', 'bold', ...
    'Callback', @(src, ~) TogglePlay(fig, src));

timeSlider = uicontrol(controlPanel, 'Style', 'slider', ...
    'Units', 'normalized', ...
    'Position', [0.10, 0.12, 0.88, 0.30], ...
    'Min', 1, 'Max', params.numTimes, 'Value', 1, ...
    'SliderStep', [1, 10] / (params.numTimes - 1), ...
    'Callback', @(src, ~) ShowFrame(fig, get(src, 'Value')));
try
    % Live update while the slider is being dragged.
    addlistener(timeSlider, 'ContinuousValueChange', ...
        @(src, ~) ShowFrame(fig, get(src, 'Value')));
catch
end

tabGroup = uitabgroup('Parent', fig, ...
    'Units', 'normalized', ...
    'Position', [0.02, 0.03, 0.96, 0.82]);
tabs.sphere = uitab(tabGroup, 'Title', '3D sphere');
tabs.profiles = uitab(tabGroup, 'Title', 'Profiles');
SetBackgroundIfPossible(tabs.sphere, [1 1 1]);
SetBackgroundIfPossible(tabs.profiles, [1 1 1]);

handles = BuildSphereTab(tabs.sphere, params);
handles = BuildProfilesTab(tabs.profiles, params, model, handles);

app.params = params;
app.model = model;
app.handles = handles;
app.infoText = infoText;
app.timeSlider = timeSlider;
app.playButton = playButton;
app.frame = 1;
app.playTimer = timer('ExecutionMode', 'fixedSpacing', ...
    'Period', params.frameDelay, ...
    'TimerFcn', @(~, ~) AdvanceFrame(fig));
guidata(fig, app);

ShowFrame(fig, 1);

end

% =========================================================================
% PLUG IN YOUR SOLUTION
% =========================================================================
function T = TemperatureField(params, depths, times)
% Temperature excess T(r,t) at each depth (rows) and time (columns).
%
% Placeholder: full sphere, uniform initial excess T0, surface held at 0.
% With u = r*T this is the 1D heat equation, giving the IC response
%   T(r,t) = sum_n c_n * exp(-kappa*lam_n^2*t) * sin(lam_n*r) / r
%   lam_n  = n*pi/R,   c_n = 2*T0*R*(-1)^(n+1)/(n*pi)
%
% For your shell: use lam_n = n*pi/dr, sin(lam_n*(r - r_inner)), your phi
% coefficients, and add the source term to the time factor:
%   q_n*(exp(-a*t) - exp(-kappa*lam_n^2*t)) / (kappa*lam_n^2 - a)

R = params.R;
n = 1:params.numModes;
lam = n * pi / R;                                       % 1 x N
r = R - depths(:);                                      % numDepths x 1
c = 2 * params.T0 * R * (-1).^(n + 1) ./ (n * pi);      % 1 x N

spatial = (sin(r * lam) ./ r) .* c;                     % numDepths x N
temporal = exp(-params.kappa * (lam.').^2 * times(:).'); % N x numTimes  (IC response)
T = spatial * temporal;

end
function G = SurfaceGradient(params, times)
% Magnitude of dT/dr at the surface (K/m) for each time.
% For the placeholder sphere: |dT/dr|(R,t) = (2*T0/R) * sum_n exp(-kappa*lam_n^2*t)

lam = (1:params.numModes).' * pi / params.R;
G = (2 * params.T0 / params.R) * sum(exp(-params.kappa * lam.^2 * times(:).'), 1);
G = reshape(G, size(times));

end
% =========================================================================

function params = FillDefaults(params)
% Default values; any field already in params is kept.

defaults.R = 6.371e6;            % Earth radius (m)
defaults.kappa = 1.2e-6;         % thermal diffusivity (m^2/s), Kelvin's value
defaults.T0 = 7000 - 290;        % initial excess over surface (K), Zahnle et al. 2007
defaults.Gnow = 0.0365;          % present surface gradient (K/m), Kelvin's value
defaults.numModes = 4000;        % series terms (enough for t >= 1 Myr)
defaults.numDepths = 400;
defaults.numTimes = 240;
defaults.tMinMyr = 1;
defaults.tMaxMyr = 1000;
defaults.displayDepthKm = 600;   % outer layer stretched over outer half of 3D radius
defaults.frameDelay = 0.05;      % seconds between frames while playing

names = fieldnames(defaults);
for k = 1:numel(names)
    if ~isfield(params, names{k})
        params.(names{k}) = defaults.(names{k});
    end
end

end
function ageSeconds = FindAge(params, model)
% Time at which the surface gradient falls to today's value.

f = @(logt) SurfaceGradient(params, exp(logt)) - params.Gnow;
lo = log(model.times(1));
hi = log(model.times(end));
if f(lo) * f(hi) > 0
    ageSeconds = NaN;        % today's gradient not reached inside the time range
else
    ageSeconds = exp(fzero(f, [lo, hi]));
end

end
function handles = BuildSphereTab(tab, params)
% Cutaway sphere: outer shell with a 90-degree wedge removed, plus two
% coloured cut faces that show temperature vs depth.

ax = axes('Parent', tab, 'Units', 'normalized', 'Position', [0.05, 0.05, 0.82, 0.88]);
hold(ax, 'on');

% Outer surface (longitudes 90..360 deg), coloured by surface temperature.
[lon, lat] = meshgrid(linspace(pi/2, 2*pi, 120), linspace(-pi/2, pi/2, 60));
xs = cos(lat) .* cos(lon);
ys = cos(lat) .* sin(lon);
zs = sin(lat);
handles.outer = surf(ax, xs, ys, zs, zeros(size(xs)), ...
    'EdgeColor', 'none', 'FaceColor', 'interp', 'FaceAlpha', 0.35);

% Two cut faces (half-disks in the x-z and y-z planes).
rho = linspace(0, 1, 160).';
theta = linspace(0, pi, 90);
handles.faceDepths = DisplayRadiusToDepth(rho, params);
for k = 1:2
    phi0 = (k - 1) * pi / 2;
    X = rho * sin(theta) * cos(phi0);
    Y = rho * sin(theta) * sin(phi0);
    Z = rho * ones(size(theta)) .* cos(theta);
    handles.faces(k) = surf(ax, X, Y, Z, zeros(size(X)), ...
        'EdgeColor', 'none', 'FaceColor', 'interp');
    % Dashed line where the radial stretch changes.
    plot3(ax, 0.5 * sin(theta) * cos(phi0), 0.5 * sin(theta) * sin(phi0), ...
        0.5 * cos(theta), 'c--', 'LineWidth', 1.0);
end
hold(ax, 'off');

axis(ax, 'equal');
axis(ax, 'off');
view(ax, 135, 22);
colormap(ax, hot(256));
caxis(ax, [0, params.T0]);
cb = colorbar(ax);
set(cb, 'Color', [0.15 0.15 0.15]);
ylabel(cb, 'Temperature excess (K)');
rotate3d(ax, 'on');

handles.axSphere = ax;
handles.sphereTitle = title(ax, '', 'Color', [0.15 0.15 0.15]);

end
function depths = DisplayRadiusToDepth(rho, params)
% Map display radius (0..1) to real depth (m).
% Outer half of the display (rho 0.5..1) = top displayDepthKm of the Earth;
% inner half = everything deeper. Without this stretch the cooled layer
% (~100-300 km) would be a hairline on a 6371 km sphere.

d = params.displayDepthKm * 1e3;
depths = zeros(size(rho));
outer = rho >= 0.5;
depths(outer) = (1 - rho(outer)) * 2 * d;
depths(~outer) = params.R - (rho(~outer) / 0.5) * (params.R - d);

end
function handles = BuildProfilesTab(tab, params, model, handles)
% Temperature vs depth (left) and surface gradient vs time (right).

axProfile = axes('Parent', tab, 'Units', 'normalized', 'Position', [0.07, 0.12, 0.38, 0.78]);
handles.profileLine = plot(axProfile, nan, nan, 'LineWidth', 1.6);
hold(axProfile, 'on');
handles.halfSpaceLine = plot(axProfile, nan, nan, '--', 'LineWidth', 1.1);
hold(axProfile, 'off');
set(axProfile, 'YDir', 'reverse');
xlim(axProfile, [0, 1.05 * params.T0]);
ylim(axProfile, [0, params.displayDepthKm]);
xlabel(axProfile, 'Temperature excess (K)');
ylabel(axProfile, 'Depth (km)');
title(axProfile, 'Temperature vs depth');
legend(axProfile, {'Sphere (series)', 'Half-space (erf)'}, 'Location', 'southwest');
StyleAxes(axProfile);

axGradient = axes('Parent', tab, 'Units', 'normalized', 'Position', [0.56, 0.12, 0.40, 0.78]);
tMyr = model.times / model.secondsPerMyr;
loglog(axGradient, tMyr, model.G * 1e3, 'LineWidth', 1.6);
hold(axGradient, 'on');
loglog(axGradient, tMyr([1, end]), params.Gnow * 1e3 * [1, 1], 'r--', 'LineWidth', 1.1);
yl = ylim(axGradient);
if ~isnan(model.ageSeconds)
    ageMyr = model.ageSeconds / model.secondsPerMyr;
    loglog(axGradient, ageMyr * [1, 1], yl, 'k:', 'LineWidth', 1.2);
    text(axGradient, ageMyr * 1.08, yl(2) / 1.6, sprintf('age %.0f Myr', ageMyr), ...
        'Color', [0.15 0.15 0.15], 'FontWeight', 'bold');
end
handles.gradientMarker = plot(axGradient, tMyr(1), model.G(1) * 1e3, 'o', ...
    'MarkerEdgeColor', [0.10 0.10 0.10], ...
    'MarkerFaceColor', [1.00 0.85 0.15], ...
    'MarkerSize', 8);
hold(axGradient, 'off');
ylim(axGradient, yl);
xlabel(axGradient, 'Time since impact (Myr)');
ylabel(axGradient, 'Surface gradient (K/km)');
title(axGradient, 'Surface gradient vs time (red: today)');
StyleAxes(axGradient);

end
function ShowFrame(fig, k)
% Redraw everything for time index k (only data is updated, not objects).

if ~ishandle(fig)
    return;
end
app = guidata(fig);
model = app.model;
params = app.params;
h = app.handles;

k = min(max(round(k), 1), numel(model.times));
app.frame = k;
guidata(fig, app);

t = model.times(k);
tMyr = t / model.secondsPerMyr;
Tk = model.T(:, k);

% 3D cut faces
Tface = interp1(model.depths, Tk, h.faceDepths, 'linear', 'extrap');
for j = 1:2
    set(h.faces(j), 'CData', repmat(Tface, 1, size(get(h.faces(j), 'ZData'), 2)));
end
set(h.sphereTitle, 'String', sprintf(['t = %.1f Myr after impact  ', ...
    '(outer %d km stretched over the outer half of the radius, dashed line)'], ...
    tMyr, round(params.displayDepthKm)));

% Profiles
set(h.profileLine, 'XData', Tk, 'YData', model.depths / 1e3);
set(h.halfSpaceLine, 'XData', params.T0 * erf(model.depths / (2 * sqrt(params.kappa * t))), ...
    'YData', model.depths / 1e3);
set(h.gradientMarker, 'XData', tMyr, 'YData', model.G(k) * 1e3);

% Controls
set(app.timeSlider, 'Value', k);
if isnan(model.ageSeconds)
    ageText = 'not reached in time range';
else
    ageText = sprintf('%.0f Myr', model.ageSeconds / model.secondsPerMyr);
end
set(app.infoText, 'String', sprintf(['t = %.1f Myr | surface gradient %.1f K/km ', ...
    '(today %.1f) | model age %s | T0 = %.0f K | kappa = %.2g m^2/s'], ...
    tMyr, model.G(k) * 1e3, params.Gnow * 1e3, ageText, params.T0, params.kappa));

drawnow limitrate;

end
function TogglePlay(fig, button)
% Start or stop the animation timer.

app = guidata(fig);
if get(button, 'Value')
    set(button, 'String', 'Pause');
    if app.frame >= numel(app.model.times)
        ShowFrame(fig, 1);
    end
    start(app.playTimer);
else
    set(button, 'String', 'Play');
    stop(app.playTimer);
end

end
function AdvanceFrame(fig)
% Timer callback: step forward one frame, stop at the end.

if ~ishandle(fig)
    return;
end
app = guidata(fig);
if app.frame >= numel(app.model.times)
    stop(app.playTimer);
    set(app.playButton, 'Value', 0, 'String', 'Play');
    return;
end
ShowFrame(fig, app.frame + 1);

end
function CloseExplorer(fig)
% Stop and delete the timer before closing so it doesn't keep running.

app = guidata(fig);
if isstruct(app) && isfield(app, 'playTimer') && isvalid(app.playTimer)
    stop(app.playTimer);
    delete(app.playTimer);
end
delete(fig);

end
function StyleAxes(ax)
% Readable text on a white figure, even with a dark MATLAB theme.

textColor = [0.15 0.15 0.15];
set(ax, 'Color', [1 1 1], 'XColor', textColor, 'YColor', textColor, 'LineWidth', 1.0);
set(get(ax, 'Title'), 'Color', textColor, 'FontWeight', 'bold');
set(get(ax, 'XLabel'), 'Color', textColor);
set(get(ax, 'YLabel'), 'Color', textColor);
grid(ax, 'on');

end
function SetBackgroundIfPossible(handleObject, colorValue)
% Some graphics objects support BackgroundColor and some do not.

try
    set(handleObject, 'BackgroundColor', colorValue);
catch
end

end