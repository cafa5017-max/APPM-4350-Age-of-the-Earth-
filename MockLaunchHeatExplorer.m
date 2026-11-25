function LaunchHeatExplorer(params)
% LaunchHeatExplorer  Animated story of Earth's cooling after the Moon-forming impact.
%
% Save as LaunchHeatExplorer.m and run:
%   LaunchHeatExplorer()          % default Kelvin-style parameters
%   LaunchHeatExplorer(params)    % override any field from FillDefaults
%
% The animation has three acts:
%   1. Before the impact (t = -5 .. 0 Myr): a rocky, cratered proto-Earth with
%      a cold surface and a warm interior (~4000 K core), impactor
%      approaching (illustrative only; the cooling model starts at t = 0).
%   2. The impact (t = 0): explosion, debris; the mantle melts to T0 and
%      the core is heated even more (~500 K hotter than the mantle).
%   3. Cooling (t > 0): magma ocean -> young ocean-covered (Hadean) Earth.
%      Runs until today's surface gradient is reached (the model age). If
%      that happens before the target age (4500 Myr) the model does NOT
%      attain it; otherwise cooling runs on to the full target age.
%   4. Earth today (4.5 Gyr): the planet changes into present-day Earth and
%      the interior into an approximate present-day temperature profile,
%      with the verdict on whether the model attains 4.5 Gyr.
%
% Tabs:
%   3D sphere - Earth-like cutaway in space, coloured by temperature inside
%   Profiles  - temperature vs depth, and surface gradient vs time
%
% To use your own solution, replace TemperatureField and SurfaceGradient
% (marked "PLUG IN YOUR SOLUTION" below). Everything else can stay as is.

if nargin < 1
    params = struct();
end
params = FillDefaults(params);
params.cn = SeriesCoefficients(params);     % for the two-layer initial condition

% ---- Build the frame timeline and precompute temperatures -----------------
model.secondsPerMyr = 1e6 * 365.25 * 24 * 3600;
spm = model.secondsPerMyr;
u = linspace(0, 1, params.numDepths).';
model.depths = (params.R - 1) * u.^3;                  % m, dense near surface
model.status = AssessAge(params, spm);

nPre = params.numPreFrames;
nImp = params.numImpactFrames;
nCool = params.numCoolFrames;
nToday = params.numTodayFrames;

preT = linspace(-params.preImpactMyr, 0, nPre + 1);
preT(end) = [];                                        % 0 belongs to the impact
impP = linspace(0, 1, nImp);                           % explosion progress
coolT = logspace(log10(params.tMinMyr), log10(model.status.endMyr), nCool);
todayQ = linspace(0, 1, nToday);                       % morph progress
todayT = exp((1 - todayQ) * log(model.status.endMyr) + todayQ * log(params.targetAgeMyr));

model.tMyr = [preT, zeros(1, nImp), coolT, todayT];
model.phase = [ones(1, nPre), 2 * ones(1, nImp), 3 * ones(1, nCool), 4 * ones(1, nToday)];
model.progress = [zeros(1, nPre), impP, ones(1, nCool), todayQ];
model.lastCoolFrame = nPre + nImp + nCool;

Tpre = PreImpactField(params, model.depths);
Tinit = InitialField(params, model.depths);
Tcool = TemperatureField(params, model.depths, coolT * spm);
Ttoday = TodayField(params, model.depths);
model.T = [repmat(Tpre, 1, nPre), ...                          % proto-Earth
           Tpre + (Tinit - Tpre) * min(1, impP / 0.5), ...     % heats up in the blast
           Tcool, ...                                          % model cooling
           Tcool(:, end) + (Ttoday - Tcool(:, end)) * todayQ]; % -> real Earth today
model.G = [nan(1, nPre + nImp), SurfaceGradient(params, coolT * spm), nan(1, nToday)];
numFrames = numel(model.tMyr);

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
    'Min', 1, 'Max', numFrames, 'Value', 1, ...
    'SliderStep', [1, 10] / (numFrames - 1), ...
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
SetBackgroundIfPossible(tabs.sphere, [0 0 0]);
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
% Temperature excess T(r,t) at each depth (rows) and time (columns), t > 0.
%
% Placeholder: full sphere, surface held at 0. Initial condition has two
% layers: mantle at T0, core (r < coreRadius) at TcoreExcess. With u = r*T
% this is the 1D heat equation, giving the IC response
%   T(r,t) = sum_n c_n * exp(-kappa*lam_n^2*t) * sin(lam_n*r) / r
%   lam_n  = n*pi/R,   c_n from SeriesCoefficients
% (Simplification: the core uses the same diffusivity as the mantle.)
%
% For your shell: use lam_n = n*pi/dr, sin(lam_n*(r - r_inner)), your phi
% coefficients, and add the source term to the time factor:
%   q_n*(exp(-a*t) - exp(-kappa*lam_n^2*t)) / (kappa*lam_n^2 - a)

R = params.R;
n = 1:params.numModes;
lam = n * pi / R;                                       % 1 x N
r = R - depths(:);                                      % numDepths x 1
c = params.cn;                                          % 1 x N

spatial = (sin(r * lam) ./ r) .* c;                     % numDepths x N
temporal = exp(-params.kappa * (lam.').^2 * times(:).'); % N x numTimes  (IC response)
T = spatial * temporal;

end
function G = SurfaceGradient(params, times)
% Magnitude of dT/dr at the surface (K/m) for each time.
%   dT/dr(R,t) = (1/R) * sum_n c_n * lam_n * (-1)^n * exp(-kappa*lam_n^2*t)

n = (1:params.numModes).';
lam = n * pi / params.R;
weights = params.cn(:) .* lam .* (-1).^n;
G = -(1 / params.R) * sum(weights .* exp(-params.kappa * lam.^2 * times(:).'), 1);
G = reshape(G, size(times));

end
function c = SeriesCoefficients(params)
% c_n = (2/R) * int_0^R r*T_init(r)*sin(lam_n*r) dr for the two-layer
% initial condition (core at TcoreExcess, mantle at T0), done exactly:
%   int r*sin(lam*r) dr = sin(lam*r)/lam^2 - r*cos(lam*r)/lam

R = params.R;
rc = params.coreRadius;
lam = (1:params.numModes) * pi / R;
F = @(r) sin(lam * r) ./ lam.^2 - r * cos(lam * r) ./ lam;
c = (2 / R) * (params.TcoreExcess * (F(rc) - F(0)) + params.T0 * (F(R) - F(rc)));

end
function T = InitialField(params, depths)
% State at t = 0 (just after the impact): mantle at T0, core hotter.

r = params.R - depths(:);
T = params.T0 * ones(numel(depths), 1);
T(r < params.coreRadius) = params.TcoreExcess;
T(depths == 0) = 0;          % surface held at 0 excess

end
function T = TodayField(params, depths)
% Approximate present-day geotherm (absolute K), returned as excess over
% the surface. Anchors: ~1646 K at 50 km, ~1839 K at 410 km, ~1994 K at
% 660 km, ~2587 K at 2800 km, ~4000 K at the core-mantle boundary
% (estimates span ~3300-4300 K), ~5500 K at the inner-core boundary
% (estimates ~5400-5700 K). Illustrative, not part of the model.

depthKm = [0, 50, 410, 660, 2800, 2886, 5151, 6371];
Tabs    = [288, 1646, 1839, 1994, 2587, 4000, 5500, 5600];
T = interp1(depthKm * 1e3, Tabs, depths(:), 'linear', 'extrap') - 290;
T = max(T, 0);

end
function T = PreImpactField(params, depths)
% Proto-Earth before the impact (illustrative): cold surface, warming
% with depth to ~4000 K at the core-mantle boundary, core at that value.

dCMB = params.R - params.coreRadius;
frac = min(depths(:) / dCMB, 1);
T = params.preSurfaceExcess + frac * (params.preCMBExcess - params.preSurfaceExcess);

end
% =========================================================================

function params = FillDefaults(params)
% Default values; any field already in params is kept.

defaults.R = 6.371e6;            % Earth radius (m)
defaults.kappa = 1.2e-6;         % thermal diffusivity (m^2/s), Kelvin's value
defaults.T0 = 7000 - 290;        % initial excess over surface (K), Zahnle et al. 2007
defaults.coreRadius = 3.485e6;   % m
defaults.TcoreExcess = 7500 - 290;   % core after impact: ~500 K above mantle (Zhou et al.)
defaults.preSurfaceExcess = 0;       % proto-Earth surface (cold)
defaults.preCMBExcess = 4000 - 290;  % proto-Earth core-mantle boundary (~4000 K)
defaults.Gnow = 0.0365;          % present surface gradient (K/m), Kelvin's value
defaults.targetAgeMyr = 4500;    % Earth's age since the Moon-forming impact (Myr)
defaults.numModes = 4000;        % series terms (accurate for t >= ~0.1 Myr)
defaults.numDepths = 400;
defaults.tMinMyr = 0.1;          % first cooling frame
defaults.tMaxMyr = 6000;         % search limit for the model age
defaults.preImpactMyr = 5;       % clock starts at -5 Myr
defaults.numPreFrames = 40;      % approach
defaults.numImpactFrames = 45;   % explosion (all at t = 0)
defaults.numCoolFrames = 220;    % cooling
defaults.numTodayFrames = 45;    % change into Earth today
defaults.moltenFullMyr = 2;      % surface fully molten until ~2 Myr (Zahnle et al.)
defaults.moltenEndMyr = 20;      % solid, ocean-covered young Earth by here
defaults.impactDir = [1, -0.45, 0.35];  % direction the impactor comes from
defaults.impactorRadius = 0.5;   % ~Mars-sized, relative to Earth
defaults.impactorStartDist = 2.6;
defaults.displayDepthKm = 600;   % outer layer stretched over outer half of 3D radius
defaults.frameDelay = 0.05;      % seconds between frames while playing

names = fieldnames(defaults);
for k = 1:numel(names)
    if ~isfield(params, names{k})
        params.(names{k}) = defaults.(names{k});
    end
end

end
function status = AssessAge(params, spm)
% Find the model age (when the surface gradient falls to today's value),
% decide whether it attains the target age, and choose where the
% animation ends.

target = params.targetAgeMyr;
tSearch = max(params.tMaxMyr, target);
f = @(logt) SurfaceGradient(params, exp(logt)) - params.Gnow;
lo = log(params.tMinMyr * spm);
hi = log(tSearch * spm);
fLo = f(lo);
fHi = f(hi);

status.ageMyr = NaN;
if fLo < 0
    status.reached = false;
    status.ageText = sprintf('< %s Myr', FormatMyr(params.tMinMyr));
    status.endMyr = 10 * params.tMinMyr;
elseif fHi > 0
    status.reached = true;
    status.ageText = sprintf('> %.0f Myr', tSearch);
    status.endMyr = target;
else
    status.ageMyr = exp(fzero(f, [lo, hi])) / spm;
    status.reached = status.ageMyr >= target;
    status.ageText = sprintf('%.0f Myr', status.ageMyr);
    if status.reached
        status.endMyr = target;           % run on to the full age
    else
        status.endMyr = status.ageMyr;    % stop when today's gradient is reached
    end
end
status.endMyr = max(status.endMyr, 2 * params.tMinMyr);

targetGyr = target / 1000;
if status.reached
    status.color = [0.12 0.55 0.25];
    status.message = sprintf(['THE MODEL ATTAINS %.1f Gyr: today''s surface gradient ', ...
        'is not reached until %s, so cooling runs to the full %.1f Gyr.'], ...
        targetGyr, status.ageText, targetGyr);
    status.endNote = sprintf('%.1f Gyr: the model ATTAINS Earth''s age', targetGyr);
else
    if isnan(status.ageMyr)
        share = '';
    else
        share = sprintf(' (%.1f%% of %.1f Gyr)', 100 * status.ageMyr / target, targetGyr);
    end
    status.color = [0.78 0.12 0.12];
    status.message = sprintf(['THE MODEL DOES NOT ATTAIN %.1f Gyr: today''s surface ', ...
        'gradient is reached after only %s%s. It cannot depict the rest of ', ...
        'Earth''s history.'], targetGyr, status.ageText, share);
    status.endNote = sprintf(['Today''s gradient reached at %s: the model does NOT ', ...
        'attain %.1f Gyr'], status.ageText, targetGyr);
end

end
function label = FormatMyr(tMyr)
% Compact time label.

a = abs(tMyr);
if a < 10
    label = sprintf('%.2f', tMyr);
elseif a < 100
    label = sprintf('%.1f', tMyr);
else
    label = sprintf('%.0f', tMyr);
end

end
function cmap = CoolToHotMap(n)
% "Glowing rock" temperature scale: grey (cool rock) -> dull red ->
% orange -> yellow -> white-hot. Hotter is always brighter, like
% incandescent material. No blue (would look like water) and no black
% (would vanish into the space background).

if nargin < 1
    n = 256;
end
anchors = [0.34 0.32 0.32;    % coolest: grey rock
           0.50 0.16 0.12;    % dull red
           0.82 0.22 0.06;    % red
           0.97 0.52 0.10;    % orange
           1.00 0.84 0.32;    % yellow
           1.00 0.98 0.86];   % hottest: white-hot
x = linspace(0, 1, size(anchors, 1));
xi = linspace(0, 1, n);
cmap = [interp1(x, anchors(:, 1), xi).', ...
        interp1(x, anchors(:, 2), xi).', ...
        interp1(x, anchors(:, 3), xi).'];

end
function m = MoltenFraction(params, phase, tMyr, p)
% 0 = present-day Earth look, 1 = fully molten surface.

switch phase
    case 1
        m = 0;
    case 2
        m = min(1, p / 0.4);
    otherwise
        if tMyr <= params.moltenFullMyr
            m = 1;
        elseif tMyr >= params.moltenEndMyr
            m = 0;
        else
            m = (log(params.moltenEndMyr) - log(tMyr)) / ...
                (log(params.moltenEndMyr) - log(params.moltenFullMyr));
        end
end

end
function handles = BuildSphereTab(tab, params)
% Earth-like cutaway in space: star field, atmosphere glow, textured
% surface with a 90-degree wedge removed, two cut faces coloured by
% temperature, plus the impactor, flash and debris used in acts 1-2.

% ---- Star field (2D axes behind the globe) ----
axStars = axes('Parent', tab, 'Units', 'normalized', 'Position', [0, 0, 1, 1], ...
    'Color', [0.00 0.00 0.03], 'XLim', [0, 1], 'YLim', [0, 1], ...
    'XTick', [], 'YTick', [], 'XColor', 'none', 'YColor', 'none', 'HitTest', 'off');
hold(axStars, 'on');
stream = RandStream('mt19937ar', 'Seed', 7);         % same stars every time
numStars = 400;
brightness = 0.45 + 0.55 * rand(stream, numStars, 1);
scatter(axStars, rand(stream, numStars, 1), rand(stream, numStars, 1), ...
    1 + 8 * rand(stream, numStars, 1).^4, brightness * [1 1 1], 'filled', 'HitTest', 'off');
hold(axStars, 'off');

% ---- Globe axes (on top, transparent) ----
ax = axes('Parent', tab, 'Units', 'normalized', 'Position', [0.05, 0.10, 0.80, 0.84], ...
    'Color', 'none');
hold(ax, 'on');

% Earth surface (longitudes 90..360 deg) with a topography-based texture.
[lonDeg, latDeg, rgb, elevKeep] = EarthTexture();
handles.earthRGB = rgb;
handles.magmaRGB = MagmaTexture(elevKeep);
handles.protoRGB = ProtoEarthTexture(lonDeg, latDeg, elevKeep);
handles.hadeanRGB = HadeanTexture(elevKeep);
[LON, LAT] = meshgrid(lonDeg, latDeg);
xs = cosd(LAT) .* cosd(LON);
ys = cosd(LAT) .* sind(LON);
zs = sind(LAT);
handles.outer = surf(ax, xs, ys, zs, handles.protoRGB, ...
    'EdgeColor', 'none', 'FaceColor', 'interp', ...
    'FaceLighting', 'gouraud', 'AmbientStrength', 0.45, ...
    'DiffuseStrength', 0.75, 'SpecularStrength', 0.15);

% Atmosphere: a few thin, transparent shells for a soft glow.
[lonA, latA] = meshgrid(linspace(90, 360, 90), linspace(-90, 90, 45));
glowRadii = [1.012, 1.025, 1.045, 1.07];
handles.glowAlpha = [0.18, 0.11, 0.06, 0.03];
for k = 1:numel(glowRadii)
    s = glowRadii(k);
    handles.glow(k) = surf(ax, s * cosd(latA) .* cosd(lonA), ...
        s * cosd(latA) .* sind(lonA), s * sind(latA), ...
        'EdgeColor', 'none', 'FaceColor', [0.35 0.62 1.00], ...
        'FaceAlpha', handles.glowAlpha(k), 'FaceLighting', 'none', 'HitTest', 'off');
end

% Two cut faces (half-disks in the x-z and y-z planes), coloured by temperature.
rho = linspace(0, 1, 160).';
theta = linspace(0, pi, 90);
handles.faceDepths = DisplayRadiusToDepth(rho, params);
for k = 1:2
    phi0 = (k - 1) * pi / 2;
    X = rho * sin(theta) * cos(phi0);
    Y = rho * sin(theta) * sin(phi0);
    Z = rho * cos(theta);
    handles.faces(k) = surf(ax, X, Y, Z, zeros(size(X)), ...
        'EdgeColor', 'none', 'FaceColor', 'interp', 'FaceLighting', 'none');
    % Dashed line where the radial stretch changes.
    plot3(ax, 0.5 * sin(theta) * cos(phi0), 0.5 * sin(theta) * sin(phi0), ...
        0.5 * cos(theta), '--', 'Color', [0.12 0.12 0.12], 'LineWidth', 1.0);
end

% Core: a solid, shaded sphere sitting in the cutaway, coloured by the
% mean core temperature.
rhoCore = DepthToDisplayRadius(params.R - params.coreRadius, params);
[xc, yc, zc] = sphere(60);
handles.coreSphere = surf(ax, rhoCore * xc, rhoCore * yc, rhoCore * zc, zeros(size(xc)), ...
    'EdgeColor', 'none', 'FaceColor', 'interp', ...
    'FaceLighting', 'gouraud', 'AmbientStrength', 0.65, ...
    'DiffuseStrength', 0.55, 'SpecularStrength', 0.35, 'SpecularExponent', 15);

% Labels out in space with arrows pointing at each layer.
handles.layerLabels = AddLayerLabels(ax, rhoCore);


% ---- Impact objects ----
d = params.impactDir(:).' / norm(params.impactDir);
handles.impactDir = d;
[xu, yu, zu] = sphere(40);
handles.unitSphere = {xu, yu, zu};
handles.impactor = surf(ax, xu, yu, zu, ...
    'EdgeColor', 'none', 'FaceColor', [0.55 0.46 0.40], ...
    'FaceLighting', 'gouraud', 'Clipping', 'off', 'Visible', 'off');
handles.flash = surf(ax, xu, yu, zu, ...
    'EdgeColor', 'none', 'FaceColor', [1 1 0.85], 'FaceAlpha', 0, ...
    'FaceLighting', 'none', 'Clipping', 'off', 'Visible', 'off');

debrisStream = RandStream('mt19937ar', 'Seed', 11);
numDebris = 500;
dirs = d + 0.8 * randn(debrisStream, numDebris, 3);
dirs = dirs ./ sqrt(sum(dirs.^2, 2));
flip = (dirs * d.') < 0;
dirs(flip, :) = -dirs(flip, :);                         % blast outward from the impact side
speeds = 0.4 + 1.8 * rand(debrisStream, numDebris, 1);
handles.debrisVel = dirs .* speeds;
r = rand(debrisStream, numDebris, 1);
debrisColors = [ones(numDebris, 1), 0.30 + 0.55 * r, 0.05 + 0.15 * r];
handles.debris = scatter3(ax, nan(numDebris, 1), nan(numDebris, 1), nan(numDebris, 1), ...
    6 + 18 * rand(debrisStream, numDebris, 1), debrisColors, 'filled', ...
    'Clipping', 'off', 'Visible', 'off');

light(ax, 'Position', [2, 0.6, 1.2], 'Style', 'infinite');   % "sunlight"
hold(ax, 'off');

% Fixed camera so moving objects don't make the view zoom in and out.
set(ax, 'DataAspectRatio', [1 1 1], ...
    'XLim', [-1.8, 1.8], 'YLim', [-1.8, 1.8], 'ZLim', [-1.8, 1.8]);
axis(ax, 'off');
view(ax, 135, 22);
camva(ax, camva(ax));
colormap(ax, CoolToHotMap(256));
caxis(ax, [0, max(params.T0, params.TcoreExcess)]);
cb = colorbar(ax);
set(cb, 'Color', [0.90 0.90 0.90]);
ylabel(cb, 'Temperature excess (K):  grey = cool rock,  red \rightarrow yellow \rightarrow white = hotter  (ball = core)');

rotator = rotate3d(ax);
setAllowAxesRotate(rotator, axStars, false);   % keep the star field fixed
set(rotator, 'Enable', 'on');

handles.axSphere = ax;
handles.sphereTitle = title(ax, '', 'Color', [0.92 0.92 0.92]);

% Verdict banner along the bottom; filled in at the end of the animation.
handles.sphereBanner = uicontrol(tab, 'Style', 'text', ...
    'String', '', ...
    'Units', 'normalized', ...
    'Position', [0.03, 0.015, 0.94, 0.055], ...
    'BackgroundColor', [0.25 0.25 0.25], ...
    'ForegroundColor', [1 1 1], ...
    'FontWeight', 'bold', ...
    'FontSize', 12);

end
function labels = AddLayerLabels(ax, rhoCore)
% Text boxes placed in space beside the globe (not on it), each with an
% arrow to the layer it names. Positions suit the default view (135, 22);
% they are 3D objects, so they stay attached to the globe when rotated.

toCamera = [0.66, 0.66, 0.37];               % roughly toward the viewer

% Targets (display coordinates)
surfacePt = [cosd(30) * cosd(110), cosd(30) * sind(110), sind(30)];   % visible outer surface
mantlePt = 0.70 * [0, sind(70), cosd(70)];                            % on the y-z cut face
corePt = rhoCore * toCamera / norm(toCamera);                         % front of the core ball

% Label positions out in space, chosen so every arrow reaches its target
% without passing through the solid part of the globe (the mantle and core
% arrows come in through the open wedge).
spec = {
    'Surface',         surfacePt, [-1.10, 1.10,  0.95], 'left'    % upper right
    'Mantle',          mantlePt,  [ 0.30, 1.90, -0.15], 'left'    % right
    'Core',            corePt,    [ 2.02, -0.04, -0.30], 'right'  % lower left
    };

lineColor = [0.92 0.92 0.92];
labels = gobjects(size(spec, 1), 2);
for k = 1:size(spec, 1)
    [name, target, anchor, align] = spec{k, :};
    v = target - anchor;
    labels(k, 1) = quiver3(ax, anchor(1), anchor(2), anchor(3), v(1), v(2), v(3), 0, ...
        'Color', lineColor, 'LineWidth', 1.6, 'MaxHeadSize', 0.35, ...
        'Clipping', 'off', 'HitTest', 'off');
    labels(k, 2) = text(ax, anchor(1), anchor(2), anchor(3), ['  ' name '  '], ...
        'Color', [1 1 1], 'FontWeight', 'bold', 'FontSize', 12, ...
        'BackgroundColor', [0.08 0.08 0.12], 'EdgeColor', [0.60 0.60 0.60], ...
        'Margin', 3, 'HorizontalAlignment', align, 'VerticalAlignment', 'middle', ...
        'Clipping', 'off', 'HitTest', 'off');
end

end
function UpdateImpactScene(h, params, phase, tMyr, p)
% Move the impactor (act 1) and draw the explosion (act 2).

[xu, yu, zu] = h.unitSphere{:};
c = h.impactDir;                  % contact point on the unit sphere
rImp = params.impactorRadius;

switch phase
    case 1   % approach: impactor glides in, faster near the end
        s = (tMyr + params.preImpactMyr) / params.preImpactMyr;     % 0 -> 1
        D = params.impactorStartDist + (1 + rImp - params.impactorStartDist) * s^2;
        set(h.impactor, 'Visible', 'on', ...
            'XData', rImp * xu + D * c(1), 'YData', rImp * yu + D * c(2), ...
            'ZData', rImp * zu + D * c(3));
        set(h.flash, 'Visible', 'off');
        set(h.debris, 'Visible', 'off');

    case 2   % explosion: flash expands and fades, debris flies outward
        pe = 1 - (1 - p)^2;                                          % ease-out
        set(h.impactor, 'Visible', 'off');
        rf = 0.15 + 1.5 * pe;
        flashColor = (1 - p) * [1.00 1.00 0.85] + p * [1.00 0.45 0.08];
        set(h.flash, 'Visible', 'on', ...
            'XData', rf * xu + c(1), 'YData', rf * yu + c(2), 'ZData', rf * zu + c(3), ...
            'FaceColor', flashColor, 'FaceAlpha', 0.95 * (1 - p)^1.5);
        pos = c + 1.6 * pe * h.debrisVel;
        set(h.debris, 'Visible', 'on', ...
            'XData', pos(:, 1), 'YData', pos(:, 2), 'ZData', pos(:, 3), ...
            'MarkerFaceAlpha', max(0, 1 - p));

    otherwise   % cooling: nothing extra
        set(h.impactor, 'Visible', 'off');
        set(h.flash, 'Visible', 'off');
        set(h.debris, 'Visible', 'off');
end

end
function [lonDeg, latDeg, rgb, elevKeep] = EarthTexture()
% Earth-like colours from MATLAB's built-in topo.mat (1-degree elevation,
% metres). Returns a grid for longitudes 90..360 deg (the uncut part).
% Falls back to a plain blue globe if topo.mat is not available.

try
    S = load('topo.mat', 'topo');
    elev = double(S.topo);                 % 180 x 360
catch
    elev = [];
end

latCenters = (-89.5:1:89.5).';
lonCenters = 0.5:1:359.5;

if isempty(elev)
    elev = -3000 * ones(180, 360);
end

% Make row 1 the south pole: Antarctica (high land) should be at the south.
if mean(elev(end, :)) > mean(elev(1, :))
    elev = flipud(elev);
end

% Keep only longitudes 90..360 and pad to the exact edges and poles.
keep = lonCenters > 90;
elevKeep = elev(:, keep);
elevKeep = [elevKeep(:, 1), elevKeep, elevKeep(:, end)];
elevKeep = [elevKeep(1, :); elevKeep; elevKeep(end, :)];
lonDeg = [90, lonCenters(keep), 360];
latDeg = [-90; latCenters; 90];

[~, LAT] = meshgrid(lonDeg, latDeg);
rgb = zeros([size(elevKeep), 3]);

% Ocean: lighter blue in shallow water, dark blue in the deep ocean.
shallow = [0.20 0.48 0.78];
deep = [0.02 0.09 0.32];
oceanMix = min(max(-elevKeep / 6000, 0), 1);
% Land: green lowlands -> brown highlands -> grey peaks.
lowland = [0.22 0.48 0.18];
highland = [0.55 0.45 0.28];
peak = [0.80 0.78 0.75];
landMixA = min(max(elevKeep / 2000, 0), 1);
landMixB = min(max((elevKeep - 2000) / 2500, 0), 1);

for ch = 1:3
    ocean = (1 - oceanMix) * shallow(ch) + oceanMix * deep(ch);
    land = (1 - landMixA) * lowland(ch) + landMixA * highland(ch);
    land = (1 - landMixB) .* land + landMixB * peak(ch);
    channel = ocean;
    channel(elevKeep >= 0) = land(elevKeep >= 0);
    rgb(:, :, ch) = channel;
end

% Ice caps: land poleward of 65 deg and sea ice poleward of 78 deg.
ice = (elevKeep >= 0 & abs(LAT) > 65) | abs(LAT) > 78;
iceColor = [0.93 0.95 0.98];
for ch = 1:3
    channel = rgb(:, :, ch);
    channel(ice) = iceColor(ch);
    rgb(:, :, ch) = channel;
end

end
function rgb = MagmaTexture(elev)
% Glowing magma-ocean look: orange-yellow melt with dark crust veins.

bright = [1.00 0.80 0.25];
hot = [0.95 0.30 0.05];
v = 0.5 + 0.5 * sin(elev / 650);                         % swirls of hotter melt
crack = max(0, 1 - abs(sin(elev / 1100)) / 0.12);       % thin dark veins
rgb = zeros([size(elev), 3]);
for ch = 1:3
    channel = (1 - v) * hot(ch) + v * bright(ch);
    rgb(:, :, ch) = channel .* (1 - 0.7 * crack);
end

end
function rgb = ProtoEarthTexture(lonDeg, latDeg, elev)
% Proto-Earth before the impact: dark basaltic rock, craters with bright
% rims, and faint glowing lava cracks. No oceans or continents yet.

[LON, LAT] = meshgrid(lonDeg, latDeg);
rock = [0.36 0.33 0.31];
dust = [0.52 0.43 0.35];
v = 0.5 + 0.5 * sin(elev / 900 + 2 * sind(3 * LON) .* cosd(2 * LAT));
base = cat(3, (1 - v) * rock(1) + v * dust(1), ...
              (1 - v) * rock(2) + v * dust(2), ...
              (1 - v) * rock(3) + v * dust(3));

% Craters: random centres, dark floors and light rims (fixed seed).
stream = RandStream('mt19937ar', 'Seed', 3);
numCraters = 70;
cLat = asind(2 * rand(stream, numCraters, 1) - 1);
cLon = 90 + 270 * rand(stream, numCraters, 1);
cRad = 2 + 9 * rand(stream, numCraters, 1).^2;          % angular radius (deg)
shade = ones(size(LAT));
for k = 1:numCraters
    cosAng = sind(LAT) * sind(cLat(k)) + cosd(LAT) .* cosd(cLat(k)) .* cosd(LON - cLon(k));
    ang = acosd(min(max(cosAng, -1), 1)) / cRad(k);     % 0 at centre, 1 at rim
    floorDark = 1 - 0.35 * (ang < 0.85);
    rimLight = 1 + 0.30 * exp(-((ang - 1) / 0.12).^2);
    shade = shade .* floorDark .* rimLight;
end
rgb = min(base .* shade, 1);

% Faint lava cracks glowing through the crust.
crack = max(0, 1 - abs(sin(elev / 1300)) / 0.06);
glow = [0.85 0.30 0.08];
for ch = 1:3
    rgb(:, :, ch) = (1 - 0.6 * crack) .* rgb(:, :, ch) + 0.6 * crack * glow(ch);
end

end
function rgb = HadeanTexture(elev)
% Young Earth after the magma ocean: a near-global dark ocean with a few
% volcanic islands (only today's highest ground pokes above sea level).

ocean = [0.07 0.17 0.30];
oceanDeep = [0.03 0.09 0.20];
rock = [0.30 0.28 0.27];
depthMix = min(max(-(elev - 2500) / 8000, 0), 1);
island = elev > 2500;
rgb = zeros([size(elev), 3]);
for ch = 1:3
    channel = (1 - depthMix) * ocean(ch) + depthMix * oceanDeep(ch);
    channel(island) = rock(ch);
    rgb(:, :, ch) = channel;
end

end
function rho = DepthToDisplayRadius(depth, params)
% Inverse of DisplayRadiusToDepth for a single depth.

dDisp = params.displayDepthKm * 1e3;
if depth <= dDisp
    rho = 1 - depth / (2 * dDisp);
else
    rho = 0.5 * (params.R - depth) / (params.R - dDisp);
end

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

axProfile = axes('Parent', tab, 'Units', 'normalized', 'Position', [0.07, 0.16, 0.38, 0.74]);
handles.profileLine = plot(axProfile, nan, nan, 'LineWidth', 1.6);
hold(axProfile, 'on');
handles.halfSpaceLine = plot(axProfile, nan, nan, '--', 'LineWidth', 1.1);
hold(axProfile, 'off');
set(axProfile, 'YDir', 'reverse');
xlim(axProfile, [0, 1.05 * max(params.T0, params.TcoreExcess)]);
ylim(axProfile, [0, params.displayDepthKm]);
xlabel(axProfile, 'Temperature excess (K)');
ylabel(axProfile, 'Depth (km)');
title(axProfile, 'Temperature vs depth');
legend(axProfile, {'Sphere (series)', 'Half-space (erf)'}, 'Location', 'southwest');
StyleAxes(axProfile);

% Gradient over the cooling act (t > 0, log axis)
cooling = model.phase == 3;
tMyr = model.tMyr(cooling);
target = params.targetAgeMyr;
axGradient = axes('Parent', tab, 'Units', 'normalized', 'Position', [0.56, 0.16, 0.40, 0.74]);
loglog(axGradient, tMyr, model.G(cooling) * 1e3, 'LineWidth', 1.6, 'Color', [0.80 0.10 0.08]);
hold(axGradient, 'on');
if ~model.status.reached
    % Dotted: where the model would keep going after today's gradient.
    tExt = logspace(log10(tMyr(end)), log10(target), 60);
    loglog(axGradient, tExt, SurfaceGradient(params, tExt * model.secondsPerMyr) * 1e3, ':', ...
        'Color', [0.55 0.55 0.55], 'LineWidth', 1.4);
end
xMax = max(tMyr(end), target) * 1.2;
loglog(axGradient, [tMyr(1), xMax], params.Gnow * 1e3 * [1, 1], 'r--', 'LineWidth', 1.1);
xlim(axGradient, [tMyr(1), xMax]);
yl = ylim(axGradient);
loglog(axGradient, target * [1, 1], yl, '-.', 'Color', [0.12 0.55 0.25], 'LineWidth', 1.4);
text(axGradient, target / 1.08, yl(1) * 1.4, sprintf('%.1f Gyr', target / 1000), ...
    'Color', [0.12 0.55 0.25], 'FontWeight', 'bold', 'HorizontalAlignment', 'right');
if ~isnan(model.status.ageMyr)
    loglog(axGradient, model.status.ageMyr * [1, 1], yl, 'k:', 'LineWidth', 1.2);
    text(axGradient, model.status.ageMyr * 1.08, yl(2) / 1.6, ...
        sprintf('model age %.0f Myr', model.status.ageMyr), ...
        'Color', [0.15 0.15 0.15], 'FontWeight', 'bold');
end
plot(axGradient, target, params.Gnow * 1e3, 'p', 'MarkerSize', 14, ...
    'MarkerFaceColor', [0.20 0.55 0.95], 'MarkerEdgeColor', [0.05 0.05 0.05]);
text(axGradient, target / 1.12, params.Gnow * 1e3 * 1.35, 'Earth today', ...
    'Color', [0.10 0.35 0.75], 'FontWeight', 'bold', 'HorizontalAlignment', 'right');
handles.gradientMarker = plot(axGradient, tMyr(1), model.G(find(cooling, 1)) * 1e3, 'o', ...
    'MarkerEdgeColor', [0.10 0.10 0.10], ...
    'MarkerFaceColor', [1.00 0.85 0.15], ...
    'MarkerSize', 8, 'Visible', 'off');
hold(axGradient, 'off');
ylim(axGradient, yl);
xlabel(axGradient, 'Time since impact (Myr)');
ylabel(axGradient, 'Surface gradient (K/km)');
title(axGradient, 'Surface gradient (dashed red: today, green: Earth''s age)');
StyleAxes(axGradient);

% Only the globe should rotate when dragged.
setAllowAxesRotate(rotate3d(ancestor(tab, 'figure')), [axProfile, axGradient], false);

% Verdict banner; filled in at the end of the animation.
handles.profileBanner = uicontrol(tab, 'Style', 'text', ...
    'String', '', ...
    'Units', 'normalized', ...
    'Position', [0.03, 0.015, 0.94, 0.055], ...
    'BackgroundColor', [0.25 0.25 0.25], ...
    'ForegroundColor', [1 1 1], ...
    'FontWeight', 'bold', ...
    'FontSize', 12);

end
function ShowFrame(fig, k)
% Redraw everything for frame k (only data is updated, not objects).

if ~ishandle(fig)
    return;
end
app = guidata(fig);
model = app.model;
params = app.params;
h = app.handles;

numFrames = numel(model.tMyr);
k = min(max(round(k), 1), numFrames);
app.frame = k;
guidata(fig, app);

tMyr = model.tMyr(k);
phase = model.phase(k);
p = model.progress(k);
Tk = model.T(:, k);
isLast = (k == numFrames);

% 3D cut faces
Tface = interp1(model.depths, Tk, h.faceDepths, 'linear', 'extrap');
for j = 1:2
    set(h.faces(j), 'CData', repmat(Tface, 1, size(get(h.faces(j), 'ZData'), 2)));
end

% Core sphere: mean temperature of everything inside the core radius
inCore = (params.R - model.depths) < params.coreRadius;
set(h.coreSphere, 'CData', mean(Tk(inCore)) * ones(size(get(h.coreSphere, 'ZData'))));

% Surface and atmosphere: proto-Earth -> magma at the impact -> modern Earth.
m = MoltenFraction(params, phase, tMyr, p);
switch phase
    case {1, 2}
        solidRGB = h.protoRGB;          % proto-Earth before/during the impact
        solidGlow = [0.70 0.52 0.38];   % dusty haze
    case 3
        solidRGB = h.hadeanRGB;         % young ocean-covered Earth
        solidGlow = [0.62 0.64 0.72];   % pale CO2-rich sky
    otherwise
        q = p;                          % change into Earth today
        solidRGB = (1 - q) * h.hadeanRGB + q * h.earthRGB;
        solidGlow = (1 - q) * [0.62 0.64 0.72] + q * [0.35 0.62 1.00];
        m = 0;
end
set(h.outer, 'CData', (1 - m) * solidRGB + m * h.magmaRGB);
glowColor = (1 - m) * solidGlow + m * [1.00 0.45 0.10];
if phase == 2
    glowBoost = 1 + 5 * (1 - p);       % bright fireball glow, fading
else
    glowBoost = 1;
end
for j = 1:numel(h.glow)
    set(h.glow(j), 'FaceColor', glowColor, 'FaceAlpha', min(1, glowBoost * h.glowAlpha(j)));
end

UpdateImpactScene(h, params, phase, tMyr, p);

% Title and phase description
switch phase
    case 1
        titleText = sprintf('t = %s Myr: proto-Earth before the impact (illustrative)', ...
            FormatMyr(tMyr));
        stateText = 'proto-Earth: cold surface, warm interior, ~4000 K core';
    case 2
        titleText = 't = 0: MOON-FORMING IMPACT';
        stateText = 'impact';
    case 4
        titleText = sprintf(['Earth today (%.1f Gyr): present-day surface and ', ...
            'approximate present-day interior'], params.targetAgeMyr / 1000);
        stateText = 'Earth today (real present-day interior, approximate)';
    otherwise
        titleText = sprintf(['t = %s Myr after the impact: cooling  ', ...
            '(outer %d km stretched over the outer half of the radius)'], ...
            FormatMyr(tMyr), round(params.displayDepthKm));
        if model.G(k) > params.Gnow
            stateText = sprintf('cooling, gradient %.1f K/km (today %.1f)', ...
                model.G(k) * 1e3, params.Gnow * 1e3);
        else
            stateText = sprintf('gradient %.1f K/km: today''s value reached', model.G(k) * 1e3);
        end
end
if k == model.lastCoolFrame
    titleText = sprintf('t = %s Myr: %s', FormatMyr(tMyr), model.status.endNote);
elseif isLast
    titleText = sprintf('Earth today (%.1f Gyr)  |  %s', ...
        params.targetAgeMyr / 1000, model.status.endNote);
end
set(h.sphereTitle, 'String', titleText);

% Profiles
set(h.profileLine, 'XData', Tk, 'YData', model.depths / 1e3);
if phase == 3
    t = tMyr * model.secondsPerMyr;
    halfSpace = params.T0 * erf(model.depths / (2 * sqrt(params.kappa * t)));
    set(h.gradientMarker, 'Visible', 'on', 'XData', tMyr, 'YData', model.G(k) * 1e3);
else
    halfSpace = nan(size(model.depths));
    set(h.gradientMarker, 'Visible', 'off');
end
set(h.halfSpaceLine, 'XData', halfSpace, 'YData', model.depths / 1e3);

% Verdict: shown from the end of the cooling act onward
if k >= model.lastCoolFrame
    banners = [h.sphereBanner, h.profileBanner];
    set(banners, 'String', model.status.message, 'BackgroundColor', model.status.color);
    if phase == 4
        clockText = sprintf('Earth today (%.1f Gyr)', params.targetAgeMyr / 1000);
    else
        clockText = sprintf('t = %s Myr', FormatMyr(tMyr));
    end
    set(app.infoText, 'String', sprintf('%s | %s', clockText, model.status.message), ...
        'ForegroundColor', model.status.color);
else
    banners = [h.sphereBanner, h.profileBanner];
    set(banners, 'String', sprintf(['Does the model attain %.1f Gyr? ', ...
        'Play to the end to find out.'], params.targetAgeMyr / 1000), ...
        'BackgroundColor', [0.25 0.25 0.25]);
    set(app.infoText, 'String', sprintf('t = %s Myr | %s', FormatMyr(tMyr), stateText), ...
        'ForegroundColor', [0.12 0.12 0.12]);
end

set(app.timeSlider, 'Value', k);
drawnow limitrate;

end
function TogglePlay(fig, button)
% Start or stop the animation timer.

app = guidata(fig);
if get(button, 'Value')
    set(button, 'String', 'Pause');
    if app.frame >= numel(app.model.tMyr)
        ShowFrame(fig, 1);                    % replay from -5 Myr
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
if app.frame >= numel(app.model.tMyr)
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