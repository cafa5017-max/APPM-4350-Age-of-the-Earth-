function LaunchHeatExplorer_Treff(params)
% LaunchHeatExplorer_Treff  Animated story of Earth's cooling after the
% Moon-forming impact, driven by the T_reff solution (effective diffusivity
% k_eff = Nu*k standing in for mantle convection, Dirichlet BCs, radiogenic
% heating) from RadiallySymmetricConductionWithRadiogenicHeating.m.
%
% Save as LaunchHeatExplorer_Treff.m in the folder with Parameters.m and run:
%   LaunchHeatExplorer_Treff()          % values from Parameters.m
%   LaunchHeatExplorer_Treff(params)    % override any field (see FillDefaults
%                                    % and ModelDefaults below)
%
% The model (same as your script):
%   T(r,t) = T_B(r) + sum_n A_n(t) * sin(lam_n*(r - r_c)) / r
%   A_n(t) = phi_n*exp(-b_n*t) + sum_iso q_n*(exp(-a*t) - exp(-b_n*t))/(b_n - a)
%   lam_n = n*pi/(r_s - r_c),  b_n = kappa*lam_n^2,  kappa = k_eff = Nu*k
%   Ra = rho*g*a_v*(T_c - T_s)*(r_s - r_c)^3/(mu*k),  Nu = 0.225*Ra^(1/3)
%   Dirichlet: T(r_c) = T_c, T(r_s) = T_s.  Surface heat flow
%   Q(t) = -K * dT/dr(r_s,t) * 4*pi*r_s^2,  K = rho*c*kappa.
% phi_n and q_n are your integrals (InitialConditionCoefficient.m and
% IsotopeHeatingCoefficients.m) done in closed form, so thousands of modes
% take milliseconds instead of hours. Set params.verifyCoefficients = true
% to compare them with your symbolic functions (first 20 modes).
%
% Mode counts: the surface heat flow Q(t), the 46 TW time and the stop use
% nmax from Parameters.m (params.fluxModes), exactly like your script, so
% the 46 TW time matches it. The temperature pictures use numModes (4000)
% so the early, thin boundary layer is drawn without ringing. Raise nmax in
% Parameters.m to move both your script and this explorer together.
%
% The animation has four acts:
%   1. Before the impact (t = -5 .. 0 Myr): a rocky, cratered proto-Earth
%      with a cold surface and a warm interior, impactor approaching
%      (illustrative only; the cooling model starts at t = 0).
%   2. The impact (t = 0): explosion, debris; the mantle melts to T_0 and
%      the core-mantle boundary is held at T_c (the model's boundary value).
%   3. Cooling (t > 0): magma ocean -> young ocean-covered (Hadean) Earth.
%      Playback PAUSES automatically on the frame where the surface heat
%      flow equals 46 TW exactly (today's value, Jaupart et al. 46 +/- 3 TW)
%      and shows the verdict there: the model hits ~4.5 Gyr if Q at 4.5 Gyr
%      lies within 46 +/- 3 TW. Press Play to carry on: cooling continues
%      to 4.5 Gyr (or to the 46 TW time, if that is later).
%   4. Earth today (4.5 Gyr): the planet changes into present-day Earth and
%      the interior into an approximate present-day temperature profile.
%      If Q never falls to 46 TW within tMaxMyr, there is no pause and the
%      verdict says so.
%
% Tabs:
%   3D sphere - Earth-like cutaway in space, coloured by temperature inside
%   Profiles  - temperature vs depth, and surface heat flow vs time

if nargin < 1
    params = struct();
end
params = FillDefaults(params);
params = BuildModel(params);                % Parameters.m + series coefficients
params.Tmax = max([params.T_0, params.T_c, params.preCMBT, ...
    max(TodayField(params, linspace(0, params.R, 200)))]);
if params.verifyCoefficients
    VerifyAgainstSymbolic(params);
end

% ---- Build the frame timeline and precompute temperatures -----------------
model.secondsPerMyr = 1e6 * 365.25 * 24 * 3600;
spm = model.secondsPerMyr;
u = linspace(0, 1, params.numDepths).';
model.depths = (params.R - 1) * u.^3;                  % m, dense near surface
model.status = AssessAge(params, spm);
PrintSummary(params, model.status);

nPre = params.numPreFrames;
nImp = params.numImpactFrames;
nCool = params.numCoolFrames;
nToday = params.numTodayFrames;

preT = linspace(-params.preImpactMyr, 0, nPre + 1);
preT(end) = [];                                        % 0 belongs to the impact
impP = linspace(0, 1, nImp);                           % explosion progress
coolT = logspace(log10(params.tMinMyr), log10(model.status.endMyr), nCool);
coolT(end) = model.status.endMyr;
if model.status.hit46
    % Put one frame exactly on the 46 TW time (replacing the nearest one).
    [~, j] = min(abs(log(coolT) - log(model.status.stopMyr)));
    coolT(j) = model.status.stopMyr;
    model.pauseFrame = nPre + nImp + j;               % playback pauses here
else
    model.pauseFrame = [];
end
todayQ = linspace(0, 1, nToday);                       % morph progress
todayT = exp((1 - todayQ) * log(model.status.endMyr) + todayQ * log(params.targetAgeMyr));

model.tMyr = [preT, zeros(1, nImp), coolT, todayT];
model.phase = [ones(1, nPre), 2 * ones(1, nImp), 3 * ones(1, nCool), 4 * ones(1, nToday)];
model.progress = [zeros(1, nPre), impP, ones(1, nCool), todayQ];
model.lastCoolFrame = nPre + nImp + nCool;
if isempty(model.pauseFrame)
    model.verdictFrame = model.lastCoolFrame;          % never reaches 46 TW
else
    model.verdictFrame = model.pauseFrame;
end

Tpre = PreImpactField(params, model.depths);
Tinit = InitialField(params, model.depths);
Tcool = TemperatureField(params, model.depths, coolT * spm);
Ttoday = TodayField(params, model.depths);
model.T = [repmat(Tpre, 1, nPre), ...                          % proto-Earth
           Tpre + (Tinit - Tpre) * min(1, impP / 0.5), ...     % heats up in the blast
           Tcool, ...                                          % model cooling
           Tcool(:, end) + (Ttoday - Tcool(:, end)) * todayQ]; % -> real Earth today
model.Q = [nan(1, nPre + nImp), SurfaceHeatFlow(params, coolT * spm), nan(1, nToday)];
numFrames = numel(model.tMyr);

% ---- Window and controls ---------------------------------------------------
fig = figure('Name', ['Heat Diffusion Explorer: ', params.modelPlain], ...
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
% MODEL-SPECIFIC PART (the only part that differs from LaunchHeatExplorer_Tr)
% =========================================================================
function params = ModelVariant(params)
% T_reff: effective diffusivity from the Nusselt-Rayleigh scaling, exactly
% as in your script.

z = params.r_s - params.r_c;
params.Ra = (params.rho * params.g * params.a_v * (params.T_c - params.T_s) * z^3) / ...
    (params.mu * params.k);
params.Nu = 0.225 * params.Ra^(1/3);
params.modelPlain = sprintf('T_reff (effective diffusivity, Nu = %.0f)', params.Nu);
params.modelTex = 'T_{r,eff}';
params.kappa = params.Nu * params.k;                        % k_eff, m^2/s
params.conductivity = params.rho * params.c * params.kappa; % K_eff, W/(m K)

end

% =============================================================================================================================================================
% T = T_B(r) + sum_{n=1} [phi_n * e^(- k/pc * (lambd_n)^.2 * t) + int_{0 < s < t} q_n * e^(- k/pc * (lambd_n)^2 * [t-s] - a*s)ds] * sin([lambd_n * (r-r_c)])/r
% =============================================================================================================================================================
function T = TemperatureField(params, depths, times)
% Absolute temperature T(r,t) (K) at each depth (rows) and time (columns),
% t > 0. Mantle (r_c <= r <= r_s): your series. Core (r < r_c): held at
% T_c, the Dirichlet boundary value at the core-mantle boundary.

r = params.R - depths(:);                               % numDepths x 1
T = params.T_c * ones(numel(r), numel(times));
inMantle = r >= params.r_c;
rm = r(inMantle);
A = ModeAmplitudes(params, times, params.numModes);    % N x numTimes
spatial = sin((rm - params.r_c) * params.lam(1:params.numModes)) ./ rm;  % numMantle x N
T(inMantle, :) = SteadyState(params, rm) + spatial * A;

end
function Q = SurfaceHeatFlow(params, times)
% Surface heat flow (TW) for each time, with params.fluxModes modes
% (nmax from Parameters.m, as in your script):
%   Q = -K * dT/dr(r_s) * 4*pi*r_s^2
%   dT/dr(r_s) = (1/r_s) * [(h - T_s) + sum_n A_n(t) * lam_n * (-1)^n]

N = params.fluxModes;
n = (1:N).';
w = params.lam(1:N).' .* (-1).^n;
A = ModeAmplitudes(params, times, N);
Q = -4 * pi * params.conductivity * params.r_s * ...
    ((params.h - params.T_s) + sum(w .* A, 1)) / 1e12;
Q = reshape(Q, size(times));

end
function A = ModeAmplitudes(params, times, N)
% A_n(t) = phi_n*exp(-b_n*t) + sum_iso q_n*(exp(-a*t) - exp(-b_n*t))/(b_n - a)
% for modes 1..N (N x numTimes). The source term is evaluated in a form
% that stays accurate when b_n is close to a.

t = times(:).';                                         % 1 x numTimes
lam = params.lam(1:N).';
b = params.kappa * lam.^2;                              % N x 1
A = params.phi(1:N).' .* exp(-b * t);
for j = 1:numel(params.isoNames)
    A = A + params.qIso(j, 1:N).' .* SourceResponse(params.aIso(j), b, t);
end

end
function S = SourceResponse(a, b, t)
% (exp(-a*t) - exp(-b*t)) / (b - a), written as
% exp(-a*t) * t * (1 - exp(-x))/x with x = (b - a)*t.

x = (b - a) * t;
f = -expm1(-x) ./ x;
f(x == 0) = 1;
S = exp(-a * t) .* t .* f;

end
function T = SteadyState(params, r)
% T_B(r) = h - (h - T_s)*r_s/r  (SteadyStateSolution.m)

T = params.h - (params.h - params.T_s) * params.r_s ./ r;

end
function params = BuildModel(params)
% Model values: built-in copy of Parameters.m, replaced by the values in
% Parameters.m when it can be run, replaced by any field passed in params.
% Then the derived quantities and the series coefficients.

model = ModelDefaults();
fromFile = ReadParametersFile(params.parametersFile);
names = fieldnames(fromFile);
for i = 1:numel(names)
    model.(names{i}) = fromFile.(names{i});
end
names = fieldnames(model);
for i = 1:numel(names)
    if ~isfield(params, names{i})
        params.(names{i}) = model.(names{i});
    end
end

if isempty(params.fluxModes)
    params.fluxModes = params.nmax;                     % same mode count as your script
end
params.fluxModes = round(params.fluxModes);
params.R = params.r_s;
params.coreRadius = params.r_c;
params.d = params.r_s - params.r_c;
params.V = 4/3 * pi * (params.r_s^3 - params.r_c^3);
params.rho = params.M / params.V;
params.h = (params.T_c - params.T_s * (params.r_s / params.r_c)) / (1 - params.r_s / params.r_c);
params = ModelVariant(params);

% Coefficients. Every integrand is (2/d)*g(r)*sin(lam_n*(r - r_c)) with
% g linear in r, so
%   (2/d) * int_{r_c}^{r_s} g(r) sin(lam_n (r - r_c)) dr
%     = 2/(d*lam_n) * [g(r_c) - (-1)^n * g(r_s)]
% phi_n: g = r*(T_0 - T_B(r))   ->  g(r_c) = r_c*(T_0 - T_c), g(r_s) = r_s*(T_0 - T_s)
% q_n:   g = r*H, H = Q_iso/(M*c)
N = max(params.numModes, params.fluxModes);
n = 1:N;
params.lam = n * pi / params.d;                          % 1 x N
sgn = (-1).^n;
params.phi = 2 ./ (params.d * params.lam) .* ...
    (params.r_c * (params.T_0 - params.T_c) - sgn * params.r_s * (params.T_0 - params.T_s));
params.isoNames = fieldnames(params.heatW);
numIso = numel(params.isoNames);
params.qIso = zeros(numIso, N);
params.aIso = zeros(numIso, 1);
for j = 1:numIso
    iso = params.isoNames{j};
    H = params.heatW.(iso) / (params.M * params.c);       % K/s
    params.qIso(j, :) = 2 * H ./ (params.d * params.lam) .* (params.r_c - sgn * params.r_s);
    params.aIso(j) = params.decay.(iso);
end
% Conductive steady state with no heating (what Q levels off to)
params.Qss = -4 * pi * params.conductivity * params.r_s * (params.h - params.T_s) / 1e12;

end
function model = ModelDefaults()
% Built-in copy of Parameters.m, used if that file can't be found or run.

model.nmax = 20;            % modes in your script
model.r_c = 3.485e6;        % m
model.r_s = 6.371e6;        % m
model.T_c = 4100;           % K
model.T_s = 288;            % K
model.T_0 = 7000;           % K, Zahnle et al.
model.c = 1250;             % J/(kg K)
model.M = 4.0312e24;        % kg, mantle mass
model.k = 1e-6;             % m^2/s
model.a_v = 3e-5;           % 1/K
model.g = 10;               % m/s^2
model.mu = 1e21;            % Pa s
model.decay.Th_232 = 1.56e-18;     % 1/s
model.decay.U_235 = 31.223e-18;
model.decay.U_238 = 4.916e-18;
model.decay.K_40 = 17.40e-18;
model.heatW.Th_232 = 9.9e12;       % W
model.heatW.U_235 = 29.1e12;
model.heatW.U_238 = 15.3e12;
model.heatW.K_40 = 40.6e12;

end
function P = ReadParametersFile(fileName)
% Run Parameters.m and pick out the values the model uses.

P = struct();
if isempty(fileName) || exist(fileName, 'file') ~= 2
    warning('HeatExplorer:noParameters', ...
        '%s not found on the path: using the built-in copy of its values.', fileName);
    return;
end
try
    S = RunScript(fileName);
catch err
    warning('HeatExplorer:badParameters', ...
        'Could not run %s (%s): using the built-in copy of its values.', fileName, err.message);
    return;
end
scalars = {'nmax', 'r_c', 'r_s', 'T_c', 'T_s', 'T_0', 'c', 'M', 'k', 'a_v', 'g', 'mu'};
for i = 1:numel(scalars)
    if isfield(S, scalars{i})
        P.(scalars{i}) = S.(scalars{i});
    end
end
if isfield(S, 'a') && isstruct(S.a)
    P.decay = S.a;
end
if isfield(S, 'Q') && isstruct(S.Q)
    iso = fieldnames(S.Q);
    for j = 1:numel(iso)
        v = S.Q.(iso{j});
        P.heatW.(iso{j}) = v(ceil(numel(v) / 2));   % middle value if a range is given
    end
end

end
function S = RunScript(fileName_)
% Run a script in this workspace and return its variables as a struct.

run(fileName_);
names_ = setdiff(who, {'fileName_'});
S = struct();
for i_ = 1:numel(names_)
    S.(names_{i_}) = eval(names_{i_});
end

end
function VerifyAgainstSymbolic(params)
% Compare the closed-form coefficients with your symbolic functions.

try
    phiSym = double(InitialConditionCoefficient());
    qSym = IsotopeHeatingCoefficients();
    n = 1:min(numel(phiSym), params.numModes);
    errPhi = max(abs(phiSym(n) - params.phi(n)) ./ abs(params.phi(n)));
    errQ = 0;
    for j = 1:numel(params.isoNames)
        qs = double(qSym.(params.isoNames{j}));
        errQ = max(errQ, max(abs(qs(n) - params.qIso(j, n)) ./ abs(params.qIso(j, n))));
    end
    fprintf(['Closed-form vs symbolic coefficients (modes 1-%d): ', ...
        'max relative difference phi %.2e, q %.2e\n'], n(end), errPhi, errQ);
catch err
    warning('HeatExplorer:verify', 'Could not run the symbolic check: %s', err.message);
end

end
function T = InitialField(params, depths)
% State at t = 0 (just after the impact): mantle at T_0, core-mantle
% boundary and core at T_c, surface at T_s.

r = params.R - depths(:);
T = params.T_0 * ones(numel(depths), 1);
T(r < params.r_c) = params.T_c;
T(depths == 0) = params.T_s;

end
function T = TodayField(params, depths)
% Approximate present-day geotherm (absolute K). Anchors: ~1646 K at 50 km,
% ~1839 K at 410 km, ~1994 K at 660 km, ~2587 K at 2800 km, ~4000 K at the
% core-mantle boundary (estimates span ~3300-4300 K), ~5500 K at the
% inner-core boundary (estimates ~5400-5700 K). Illustrative, not part of
% the model.

depthKm = [0, 50, 410, 660, 2800, 2886, 5151, 6371];
Tabs    = [288, 1646, 1839, 1994, 2587, 4000, 5500, 5600];
T = interp1(depthKm * 1e3, Tabs, depths(:), 'linear', 'extrap');
T = max(T, params.T_s);

end
function T = PreImpactField(params, depths)
% Proto-Earth before the impact (illustrative): cold surface, warming
% with depth to ~4000 K at the core-mantle boundary, core at that value.

dCMB = params.R - params.coreRadius;
frac = min(depths(:) / dCMB, 1);
T = params.preSurfaceT + frac * (params.preCMBT - params.preSurfaceT);

end
% =========================================================================

function params = FillDefaults(params)
% Animation and comparison settings; any field already in params is kept.
% (Physical values come from Parameters.m: see BuildModel.)

defaults.parametersFile = 'Parameters.m';
defaults.Qtarget = 46;           % today's surface heat flow (TW), Jaupart et al.
defaults.Qtol = 3;               % +/- (TW)
defaults.targetAgeMyr = 4500;    % Earth's age since the Moon-forming impact (Myr)
defaults.numModes = 4000;        % series terms for the temperature pictures
defaults.fluxModes = [];         % series terms for Q(t) and the 46 TW stop;
                                 % [] = nmax from Parameters.m (matches your script)
defaults.numDepths = 400;
defaults.tMinMyr = 0.1;          % first cooling frame
defaults.tMaxMyr = 10000;        % search limit for the 46 TW time
defaults.verifyCoefficients = false;  % true: compare with your symbolic functions
defaults.preSurfaceT = 288;      % proto-Earth surface (K)
defaults.preCMBT = 4000;         % proto-Earth core-mantle boundary (K)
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
defaults.displayDepthKm = 2886;  % whole mantle over the outer half of the 3D radius
                                 % (k_eff cools the full mantle thickness)
defaults.profileDepthKm = 3000;  % depth range of the temperature-depth plot
defaults.frameDelay = 0.05;      % seconds between frames while playing

names = fieldnames(defaults);
for k = 1:numel(names)
    if ~isfield(params, names{k})
        params.(names{k}) = defaults.(names{k});
    end
end

end
function status = AssessAge(params, spm)
% Find the model age (when the surface heat flow first falls to 46 TW),
% decide whether the model hits ~4.5 Gyr (Q at 4.5 Gyr within 46 +/- 3 TW),
% and choose where the animation stops.

target = params.targetAgeMyr;
targetGyr = target / 1000;
Qt = params.Qtarget;
tSearch = max(params.tMaxMyr, target);
tScan = logspace(log10(params.tMinMyr), log10(tSearch), 2000) * spm;
Qscan = SurfaceHeatFlow(params, tScan);
status.Q45 = SurfaceHeatFlow(params, target * spm);
status.ageMyr = NaN;
status.hit46 = true;
status.stopMyr = NaN;

i = find(Qscan(1:end-1) > Qt & Qscan(2:end) <= Qt, 1);
if Qscan(1) <= Qt
    status.ageText = sprintf('< %s Myr', FormatMyr(params.tMinMyr));
    status.stopMyr = params.tMinMyr;           % already below 46 TW: pause at once
    status.endMyr = target;
elseif isempty(i)
    status.hit46 = false;
    status.ageText = sprintf('> %.0f Myr', tSearch);
    status.endMyr = target;                    % never reaches 46 TW: run to 4.5 Gyr
else
    % Solve Q(t) = 46 TW to machine precision so the pause frame sits on 46 TW.
    f = @(t) SurfaceHeatFlow(params, t) - Qt;
    tStop = fzero(f, tScan([i, i + 1]), optimset('TolX', 1e-12 * tScan(i)));
    status.ageMyr = tStop / spm;
    status.ageText = sprintf('%.0f Myr (%.2f Gyr)', status.ageMyr, status.ageMyr / 1000);
    status.stopMyr = status.ageMyr;            % pause here
    status.endMyr = max(target, status.ageMyr);% then carry on to 4.5 Gyr
end
status.endMyr = max(status.endMyr, 2 * params.tMinMyr);

lo = Qt - params.Qtol;
hi = Qt + params.Qtol;
band = sprintf('%.0f \x00B1 %.0f TW', Qt, params.Qtol);
if status.Q45 >= lo && status.Q45 <= hi
    status.verdict = 'hit';
    status.color = [0.12 0.55 0.25];
    status.message = sprintf(['THE MODEL HITS ~%.1f Gyr: surface heat flow falls to %.0f TW ', ...
        'at %s, and at %.1f Gyr it is %.1f TW (within %s).'], ...
        targetGyr, Qt, status.ageText, targetGyr, status.Q45, band);
    status.endNote = sprintf('%.0f TW reached at %s: the model HITS ~%.1f Gyr', ...
        Qt, status.ageText, targetGyr);
elseif status.Q45 < lo
    if isnan(status.ageMyr)
        share = '';
    else
        share = sprintf(' (%.1f%% of %.1f Gyr)', 100 * status.ageMyr / target, targetGyr);
    end
    status.verdict = 'early';
    status.color = [0.78 0.12 0.12];
    status.message = sprintf(['THE MODEL DOES NOT ATTAIN %.1f Gyr: surface heat flow falls ', ...
        'to %.0f TW after only %s%s; at %.1f Gyr it is %.1f TW. It cools too fast.'], ...
        targetGyr, Qt, status.ageText, share, targetGyr, status.Q45);
    status.endNote = sprintf('%.0f TW reached at %s: the model does NOT attain %.1f Gyr', ...
        Qt, status.ageText, targetGyr);
elseif ~isnan(status.ageMyr)
    status.verdict = 'late';
    status.color = [0.85 0.45 0.05];
    status.message = sprintf(['THE MODEL OVERSHOOTS %.1f Gyr: at %.1f Gyr the surface heat ', ...
        'flow is still %.1f TW; it falls to %.0f TW only at %s. It cools too slowly.'], ...
        targetGyr, targetGyr, status.Q45, Qt, status.ageText);
    status.endNote = sprintf('%.0f TW reached at %s: the model OVERSHOOTS %.1f Gyr', ...
        Qt, status.ageText, targetGyr);
else
    status.verdict = 'never';
    status.color = [0.78 0.12 0.12];
    status.message = sprintf(['THE MODEL NEVER REACHES %.0f TW: at %.1f Gyr the surface heat ', ...
        'flow is still %.1f TW and it levels off near %.0f TW (steady state), so it cannot ', ...
        'match today''s heat flow at any age.'], Qt, targetGyr, status.Q45, params.Qss);
    status.endNote = sprintf('Never falls to %.0f TW (%.0f TW at %.1f Gyr)', ...
        Qt, status.Q45, targetGyr);
end

end
function PrintSummary(params, status)
% Key numbers in the Command Window.

fprintf('\n%s\n', params.modelPlain);
if ~isnan(params.Ra)
    fprintf('  Ra = %.3g,  Nu = %.1f\n', params.Ra, params.Nu);
end
fprintf(['  diffusivity %.3g m^2/s,  conductivity %.3g W/(m K)\n', ...
    '  modes: %d for Q(t) and the 46 TW stop (nmax), %d for the temperature pictures\n'], ...
    params.kappa, params.conductivity, params.fluxModes, params.numModes);
fprintf('  Q falls to %.0f TW at: %s\n', params.Qtarget, status.ageText);
if ~isnan(status.ageMyr)
    fprintf('  Q at the pause frame: %.4f TW\n', ...
        SurfaceHeatFlow(params, status.ageMyr * 1e6 * 365.25 * 24 * 3600));
end
fprintf('  Q at %.1f Gyr: %.1f TW   (steady state, no heating: %.1f TW)\n', ...
    params.targetAgeMyr / 1000, status.Q45, params.Qss);
fprintf('  %s\n\n', status.message);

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
    handles.faces(k) = surf(ax, X, Y, Z, params.T_s * ones(size(X)), ...
        'EdgeColor', 'none', 'FaceColor', 'interp', 'FaceLighting', 'none');
    % Dashed line where the radial stretch changes.
    plot3(ax, 0.5 * sin(theta) * cos(phi0), 0.5 * sin(theta) * sin(phi0), ...
        0.5 * cos(theta), '--', 'Color', [0.12 0.12 0.12], 'LineWidth', 1.0);
end

% Core: a solid, shaded sphere sitting in the cutaway, coloured by the
% mean core temperature.
rhoCore = DepthToDisplayRadius(params.R - params.coreRadius, params);
[xc, yc, zc] = sphere(60);
handles.coreSphere = surf(ax, rhoCore * xc, rhoCore * yc, rhoCore * zc, params.T_s * ones(size(xc)), ...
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
caxis(ax, [params.T_s, params.Tmax]);
cb = colorbar(ax);
set(cb, 'Color', [0.90 0.90 0.90]);
ylabel(cb, 'Temperature (K):  grey = cool rock,  red \rightarrow yellow \rightarrow white = hotter  (ball = core, held at T_c)');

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
% would be a hairline on a 6371 km sphere.

d = params.displayDepthKm * 1e3;
depths = zeros(size(rho));
outer = rho >= 0.5;
depths(outer) = (1 - rho(outer)) * 2 * d;
depths(~outer) = params.R - (rho(~outer) / 0.5) * (params.R - d);

end
function handles = BuildProfilesTab(tab, params, model, handles)
% Temperature vs depth (left) and surface heat flow vs time (right).

purple = [0.55 0.20 0.80];
green = [0.12 0.55 0.25];

axProfile = axes('Parent', tab, 'Units', 'normalized', 'Position', [0.07, 0.16, 0.38, 0.74]);
handles.profileLine = plot(axProfile, nan, nan, 'LineWidth', 1.6);
hold(axProfile, 'on');
handles.halfSpaceLine = plot(axProfile, nan, nan, '--', 'LineWidth', 1.1);
xMaxT = 1.05 * params.Tmax;
dCMBkm = (params.R - params.r_c) / 1e3;
if dCMBkm <= params.profileDepthKm
    plot(axProfile, [0, xMaxT], dCMBkm * [1, 1], ':', 'Color', [0.4 0.4 0.4], ...
        'LineWidth', 1.0, 'HandleVisibility', 'off');
    text(axProfile, 0.98 * xMaxT, dCMBkm, 'core-mantle boundary ', ...
        'Color', [0.35 0.35 0.35], 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom');
end
hold(axProfile, 'off');
set(axProfile, 'YDir', 'reverse');
xlim(axProfile, [0, xMaxT]);
ylim(axProfile, [0, params.profileDepthKm]);
xlabel(axProfile, 'Temperature (K)');
ylabel(axProfile, 'Depth (km)');
title(axProfile, sprintf('Temperature vs depth, %s', params.modelTex));
legend(axProfile, [handles.profileLine, handles.halfSpaceLine], ...
    {'Shell (series)', 'Half-space (erf)'}, 'Location', 'southwest');
StyleAxes(axProfile);

% Surface heat flow over the cooling act (t > 0, log axes)
cooling = model.phase == 3;
tMyr = model.tMyr(cooling);
Qcool = model.Q(cooling);
target = params.targetAgeMyr;
Qt = params.Qtarget;
axFlow = axes('Parent', tab, 'Units', 'normalized', 'Position', [0.56, 0.16, 0.40, 0.74]);
loglog(axFlow, tMyr, Qcool, 'LineWidth', 1.6, 'Color', [0.80 0.10 0.08]);
hold(axFlow, 'on');
yAll = [Qcool, Qt - params.Qtol, Qt + params.Qtol, params.Qss, model.status.Q45];
yAll = yAll(yAll > 0);
yl = [min(yAll) / 1.5, max(yAll) * 1.5];
xMax = max(tMyr(end), target) * 1.2;
xl = [tMyr(1), xMax];

% Today's heat flow: 46 +/- 3 TW band and line
band = fill(axFlow, xl([1 2 2 1]), [Qt - params.Qtol, Qt - params.Qtol, Qt + params.Qtol, Qt + params.Qtol], ...
    purple, 'FaceAlpha', 0.15, 'EdgeColor', 'none');
uistack(band, 'bottom');
loglog(axFlow, xl, Qt * [1, 1], '--', 'Color', purple, 'LineWidth', 1.2);
text(axFlow, xl(1) * 1.3, Qt * 1.12, sprintf('today: %.0f \x00B1 %.0f TW', Qt, params.Qtol), ...
    'Color', purple, 'FontWeight', 'bold', 'VerticalAlignment', 'bottom');

% Steady state the heat flow levels off to (no heating)
loglog(axFlow, xl, params.Qss * [1, 1], ':', 'Color', [0.45 0.45 0.45], 'LineWidth', 1.1);
text(axFlow, xl(2) / 1.1, params.Qss / 1.08, sprintf('steady state %.0f TW', params.Qss), ...
    'Color', [0.40 0.40 0.40], 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top');

xlim(axFlow, xl);
loglog(axFlow, target * [1, 1], yl, '-.', 'Color', green, 'LineWidth', 1.4);
text(axFlow, target / 1.08, yl(1) * 1.4, sprintf('%.1f Gyr', target / 1000), ...
    'Color', green, 'FontWeight', 'bold', 'HorizontalAlignment', 'right');
if ~isnan(model.status.ageMyr)
    loglog(axFlow, model.status.ageMyr * [1, 1], yl, 'k:', 'LineWidth', 1.2);
    text(axFlow, model.status.ageMyr * 1.08, yl(2) / 1.6, ...
        sprintf('%.0f TW (pause): %.2f Gyr', Qt, model.status.ageMyr / 1000), ...
        'Color', [0.15 0.15 0.15], 'FontWeight', 'bold');
end
plot(axFlow, target, Qt, 'p', 'MarkerSize', 14, ...
    'MarkerFaceColor', [0.20 0.55 0.95], 'MarkerEdgeColor', [0.05 0.05 0.05]);
text(axFlow, target / 1.12, Qt / 1.35, 'Earth today', ...
    'Color', [0.10 0.35 0.75], 'FontWeight', 'bold', 'HorizontalAlignment', 'right', ...
    'VerticalAlignment', 'top');
handles.flowMarker = plot(axFlow, tMyr(1), Qcool(1), 'o', ...
    'MarkerEdgeColor', [0.10 0.10 0.10], ...
    'MarkerFaceColor', [1.00 0.85 0.15], ...
    'MarkerSize', 8, 'Visible', 'off');
hold(axFlow, 'off');
set(axFlow, 'XScale', 'log', 'YScale', 'log');
ylim(axFlow, yl);
xlabel(axFlow, 'Time since impact (Myr)');
ylabel(axFlow, 'Surface heat flow Q (TW)');
title(axFlow, sprintf('Surface heat flow, %s (purple: %.0f TW today, green: Earth''s age)', ...
    params.modelTex, Qt));
StyleAxes(axFlow);

% Only the globe should rotate when dragged.
setAllowAxesRotate(rotate3d(ancestor(tab, 'figure')), [axProfile, axFlow], false);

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
        titleText = sprintf('%s   t = %s Myr: proto-Earth before the impact (illustrative)', ...
            params.modelTex, FormatMyr(tMyr));
        stateText = 'proto-Earth: cold surface, warm interior, ~4000 K core';
    case 2
        titleText = sprintf('%s   t = 0: MOON-FORMING IMPACT', params.modelTex);
        stateText = sprintf('impact: mantle melts to %.0f K, core-mantle boundary held at %.0f K', ...
            params.T_0, params.T_c);
    case 4
        titleText = sprintf(['Earth today (%.1f Gyr): present-day surface and ', ...
            'approximate present-day interior'], params.targetAgeMyr / 1000);
        stateText = 'Earth today (real present-day interior, approximate)';
    otherwise
        titleText = sprintf(['%s   t = %s Myr after the impact: cooling  ', ...
            '(outer %d km stretched over the outer half of the radius)'], ...
            params.modelTex, FormatMyr(tMyr), round(params.displayDepthKm));
        if model.Q(k) > params.Qtarget
            stateText = sprintf('cooling, surface heat flow %.1f TW (today %.0f \x00B1 %.0f TW)', ...
                model.Q(k), params.Qtarget, params.Qtol);
        else
            stateText = sprintf('surface heat flow %.1f TW: below today''s %.0f TW', ...
                model.Q(k), params.Qtarget);
        end
end
isPause = ~isempty(model.pauseFrame) && k == model.pauseFrame;
if isPause
    titleText = sprintf('%s   t = %s Myr: PAUSED AT %.1f TW  |  %s', params.modelTex, ...
        FormatMyr(tMyr), model.Q(k), model.status.endNote);
elseif isempty(model.pauseFrame) && k == model.lastCoolFrame
    titleText = sprintf('%s   t = %s Myr: %s', params.modelTex, FormatMyr(tMyr), model.status.endNote);
elseif isLast
    titleText = sprintf('Earth today (%.1f Gyr)  |  %s', ...
        params.targetAgeMyr / 1000, model.status.endNote);
end
set(h.sphereTitle, 'String', titleText);

% Profiles
set(h.profileLine, 'XData', Tk, 'YData', model.depths / 1e3);
if phase == 3
    t = tMyr * model.secondsPerMyr;
    halfSpace = params.T_s + (params.T_0 - params.T_s) * ...
        erf(model.depths / (2 * sqrt(params.kappa * t)));
    halfSpace(model.depths > params.R - params.r_c) = NaN;   % mantle only
    set(h.flowMarker, 'Visible', 'on', 'XData', tMyr, 'YData', model.Q(k));
else
    halfSpace = nan(size(model.depths));
    set(h.flowMarker, 'Visible', 'off');
end
set(h.halfSpaceLine, 'XData', halfSpace, 'YData', model.depths / 1e3);

% Verdict: shown from the 46 TW frame onward
banners = [h.sphereBanner, h.profileBanner];
if k >= model.verdictFrame
    set(banners, 'String', model.status.message, 'BackgroundColor', model.status.color);
    if phase == 4
        clockText = sprintf('Earth today (%.1f Gyr)', params.targetAgeMyr / 1000);
    else
        clockText = sprintf('t = %s Myr', FormatMyr(tMyr));
    end
    if isPause && ~isLast
        clockText = sprintf('PAUSED at %.1f TW (press Play to continue to %.1f Gyr), %s', ...
            model.Q(k), max(params.targetAgeMyr, model.status.endMyr) / 1000, clockText);
    end
    set(app.infoText, 'String', sprintf('[%s] %s | %s', params.modelPlain, clockText, ...
        model.status.message), 'ForegroundColor', model.status.color);
else
    set(banners, 'String', sprintf(['Does the surface heat flow reach %.0f TW at ', ...
        '~%.1f Gyr? Play to find out (it pauses at %.0f TW).'], params.Qtarget, ...
        params.targetAgeMyr / 1000, params.Qtarget), ...
        'BackgroundColor', [0.25 0.25 0.25]);
    set(app.infoText, 'String', sprintf('[%s] t = %s Myr | %s', params.modelPlain, ...
        FormatMyr(tMyr), stateText), 'ForegroundColor', [0.12 0.12 0.12]);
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
% Timer callback: step forward one frame; pause on the 46 TW frame and
% stop at the end.

if ~ishandle(fig)
    return;
end
app = guidata(fig);
if app.frame >= numel(app.model.tMyr)
    stop(app.playTimer);
    set(app.playButton, 'Value', 0, 'String', 'Play');
    return;
end
next = app.frame + 1;
ShowFrame(fig, next);
if ~isempty(app.model.pauseFrame) && next == app.model.pauseFrame
    stop(app.playTimer);                      % auto-pause exactly on 46 TW
    set(app.playButton, 'Value', 0, 'String', 'Play');
end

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