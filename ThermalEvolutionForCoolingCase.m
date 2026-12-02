%%  Thermal evolution heat map for a cooling core

close all
clear
clc

params.T_0 = 7000;        % initial temperature (K)
params.fluxModes = 500;   % modes for Q(t) and the 46 TW pause
ThermalEvolutionCoolingCore_Treff(params);

function ThermalEvolutionCoolingCore_Treff(params)
if nargin < 1
    params = struct();
end
params = FillDefaults(params);
params = BuildModel(params);
params.Tmax = max([params.T_0, params.T_c, params.preCMBT, ...
    max(TodayField(params, linspace(0, params.R, 200)))]);
if params.verifyCoefficients
    VerifyAgainstYourFunctions(params);
end

model.secondsPerMyr = 1e6 * 365.25 * 24 * 3600;
spm = model.secondsPerMyr;
u = linspace(0, 1, params.numDepths).';
model.depths = (params.R - 1) * u.^3;
model.status = AssessAge(params, spm);
PrintSummary(params, model.status);

nPre = params.numPreFrames;
nImp = params.numImpactFrames;
nCool = params.numCoolFrames;
nToday = params.numTodayFrames;

preT = linspace(-params.preImpactMyr, 0, nPre + 1);
preT(end) = [];
impP = linspace(0, 1, nImp);
coolT = logspace(log10(params.tMinMyr), log10(model.status.endMyr), nCool);
coolT(end) = model.status.endMyr;
if model.status.hit46
    [~, j] = min(abs(log(coolT) - log(model.status.stopMyr)));
    coolT(j) = model.status.stopMyr;
    model.pauseFrame = nPre + nImp + j;
else
    model.pauseFrame = [];
end
todayQ = linspace(0, 1, nToday);
todayT = exp((1 - todayQ) * log(model.status.endMyr) + todayQ * log(params.targetAgeMyr));

model.tMyr = [preT, zeros(1, nImp), coolT, todayT];
model.phase = [ones(1, nPre), 2 * ones(1, nImp), 3 * ones(1, nCool), 4 * ones(1, nToday)];
model.progress = [zeros(1, nPre), impP, ones(1, nCool), todayQ];
model.lastCoolFrame = nPre + nImp + nCool;
if isempty(model.pauseFrame)
    model.verdictFrame = model.lastCoolFrame;
else
    model.verdictFrame = model.pauseFrame;
end

Tpre = PreImpactField(params, model.depths);
Tinit = InitialField(params, model.depths);
Tcool = TemperatureField(params, model.depths, coolT * spm);
Ttoday = TodayField(params, model.depths);
model.T = [repmat(Tpre, 1, nPre), ...
           Tpre + (Tinit - Tpre) * min(1, impP / 0.5), ...
           Tcool, ...
           Tcool(:, end) + (Ttoday - Tcool(:, end)) * todayQ];
model.Q = [nan(1, nPre + nImp), SurfaceHeatFlow(params, coolT * spm), nan(1, nToday)];
if isempty(params.colorMaxK)
    params.Tmax = max(params.Tmax, 1.2 * params.T_0);
else
    params.Tmax = params.colorMaxK;
end
params.TpeakModel = max(model.T(:));
numFrames = numel(model.tMyr);

fig = figure('Name', ['Thermal Evolution Heat Map: ', params.modelPlain], ...
    'NumberTitle', 'off', ...
    'Color', 'w', ...
    'MenuBar', 'none', ...
    'ToolBar', 'figure', ...
    'Position', [60, 60, 1300, 820], ...
    'CloseRequestFcn', @(src, ~) CloseHeatMap(src));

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
    addlistener(timeSlider, 'ContinuousValueChange', ...
        @(src, ~) ShowFrame(fig, get(src, 'Value')));
catch
end

spherePanel = uipanel('Parent', fig, ...
    'Units', 'normalized', ...
    'Position', [0.02, 0.03, 0.96, 0.82], ...
    'BackgroundColor', [0 0 0], ...
    'BorderType', 'none');

handles = BuildSphereTab(spherePanel, params);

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

function params = ModelVariant(params)
z = params.r_s - params.r_c;
params.Ra = (params.rho * params.g * params.a_v * (params.T_c - params.T_s) * z^3) / ...
    (params.mu * params.k);
params.Nu = 0.225 * params.Ra^(1/3);
params.modelPlain = sprintf('T_reff, cooling core (effective diffusivity, Nu = %.0f)', params.Nu);
params.modelTex = 'T_{r,eff}';
params.kappa = params.Nu * params.k;
params.conductivity = params.rho * params.c * params.kappa;
end

function T = TemperatureField(params, depths, times)
r = params.R - depths(:);
Tcore = CoreTemperature(params, times);
T = repmat(Tcore, numel(r), 1);
inMantle = r >= params.r_c;
rm = r(inMantle);
N = params.numModes;
A = ModeAmplitudes(params, times, N);
spatial = sin((rm - params.r_s) * params.s(1:N)) ./ rm;
T(inMantle, :) = SteadyState(params, rm, Tcore) + spatial * A;
end
function Tcore = CoreTemperature(params, times)
Tcore = params.T_m + (params.T_0 - params.T_m) * exp(-params.gam * times(:).');
end
function T = SteadyState(params, r, Tcore)
T = params.T_s + params.r_c^2 * (params.B / params.conductivity) * ...
    (Tcore - params.T_m) .* (1 ./ r(:) - 1 / params.r_s);
end
function Q = SurfaceHeatFlow(params, times)
N = params.fluxModes;
A = ModeAmplitudes(params, times, N);
Tcore = CoreTemperature(params, times);
Q = (params.A_c * params.B * (Tcore - params.T_m) ...
    - 4 * pi * params.conductivity * params.r_s * sum(params.s(1:N).' .* A, 1)) / 1e12;
Q = reshape(Q, size(times));
end
function A = ModeAmplitudes(params, times, N)
t = times(:).';
b = params.kappa * params.s(1:N).'.^2;
A = params.phi(1:N).' .* exp(-b * t);
for j = 1:numel(params.isoNames)
    A = A + params.qIso(j, 1:N).' .* SourceResponse(params.aIso(j), b, t);
end
A = A + params.qCore(1:N).' .* SourceResponse(params.gam, b, t);
end
function S = SourceResponse(a, b, t)
x = (b - a) * t;
f = -expm1(-x) ./ x;
f(x == 0) = 1;
S = exp(-a * t) .* t .* f;
end
function s = EigenValues(params, N)
d = params.r_c - params.r_s;
L = -d;
beta = 1 / params.r_c;
f = @(m) m .* cos(m * d) - beta * sin(m * d);
n = 1:N;
lo = ((n - 0.5) * pi + 1e-9) / L;
hi = n * pi / L;
flo = f(lo);
for it = 1:200
    mid = 0.5 * (lo + hi);
    fm = f(mid);
    same = sign(fm) == sign(flo);
    lo(same) = mid(same);
    flo(same) = fm(same);
    hi(~same) = mid(~same);
end
s = 0.5 * (lo + hi);
end
function params = BuildModel(params)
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
    params.fluxModes = params.nmax;
end
params.fluxModes = round(params.fluxModes);
params.R = params.r_s;
params.coreRadius = params.r_c;
params.V = 4/3 * pi * (params.r_s^3 - params.r_c^3);
params.rho = params.M / params.V;
params.A_c = 4 * pi * params.r_c^2;
params.gam = params.B * params.A_c / (params.M_c * params.c_c);
params = ModelVariant(params);

N = max(params.numModes, params.fluxModes);
s = EigenValues(params, N);
params.s = s;
d = params.r_c - params.r_s;
L = -d;
Nn = L/2 - sin(2 * s * L) ./ (4 * s);
I0 = (params.r_s * cos(s * d) - params.r_s + d * cos(s * d)) ./ s - sin(s * d) ./ s.^2;
I1 = (sin(s * d) ./ s.^2 - d * cos(s * d) ./ s) / params.r_s;
BK = params.B / params.conductivity;
params.phi = ((params.T_0 - params.T_s) * I0 - params.r_c^2 * BK * (params.T_0 - params.T_m) * I1) ./ Nn;
params.isoNames = fieldnames(params.heatW);
numIso = numel(params.isoNames);
params.qIso = zeros(numIso, N);
params.aIso = zeros(numIso, 1);
for j = 1:numIso
    iso = params.isoNames{j};
    H = params.heatW.(iso) / (params.M * params.c);
    params.qIso(j, :) = H * I0 ./ Nn;
    params.aIso(j) = params.decay.(iso);
end
params.qCore = params.gam * (params.T_0 - params.T_m) * params.r_c^2 * BK * I1 ./ Nn;
end
function model = ModelDefaults()
model.nmax = 500;
model.r_c = 3.485e6;
model.r_s = 6.371e6;
model.T_c = 4100;
model.T_s = 288;
model.T_0 = 7000;
model.c = 1250;
model.M = 4.0312e24;
model.k = 1e-6;
model.a_v = 3e-5;
model.g = 10;
model.mu = 1e21;
model.T_m = 2692;
model.B = 5.0e-5;
model.M_c = 1.94e24;
model.c_c = 840;
model.decay.Th_232 = 1.56e-18;
model.decay.U_235 = 31.223e-18;
model.decay.U_238 = 4.916e-18;
model.decay.K_40 = 17.40e-18;
model.heatW.Th_232 = 9.9e12;
model.heatW.U_235 = 29.1e12;
model.heatW.U_238 = 15.3e12;
model.heatW.K_40 = 40.6e12;
end
function P = ReadParametersFile(fileName)
P = struct();
if isempty(fileName) || exist(fileName, 'file') ~= 2
    warning('ThermalEvolutionHeatMap:noParameters', ...
        '%s not found on the path: using the built-in copy of its values.', fileName);
    return;
end
try
    S = RunScript(fileName);
catch err
    warning('ThermalEvolutionHeatMap:badParameters', ...
        'Could not run %s (%s): using the built-in copy of its values.', fileName, err.message);
    return;
end
scalars = {'nmax', 'r_c', 'r_s', 'T_c', 'T_s', 'T_0', 'c', 'M', 'k', 'a_v', 'g', 'mu', ...
    'T_m', 'B', 'M_c', 'c_c'};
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
        P.heatW.(iso{j}) = v(ceil(numel(v) / 2));
    end
end
end
function S = RunScript(fileName_)
run(fileName_);
names_ = setdiff(who, {'fileName_'});
S = struct();
for i_ = 1:numel(names_)
    S.(names_{i_}) = eval(names_{i_});
end
end
function VerifyAgainstYourFunctions(params)
try
    n = min(20, params.numModes);
    sRef = eigen_robin(params.r_c, params.r_s, 0, 1, n);
    [phiRef, qRef, qcoreRef] = CoolingCoefficients(sRef, params.conductivity);
    errS = max(abs(sRef - params.s(1:n)) ./ sRef);
    errPhi = max(abs(phiRef - params.phi(1:n)) ./ abs(params.phi(1:n)));
    errQ = 0;
    for j = 1:numel(params.isoNames)
        qs = qRef.(params.isoNames{j});
        errQ = max(errQ, max(abs(qs - params.qIso(j, 1:n)) ./ abs(params.qIso(j, 1:n))));
    end
    errC = max(abs(qcoreRef - params.qCore(1:n)) ./ abs(params.qCore(1:n)));
    fprintf(['Check against eigen_robin.m / CoolingCoefficients.m (modes 1-%d): ', ...
        'max relative difference s %.1e, phi %.1e, q %.1e, qcore %.1e\n'], ...
        n, errS, errPhi, errQ, errC);
catch err
    warning('ThermalEvolutionHeatMap:verify', 'Could not run the check: %s', err.message);
end
end
function T = InitialField(params, depths)
T = params.T_0 * ones(numel(depths), 1);
T(depths == 0) = params.T_s;
end
function T = TodayField(params, depths)
depthKm = [0, 50, 410, 660, 2800, 2886, 5151, 6371];
Tabs    = [288, 1646, 1839, 1994, 2587, 4000, 5500, 5600];
T = interp1(depthKm * 1e3, Tabs, depths(:), 'linear', 'extrap');
T = max(T, params.T_s);
end
function T = PreImpactField(params, depths)
dCMB = params.R - params.coreRadius;
frac = min(depths(:) / dCMB, 1);
T = params.preSurfaceT + frac * (params.preCMBT - params.preSurfaceT);
end

function params = FillDefaults(params)
defaults.parametersFile = 'Parameters.m';
defaults.Qtarget = 46;
defaults.Qtol = 3;
defaults.targetAgeMyr = 4500;
defaults.numModes = 4000;
defaults.fluxModes = [];
defaults.numDepths = 400;
defaults.tMinMyr = 0.1;
defaults.tMaxMyr = 10000;
defaults.verifyCoefficients = false;
defaults.colorMaxK = [];
defaults.colorScale = 'log';
defaults.preSurfaceT = 288;
defaults.preCMBT = 4000;
defaults.preImpactMyr = 5;
defaults.numPreFrames = 40;
defaults.numImpactFrames = 45;
defaults.numCoolFrames = 220;
defaults.numTodayFrames = 45;
defaults.moltenFullMyr = 2;
defaults.moltenEndMyr = 20;
defaults.impactDir = [1, -0.45, 0.35];
defaults.impactorRadius = 0.5;
defaults.impactorStartDist = 2.6;
defaults.displayDepthKm = 2886;
defaults.frameDelay = 0.05;

names = fieldnames(defaults);
for k = 1:numel(names)
    if ~isfield(params, names{k})
        params.(names{k}) = defaults.(names{k});
    end
end
end
function status = AssessAge(params, spm)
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
    status.ageText = sprintf('< %s', FormatMyr(params.tMinMyr));
    status.stopMyr = params.tMinMyr;
    status.endMyr = target;
elseif isempty(i)
    status.hit46 = false;
    status.ageText = sprintf('> %.0f Myr', tSearch);
    status.endMyr = target;
else
    f = @(t) SurfaceHeatFlow(params, t) - Qt;
    tStop = fzero(f, tScan([i, i + 1]), optimset('TolX', eps));
    status.ageMyr = tStop / spm;
    status.ageText = sprintf('%.2f Gyr', status.ageMyr / 1000);
    status.stopMyr = status.ageMyr;
    status.endMyr = max(target, status.ageMyr);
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
    status.message = sprintf(['THE MODEL NEVER REACHES %.0f TW within %.0f Gyr: at %.1f Gyr ', ...
        'the surface heat flow is still %.1f TW.'], Qt, tSearch / 1000, targetGyr, status.Q45);
    status.endNote = sprintf('Never falls to %.0f TW (%.0f TW at %.1f Gyr)', ...
        Qt, status.Q45, targetGyr);
end
end
function PrintSummary(params, status)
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
spm = 1e6 * 365.25 * 24 * 3600;
Tcore45 = CoreTemperature(params, params.targetAgeMyr * spm);
fprintf('  Q at %.1f Gyr: %.1f TW\n', params.targetAgeMyr / 1000, status.Q45);
fprintf(['  core: e-folding time %.2f Gyr; at %.1f Gyr T_core = %.0f K and the ', ...
    'CMB heat flow is %.1f TW\n'], 1 / params.gam / spm / 1000, params.targetAgeMyr / 1000, ...
    Tcore45, params.A_c * params.B * (Tcore45 - params.T_m) / 1e12);
fprintf('  %s\n\n', status.message);
end
function label = FormatMyr(tMyr)
a = abs(tMyr);
if a >= 1000
    label = sprintf('%.2f Gyr', tMyr / 1000);
elseif a < 10
    label = sprintf('%.2f Myr', tMyr);
elseif a < 100
    label = sprintf('%.1f Myr', tMyr);
else
    label = sprintf('%.0f Myr', tMyr);
end
end
function C = ColorValue(params, T)
if strcmpi(params.colorScale, 'log')
    C = log(max(T, params.T_s));
else
    C = T;
end
end
function cmap = CoolToHotMap(n)
if nargin < 1
    n = 256;
end
anchors = [0.34 0.32 0.32;
           0.50 0.16 0.12;
           0.82 0.22 0.06;
           0.97 0.52 0.10;
           1.00 0.84 0.32;
           1.00 0.98 0.86];
x = linspace(0, 1, size(anchors, 1));
xi = linspace(0, 1, n);
cmap = [interp1(x, anchors(:, 1), xi).', ...
        interp1(x, anchors(:, 2), xi).', ...
        interp1(x, anchors(:, 3), xi).'];
end
function m = MoltenFraction(params, phase, tMyr, p)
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
axStars = axes('Parent', tab, 'Units', 'normalized', 'Position', [0, 0, 1, 1], ...
    'Color', [0.00 0.00 0.03], 'XLim', [0, 1], 'YLim', [0, 1], ...
    'XTick', [], 'YTick', [], 'XColor', 'none', 'YColor', 'none', 'HitTest', 'off');
hold(axStars, 'on');
stream = RandStream('mt19937ar', 'Seed', 7);
numStars = 400;
brightness = 0.45 + 0.55 * rand(stream, numStars, 1);
scatter(axStars, rand(stream, numStars, 1), rand(stream, numStars, 1), ...
    1 + 8 * rand(stream, numStars, 1).^4, brightness * [1 1 1], 'filled', 'HitTest', 'off');
hold(axStars, 'off');

ax = axes('Parent', tab, 'Units', 'normalized', 'Position', [0.05, 0.10, 0.80, 0.84], ...
    'Color', 'none');
hold(ax, 'on');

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

rho = linspace(0, 1, 160).';
theta = linspace(0, pi, 90);
handles.faceDepths = DisplayRadiusToDepth(rho, params);
for k = 1:2
    phi0 = (k - 1) * pi / 2;
    X = rho * sin(theta) * cos(phi0);
    Y = rho * sin(theta) * sin(phi0);
    Z = rho * cos(theta);
    handles.faces(k) = surf(ax, X, Y, Z, ColorValue(params, params.T_s * ones(size(X))), ...
        'EdgeColor', 'none', 'FaceColor', 'interp', 'FaceLighting', 'none');
    plot3(ax, 0.5 * sin(theta) * cos(phi0), 0.5 * sin(theta) * sin(phi0), ...
        0.5 * cos(theta), '--', 'Color', [0.12 0.12 0.12], 'LineWidth', 1.0);
end

rhoCore = DepthToDisplayRadius(params.R - params.coreRadius, params);
[xc, yc, zc] = sphere(60);
handles.coreSphere = surf(ax, rhoCore * xc, rhoCore * yc, rhoCore * zc, ColorValue(params, params.T_s * ones(size(xc))), ...
    'EdgeColor', 'none', 'FaceColor', 'interp', ...
    'FaceLighting', 'gouraud', 'AmbientStrength', 0.65, ...
    'DiffuseStrength', 0.55, 'SpecularStrength', 0.35, 'SpecularExponent', 15);

handles.layerLabels = AddLayerLabels(ax, rhoCore);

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
dirs(flip, :) = -dirs(flip, :);
speeds = 0.4 + 1.8 * rand(debrisStream, numDebris, 1);
handles.debrisVel = dirs .* speeds;
r = rand(debrisStream, numDebris, 1);
debrisColors = [ones(numDebris, 1), 0.30 + 0.55 * r, 0.05 + 0.15 * r];
handles.debris = scatter3(ax, nan(numDebris, 1), nan(numDebris, 1), nan(numDebris, 1), ...
    6 + 18 * rand(debrisStream, numDebris, 1), debrisColors, 'filled', ...
    'Clipping', 'off', 'Visible', 'off');

light(ax, 'Position', [2, 0.6, 1.2], 'Style', 'infinite');
hold(ax, 'off');

set(ax, 'DataAspectRatio', [1 1 1], ...
    'XLim', [-1.8, 1.8], 'YLim', [-1.8, 1.8], 'ZLim', [-1.8, 1.8]);
axis(ax, 'off');
view(ax, 135, 22);
camva(ax, camva(ax));
colormap(ax, CoolToHotMap(256));
caxis(ax, ColorValue(params, [params.T_s, params.Tmax]));
cb = colorbar(ax);
set(cb, 'Color', [0.90 0.90 0.90]);
cbText = 'Temperature (K):  grey = cool rock,  red \rightarrow yellow \rightarrow white = hotter  (ball = core, cooling toward T_m)';
if params.TpeakModel > params.Tmax
    cbText = sprintf('%s;  white = %.0f K or hotter (peak %.0f K)', cbText, params.Tmax, params.TpeakModel);
end
if strcmpi(params.colorScale, 'log')
    ticksK = [300 500 1000 2000 3000 5000 8000 12000 20000];
    ticksK = ticksK(ticksK >= params.T_s & ticksK <= params.Tmax);
    set(cb, 'Ticks', ColorValue(params, ticksK), ...
        'TickLabels', arrayfun(@(v) sprintf('%d', v), ticksK, 'UniformOutput', false));
    cbText = [cbText, '  (log scale)'];
end
ylabel(cb, cbText);

rotator = rotate3d(ax);
setAllowAxesRotate(rotator, axStars, false);
set(rotator, 'Enable', 'on');

handles.axSphere = ax;
handles.sphereTitle = title(ax, '', 'Color', [0.92 0.92 0.92]);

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
toCamera = [0.66, 0.66, 0.37];

surfacePt = [cosd(30) * cosd(110), cosd(30) * sind(110), sind(30)];
mantlePt = 0.70 * [0, sind(70), cosd(70)];
corePt = rhoCore * toCamera / norm(toCamera);

spec = {
    'Surface',         surfacePt, [-1.10, 1.10,  0.95], 'left'
    'Mantle',          mantlePt,  [ 0.30, 1.90, -0.15], 'left'
    'Core',            corePt,    [ 2.02, -0.04, -0.30], 'right'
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
[xu, yu, zu] = h.unitSphere{:};
c = h.impactDir;
rImp = params.impactorRadius;

switch phase
    case 1
        s = (tMyr + params.preImpactMyr) / params.preImpactMyr;
        D = params.impactorStartDist + (1 + rImp - params.impactorStartDist) * s^2;
        set(h.impactor, 'Visible', 'on', ...
            'XData', rImp * xu + D * c(1), 'YData', rImp * yu + D * c(2), ...
            'ZData', rImp * zu + D * c(3));
        set(h.flash, 'Visible', 'off');
        set(h.debris, 'Visible', 'off');

    case 2
        pe = 1 - (1 - p)^2;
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

    otherwise
        set(h.impactor, 'Visible', 'off');
        set(h.flash, 'Visible', 'off');
        set(h.debris, 'Visible', 'off');
end
end
function [lonDeg, latDeg, rgb, elevKeep] = EarthTexture()
try
    S = load('topo.mat', 'topo');
    elev = double(S.topo);
catch
    elev = [];
end

latCenters = (-89.5:1:89.5).';
lonCenters = 0.5:1:359.5;

if isempty(elev)
    elev = -3000 * ones(180, 360);
end

if mean(elev(end, :)) > mean(elev(1, :))
    elev = flipud(elev);
end

keep = lonCenters > 90;
elevKeep = elev(:, keep);
elevKeep = [elevKeep(:, 1), elevKeep, elevKeep(:, end)];
elevKeep = [elevKeep(1, :); elevKeep; elevKeep(end, :)];
lonDeg = [90, lonCenters(keep), 360];
latDeg = [-90; latCenters; 90];

[~, LAT] = meshgrid(lonDeg, latDeg);
rgb = zeros([size(elevKeep), 3]);

shallow = [0.20 0.48 0.78];
deep = [0.02 0.09 0.32];
oceanMix = min(max(-elevKeep / 6000, 0), 1);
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

ice = (elevKeep >= 0 & abs(LAT) > 65) | abs(LAT) > 78;
iceColor = [0.93 0.95 0.98];
for ch = 1:3
    channel = rgb(:, :, ch);
    channel(ice) = iceColor(ch);
    rgb(:, :, ch) = channel;
end
end
function rgb = MagmaTexture(elev)
bright = [1.00 0.80 0.25];
hot = [0.95 0.30 0.05];
v = 0.5 + 0.5 * sin(elev / 650);
crack = max(0, 1 - abs(sin(elev / 1100)) / 0.12);
rgb = zeros([size(elev), 3]);
for ch = 1:3
    channel = (1 - v) * hot(ch) + v * bright(ch);
    rgb(:, :, ch) = channel .* (1 - 0.7 * crack);
end
end
function rgb = ProtoEarthTexture(lonDeg, latDeg, elev)
[LON, LAT] = meshgrid(lonDeg, latDeg);
rock = [0.36 0.33 0.31];
dust = [0.52 0.43 0.35];
v = 0.5 + 0.5 * sin(elev / 900 + 2 * sind(3 * LON) .* cosd(2 * LAT));
base = cat(3, (1 - v) * rock(1) + v * dust(1), ...
              (1 - v) * rock(2) + v * dust(2), ...
              (1 - v) * rock(3) + v * dust(3));

stream = RandStream('mt19937ar', 'Seed', 3);
numCraters = 70;
cLat = asind(2 * rand(stream, numCraters, 1) - 1);
cLon = 90 + 270 * rand(stream, numCraters, 1);
cRad = 2 + 9 * rand(stream, numCraters, 1).^2;
shade = ones(size(LAT));
for k = 1:numCraters
    cosAng = sind(LAT) * sind(cLat(k)) + cosd(LAT) .* cosd(cLat(k)) .* cosd(LON - cLon(k));
    ang = acosd(min(max(cosAng, -1), 1)) / cRad(k);
    floorDark = 1 - 0.35 * (ang < 0.85);
    rimLight = 1 + 0.30 * exp(-((ang - 1) / 0.12).^2);
    shade = shade .* floorDark .* rimLight;
end
rgb = min(base .* shade, 1);

crack = max(0, 1 - abs(sin(elev / 1300)) / 0.06);
glow = [0.85 0.30 0.08];
for ch = 1:3
    rgb(:, :, ch) = (1 - 0.6 * crack) .* rgb(:, :, ch) + 0.6 * crack * glow(ch);
end
end
function rgb = HadeanTexture(elev)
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
dDisp = params.displayDepthKm * 1e3;
if depth <= dDisp
    rho = 1 - depth / (2 * dDisp);
else
    rho = 0.5 * (params.R - depth) / (params.R - dDisp);
end
end
function depths = DisplayRadiusToDepth(rho, params)
d = params.displayDepthKm * 1e3;
depths = zeros(size(rho));
outer = rho >= 0.5;
depths(outer) = (1 - rho(outer)) * 2 * d;
depths(~outer) = params.R - (rho(~outer) / 0.5) * (params.R - d);
end
function ShowFrame(fig, k)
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

Tface = interp1(model.depths, Tk, h.faceDepths, 'linear', 'extrap');
for j = 1:2
    set(h.faces(j), 'CData', repmat(ColorValue(params, Tface), 1, size(get(h.faces(j), 'ZData'), 2)));
end

inCore = (params.R - model.depths) < params.coreRadius;
set(h.coreSphere, 'CData', ColorValue(params, mean(Tk(inCore))) * ones(size(get(h.coreSphere, 'ZData'))));

m = MoltenFraction(params, phase, tMyr, p);
switch phase
    case {1, 2}
        solidRGB = h.protoRGB;
        solidGlow = [0.70 0.52 0.38];
    case 3
        solidRGB = h.hadeanRGB;
        solidGlow = [0.62 0.64 0.72];
    otherwise
        q = p;
        solidRGB = (1 - q) * h.hadeanRGB + q * h.earthRGB;
        solidGlow = (1 - q) * [0.62 0.64 0.72] + q * [0.35 0.62 1.00];
        m = 0;
end
set(h.outer, 'CData', (1 - m) * solidRGB + m * h.magmaRGB);
glowColor = (1 - m) * solidGlow + m * [1.00 0.45 0.10];
if phase == 2
    glowBoost = 1 + 5 * (1 - p);
else
    glowBoost = 1;
end
for j = 1:numel(h.glow)
    set(h.glow(j), 'FaceColor', glowColor, 'FaceAlpha', min(1, glowBoost * h.glowAlpha(j)));
end

UpdateImpactScene(h, params, phase, tMyr, p);

switch phase
    case 1
        titleText = sprintf('%s   t = %s: proto-Earth before the impact (illustrative)', ...
            params.modelTex, FormatMyr(tMyr));
        stateText = 'proto-Earth: cold surface, warm interior, ~4000 K core';
    case 2
        titleText = sprintf('%s   t = 0: MOON-FORMING IMPACT', params.modelTex);
        stateText = sprintf(['impact: mantle and core start at %.0f K; the core then ', ...
            'cools toward %.0f K'], params.T_0, params.T_m);
    case 4
        titleText = sprintf(['Earth today (%.1f Gyr): present-day surface and ', ...
            'approximate present-day interior'], params.targetAgeMyr / 1000);
        stateText = 'Earth today (real present-day interior, approximate)';
    otherwise
        titleText = sprintf(['%s   t = %s after the impact: cooling  ', ...
            '(outer %d km stretched over the outer half of the radius)'], ...
            params.modelTex, FormatMyr(tMyr), round(params.displayDepthKm));
        TcoreNow = CoreTemperature(params, tMyr * model.secondsPerMyr);
        if model.Q(k) > params.Qtarget
            stateText = sprintf(['cooling, surface heat flow %.1f TW (today %.0f \x00B1 %.0f TW), ', ...
                'core %.0f K'], model.Q(k), params.Qtarget, params.Qtol, TcoreNow);
        else
            stateText = sprintf('surface heat flow %.1f TW: below today''s %.0f TW, core %.0f K', ...
                model.Q(k), params.Qtarget, TcoreNow);
        end
end
isPause = ~isempty(model.pauseFrame) && k == model.pauseFrame;
if isPause
    titleText = sprintf('%s   t = %s: PAUSED AT %.1f TW  |  %s', params.modelTex, ...
        FormatMyr(tMyr), model.Q(k), model.status.endNote);
elseif isempty(model.pauseFrame) && k == model.lastCoolFrame
    titleText = sprintf('%s   t = %s: %s', params.modelTex, FormatMyr(tMyr), model.status.endNote);
elseif isLast
    titleText = sprintf('Earth today (%.1f Gyr)  |  %s', ...
        params.targetAgeMyr / 1000, model.status.endNote);
end
set(h.sphereTitle, 'String', titleText);

banners = h.sphereBanner;
if k >= model.verdictFrame
    set(banners, 'String', model.status.message, 'BackgroundColor', model.status.color);
    if phase == 4
        clockText = sprintf('Earth today (%.1f Gyr)', params.targetAgeMyr / 1000);
    else
        clockText = sprintf('t = %s', FormatMyr(tMyr));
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
    set(app.infoText, 'String', sprintf('[%s] t = %s | %s', params.modelPlain, ...
        FormatMyr(tMyr), stateText), 'ForegroundColor', [0.12 0.12 0.12]);
end

set(app.timeSlider, 'Value', k);
drawnow limitrate;
end
function TogglePlay(fig, button)
app = guidata(fig);
if get(button, 'Value')
    set(button, 'String', 'Pause');
    if app.frame >= numel(app.model.tMyr)
        ShowFrame(fig, 1);
    end
    start(app.playTimer);
else
    set(button, 'String', 'Play');
    stop(app.playTimer);
end
end
function AdvanceFrame(fig)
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
    stop(app.playTimer);
    set(app.playButton, 'Value', 0, 'String', 'Play');
end
end
function CloseHeatMap(fig)
app = guidata(fig);
if isstruct(app) && isfield(app, 'playTimer') && isvalid(app.playTimer)
    stop(app.playTimer);
    delete(app.playTimer);
end
delete(fig);
end