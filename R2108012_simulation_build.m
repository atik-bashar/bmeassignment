% =========================================================================
% R2108012_simulation_build.m  -  Simulink model of the Pan-Tompkins chain
% Atik, Roll 2108012, MTE 4209 (c)
%
% One click: prepares the input, BUILDS R2108012_simulation.slx, runs it,
% checks it against MATLAB filter() and saves figures (600 dpi, Times).
% Block choice:  IIR stages -> Discrete Filter,  FIR stages -> Discrete FIR
% Filter,  squaring -> Product block (u x u).
% Needs MATLAB + Simulink and 100.dat in this folder (or ./data).
% =========================================================================
clear; clc; close all;
fs0 = 360;  fs = 200;  Ts = 1/fs;  tStart = 1500;  tLen = 300;
mdl = 'R2108012_simulation';
figDir = fullfile(pwd, 'figures');  if exist(figDir, 'dir') ~= 7, mkdir(figDir); end
set(groot, 'defaultAxesFontName', 'Times New Roman', 'defaultTextFontName', 'Times New Roman');

%% 1. input: last 5 minutes of record 100, resampled to 200 Hz -------------
if exist(fullfile(pwd, '100.dat'), 'file'), dd = pwd; else, dd = fullfile(pwd, 'data'); end
fid = fopen(fullfile(dd, '100.dat'), 'r');  b = fread(fid, inf, 'uint8=>double');  fclose(fid);
b = reshape(b, 3, []).';  v = b(:,1) + mod(b(:,2), 16)*256;  v(v > 2047) = v(v > 2047) - 4096;
ecg  = (v - 1024)/200;
ecg0 = ecg(tStart*fs0 + 1 : (tStart + tLen)*fs0);
x    = resample_59(ecg0);
t    = (0:numel(x)-1)' * Ts;
ecg_in = timeseries(x, t);                       % input object for the model
save('R2108012_sim_input.mat', 'ecg_in');

%% 2. build the model ----------------------------------------------------------
if bdIsLoaded(mdl), close_system(mdl, 0); end
if exist(fullfile(pwd, [mdl '.slx']), 'file'), delete(fullfile(pwd, [mdl '.slx'])); end
new_system(mdl);  open_system(mdl);
set_param(mdl, 'Solver', 'FixedStepDiscrete', 'FixedStep', num2str(Ts), ...
          'StopTime', num2str(t(end)), 'ReturnWorkspaceOutputs', 'on');
cb = 'if exist(''R2108012_sim_input.mat'',''file''), load(''R2108012_sim_input.mat''); end';
set_param(mdl, 'PreLoadFcn', cb, 'InitFcn', cb);
try, set_param(mdl, 'DefaultBlockFontName', 'Times New Roman'); catch, end

st = num2str(Ts);
pos = @(c, r) [40 + 170*(c-1), 80 + 130*(r-1), 150 + 170*(c-1), 140 + 130*(r-1)];

add_block('simulink/Sources/From Workspace', [mdl '/ECG 200 Hz'], ...
    'VariableName', 'ecg_in', 'SampleTime', st, 'Interpolate', 'off', ...
    'OutputAfterFinalValue', 'Setting to zero', 'Position', pos(1,1));   % no extrapolation without interpolation
add_block('simulink/Discrete/Discrete Filter', [mdl '/LP  (1-z^-6)^2'], ...
    'Numerator', '[1 0 0 0 0 0 -2 0 0 0 0 0 1]/36', 'Denominator', '[1 -2 1]', ...
    'SampleTime', st, 'Position', pos(2,1));
add_block('simulink/Discrete/Discrete Filter', [mdl '/HP  32-point'], ...
    'Numerator', '[-1/32 zeros(1,15) 1 -1 zeros(1,14) 1/32]', 'Denominator', '[1 -1]', ...
    'SampleTime', st, 'Position', pos(3,1));
fir_block(mdl, 'Derivative', '[2 1 0 -1 -2]/8', st, pos(4,1));
add_block('simulink/Math Operations/Product', [mdl '/Square (u*u)'], 'Inputs', '2', 'Position', pos(5,1));
fir_block(mdl, 'MWI 150 ms', 'ones(1,30)/30', st, pos(6,1));

add_line(mdl, 'ECG 200 Hz/1',     'LP  (1-z^-6)^2/1', 'autorouting', 'on');
add_line(mdl, 'LP  (1-z^-6)^2/1', 'HP  32-point/1',   'autorouting', 'on');
add_line(mdl, 'HP  32-point/1',   'Derivative/1',     'autorouting', 'on');
add_line(mdl, 'Derivative/1',     'Square (u*u)/1',   'autorouting', 'on');
add_line(mdl, 'Derivative/1',     'Square (u*u)/2',   'autorouting', 'on');   % same signal twice
add_line(mdl, 'Square (u*u)/1',   'MWI 150 ms/1',     'autorouting', 'on');

src = {'ECG 200 Hz', 'LP  (1-z^-6)^2', 'HP  32-point', 'Derivative', 'Square (u*u)', 'MWI 150 ms'};
var = {'y_in', 'y_lp', 'y_hp', 'y_dv', 'y_sq', 'y_mw'};
for i = 1:6
    add_block('simulink/Sinks/To Workspace', [mdl '/' var{i}], 'VariableName', var{i}, ...
              'SaveFormat', 'Array', 'Position', pos(i,2) + [0 0 -20 -20]);
    add_line(mdl, [src{i} '/1'], [var{i} '/1'], 'autorouting', 'on');
end
add_block('simulink/Sinks/Scope', [mdl '/Scope'], 'NumInputPorts', '2', 'Position', [1080 60 1130 160]);
add_line(mdl, 'HP  32-point/1', 'Scope/1', 'autorouting', 'on');
add_line(mdl, 'MWI 150 ms/1',   'Scope/2', 'autorouting', 'on');
save_system(mdl);
fprintf('Saved %s.slx\n', mdl);
try, print(['-s' mdl], '-dpng', '-r300', fullfile(figDir, 'simulink_model.png')); catch, end

%% 3. simulate and verify ---------------------------------------------------------
out = sim(mdl);
Y = cellfun(@(n) out.get(n), var, 'UniformOutput', false);
n = min(cellfun(@numel, Y));
lp = filter([1 0 0 0 0 0 -2 0 0 0 0 0 1], [1 -2 1], x)/36;
hp = filter([-1/32 zeros(1,15) 1 -1 zeros(1,14) 1/32], [1 -1], lp);
dv = filter([2 1 0 -1 -2]/8, 1, hp);  sq = dv.^2;  mw = filter(ones(1,30)/30, 1, sq);
ref = {x, lp, hp, dv, sq, mw};
fprintf('\nmax |Simulink - MATLAB|\n');
for i = 2:6, fprintf('  %-5s : %.3e\n', var{i}, max(abs(Y{i}(1:n) - ref{i}(1:n)))); end

%% 4. figures -------------------------------------------------------------------------
w = t(1:n) >= 16.5 & t(1:n) < 21.5;  tt = t(1:n);
nm = {'Input ECG', 'Low-pass', 'High-pass', 'Derivative', 'Squaring (Product block)', 'Moving-window integration'};
figure('Position', [40 40 1100 820]);
for i = 1:6
    subplot(3, 2, i);  yi = Y{i}(1:n);  plot(tt(w), yi(w), 'LineWidth', 0.9);  grid on;
    title(sprintf('(%c) Simulink: %s', 'a' + i - 1, nm{i}));
    if i > 4, xlabel('Time (s)'); end
end
print(gcf, fullfile(figDir, 'simulink_stages.png'), '-dpng', '-r600');
figure('Position', [40 40 1100 330]);
plot(tt, mw(1:n), 'b', tt, Y{6}(1:n), 'r:', 'LineWidth', 1.2); grid on; xlim([16.5 21.5]);
legend('MATLAB filter()', 'Simulink'); xlabel('Time (s)'); title('MWI output: MATLAB vs Simulink');
print(gcf, fullfile(figDir, 'simulink_vs_matlab.png'), '-dpng', '-r600');

%% ---------------------------------------------------------------------------------
function fir_block(mdl, name, coef, st, p)
% Discrete FIR Filter block; falls back to Discrete Filter (den = 1) if the
% parameter name differs in an older/newer release
    try
        add_block('simulink/Discrete/Discrete FIR Filter', [mdl '/' name], ...
                  'Coefficients', coef, 'SampleTime', st, 'Position', p);
    catch
        if getSimulinkBlockHandle([mdl '/' name]) > 0, delete_block([mdl '/' name]); end
        add_block('simulink/Discrete/Discrete Filter', [mdl '/' name], ...
                  'Numerator', coef, 'Denominator', '1', 'SampleTime', st, 'Position', p);
    end
end

function y = resample_59(x)
    up = 5;  down = 9;  M = 12*down;  n = -M:M;  fc = 0.45/down;
    a = 2*fc*n;  sn = ones(size(a));  sn(a ~= 0) = sin(pi*a(a ~= 0)) ./ (pi*a(a ~= 0));
    win = 0.42 - 0.5*cos(2*pi*(n+M)/(2*M)) + 0.08*cos(4*pi*(n+M)/(2*M));
    h = 2*fc*sn .* win;  h = up*h/sum(h);
    xu = zeros(numel(x)*up, 1);  xu(1:up:end) = x;
    y = conv(xu, h(:));  y = y(M+1 : M+numel(xu));  y = y(1:down:end);
end
