% =========================================================================
% R2108012_code.m
% MTE 4209 (c) Bio-Medical Engineering, Assignment 01
% R-peak detection, heart rate and HRV with the Pan-Tompkins algorithm
%
% Student : Atik  |  Roll : 2108012  |  Dept. of Mechatronics Engineering, RUET
%
% Data    : MIT-BIH Arrhythmia Database, record 100, lead MLII,
%           last 5 minutes of the recording (1500 s - 1800 s)
%           Needed files: 100.dat, 100.atr (same folder or ./data)
%
% Program flow
%   PART A  read raw data + annotations, cut the 5-minute segment
%   PART B  Pan-Tompkins: resampling, LP, HP, derivative, squaring, MWI
%   PART C  dual adaptive thresholds, search-back, R-peak refinement
%   PART D  detection accuracy (Se, +P, DER)
%   PART E  RR, heart rate, automatic ectopic rejection (20 % rule)
%   PART F  HRV time domain + Lomb-Scargle frequency domain
%   PART G  noise robustness: 4 noise types x 5 SNR levels
%   PART H  figures (Times New Roman, 600 dpi) -> ./figures
%
% Only base MATLAB is used (no toolbox). Simulink part: see
% R2108012_simulation_build.m
% =========================================================================
clear; clc; close all;

%% ---------------- settings ------------------------------------------------
cfg.fs0    = 360;                  % MIT-BIH sampling rate (Hz)
cfg.fs     = 200;                  % Pan-Tompkins sampling rate (Hz)
cfg.tStart = 1500;                 % segment start (s)  -> minute 25
cfg.tLen   = 300;                  % segment length (s) -> 5 minutes
cfg.tol    = round(0.15*cfg.fs0);  % AAMI matching tolerance (150 ms)
cfg.beat   = [1:13 25 30 34 35 38];% MIT-BIH beat annotation codes
cfg.figDir = fullfile(pwd, 'figures');           % full path: exist() alone may find another
if exist(cfg.figDir, 'dir') ~= 7, mkdir(cfg.figDir); end   % 'figures' folder on the MATLAB path
if exist(fullfile(pwd, '100.dat'), 'file'), cfg.dataDir = pwd; else, cfg.dataDir = fullfile(pwd, 'data'); end

set(groot, 'defaultAxesFontName', 'Times New Roman', 'defaultTextFontName', 'Times New Roman', ...
           'defaultAxesFontSize', 11);
try, set(groot, 'defaultLegendFontName', 'Times New Roman'); catch, end

%% ================= PART A : data =========================================
ecgAll       = read_mitbih(fullfile(cfg.dataDir, '100.dat'));
[annS, annC] = read_ann(fullfile(cfg.dataDir, '100.atr'));

i0   = cfg.tStart * cfg.fs0;               % samples before the segment
N0   = cfg.tLen   * cfg.fs0;               % samples in the segment
ecg0 = ecgAll(i0+1 : i0+N0);               % 108000 samples, mV
t0   = (0:N0-1)' / cfg.fs0;

inSeg  = ismember(annC, cfg.beat) & annS > i0 & annS <= i0 + N0;
refPos = annS(inSeg) - i0;                 % reference beats (1-based in segment)
refTyp = annC(inSeg);                      % 1 = N, 8 = A (APC), 5 = V (PVC)
fprintf('Segment %d-%d s: %d beats (N = %d, A = %d, V = %d)\n', cfg.tStart, ...
        cfg.tStart + cfg.tLen, numel(refPos), sum(refTyp == 1), sum(refTyp == 8), sum(refTyp == 5));

%% ================= PART B + C : Pan-Tompkins ==============================
P = run_pan_tompkins(ecg0, cfg);
fprintf('Candidate peaks: %d   detected QRS: %d\n', P.nCand, numel(P.qrs));

%% ================= PART D : accuracy =====================================
[TP, FN, FP, err] = score(refPos, P.r, cfg.tol);
fprintf('TP = %d  FN = %d  FP = %d\n', TP, FN, FP);
fprintf('Se = %.2f %%   +P = %.2f %%   DER = %.2f %%\n', 100*TP/(TP+FN), 100*TP/(TP+FP), 100*(FP+FN)/numel(refPos));
fprintf('R-peak timing error = %.2f +/- %.2f ms\n', mean(err)/cfg.fs0*1000, std(err)/cfg.fs0*1000);

%% ================= PART E : RR and heart rate ============================
tR  = (P.r - 1) / cfg.fs0;                 % R-peak times (s)
RR  = diff(tR) * 1000;                     % RR intervals (ms)
tRR = tR(2:end);
HR  = 60000 ./ RR;                         % instantaneous heart rate (bpm)
fprintf('\nRR: n = %d, mean = %.1f ms, range = %.1f - %.1f ms\n', numel(RR), mean(RR), min(RR), max(RR));
fprintf('HR: average = %.1f bpm, range = %.1f - %.1f bpm\n', 60000/mean(RR), min(HR), max(HR));

% beat type of each detection (from the nearest reference annotation)
typ = zeros(size(P.r));
for i = 1:numel(P.r), [~, j] = min(abs(refPos - P.r(i))); typ(i) = refTyp(j); end
okLab  = (typ(1:end-1) == 1) & (typ(2:end) == 1);   % true N-N intervals
okAuto = ectopic_filter(RR);                         % automatic 20 % rule
fprintf('Ectopic rejection: labels remove %d intervals, 20 %% rule removes %d (missed %d, extra %d)\n', ...
        sum(~okLab), sum(~okAuto), sum(~okLab & okAuto), sum(okLab & ~okAuto));

%% ================= PART F : HRV ==========================================
Hall  = hrv_time(RR, true(size(RR)));
Hauto = hrv_time(RR, okAuto);
Hlab  = hrv_time(RR, okLab);
fprintf('\n%-10s %10s %10s %10s\n', 'HRV', 'all RR', '20% rule', 'labels');
fn_ = {'mNN', 'SDNN', 'RMSSD', 'SDSD', 'NN50', 'pNN50', 'mHR', 'sHR'};
for k = 1:numel(fn_)
    fprintf('%-10s %10.2f %10.2f %10.2f\n', fn_{k}, Hall.(fn_{k}), Hauto.(fn_{k}), Hlab.(fn_{k}));
end

% Lomb-Scargle periodogram directly on the uneven NN series (no interpolation)
tn = tRR(okLab);  nn = RR(okLab);
f  = (0.0033:0.001:0.4001)';
Pl = lomb(tn, nn, f);
T  = tn(end) - tn(1);
PSD = 2 * Pl * T / numel(nn);              % ms^2/Hz
df  = 0.001;
VLF = sum(PSD(f >= 0.0033 & f < 0.04)) * df;
LF  = sum(PSD(f >= 0.04   & f < 0.15)) * df;
HF  = sum(PSD(f >= 0.15   & f < 0.40)) * df;
mH  = f >= 0.15 & f < 0.4;  fH = f(mH);  [~, iH] = max(PSD(mH));
fprintf('\nLomb-Scargle: VLF = %.1f  LF = %.1f  HF = %.1f ms^2,  LF/HF = %.3f\n', VLF, LF, HF, LF/HF);
fprintf('              LFnu = %.1f  HFnu = %.1f,  HF peak = %.4f Hz\n', 100*LF/(LF+HF), 100*HF/(LF+HF), fH(iH));

%% ================= PART G : noise robustness =============================
tt = t0;  sigP = var(ecg0, 1);
noiseName = {'Baseline wander', 'Powerline (50 Hz)', 'Muscle (EMG)', 'Combined'};
v = cell(1, 4);
v{1} = sin(2*pi*0.25*tt) + 0.6*sin(2*pi*0.1*tt + 1.0);
v{2} = sin(2*pi*50*tt);
v{3} = park_miller(N0, 2108012);
v{4} = v{1}/std(v{1},1) + v{2}/std(v{2},1) + v{3}/std(v{3},1);
snrList = [10 0 -5 -10 -15];
PPtab = zeros(4, numel(snrList));  SEtab = PPtab;
fprintf('\nNoise test (Se / +P in %%)\n');
for a = 1:4
    for b = 1:numel(snrList)
        nz = v{a} / std(v{a},1) * sqrt(sigP / 10^(snrList(b)/10));
        Pn = run_pan_tompkins(ecg0 + nz, cfg);
        [tp, fn, fp] = score(refPos, Pn.r, cfg.tol);
        SEtab(a,b) = 100*tp/(tp+fn);  PPtab(a,b) = 100*tp/(tp+fp);
        fprintf('%-18s SNR %4d dB : TP %3d FN %3d FP %3d  Se %6.2f  +P %6.2f\n', ...
                noiseName{a}, snrList(b), tp, fn, fp, SEtab(a,b), PPtab(a,b));
        if a == 4 && snrList(b) == -10, xNoisy = ecg0 + nz; rNoisy = Pn.r; end
    end
end

%% ================= PART H : figures ======================================
clr = [0.12 0.23 0.58; 0.75 0.22 0.17; 0.09 0.63 0.52; 0.90 0.49 0.13; 0.56 0.27 0.68];
t = (0:numel(P.x)-1)' / cfg.fs;

% H1: all six stages around the PVC
w = t >= 16.5 & t < 21.5;
S = {P.x, P.lp, P.hp, P.dv, P.sq, P.mw};
ttl = {'(a) Resampled ECG', '(b) Low-pass output', '(c) High-pass (band-pass) output', ...
       '(d) Derivative output', '(e) Squared signal', '(f) Integrated signal (150 ms)'};
figure('Position', [40 40 1100 800]);
for k = 1:6
    subplot(3, 2, (mod(k-1,3))*2 + ceil(k/3));
    plot(t(w), S{k}(w), 'Color', clr(mod(k-1,5)+1,:)); grid on; title(ttl{k});
    if mod(k,3) == 0, xlabel('Time (s)'); end
end
save_png(cfg, 'a04_stages');

% H2: thresholds
Lg = P.log;  sel = Lg(:,1) < 10*cfg.fs;  w = t < 10;
figure('Position', [40 40 1100 380]);
plot(t(w), P.mw(w)*1e3, 'Color', [0.5 0.5 0.5]); hold on; grid on;
stairs((Lg(sel,1)-1)/cfg.fs, Lg(sel,2)*1e3, 'Color', clr(3,:), 'LineWidth', 1.3);
stairs((Lg(sel,1)-1)/cfg.fs, Lg(sel,3)*1e3, 'Color', clr(5,:), 'LineWidth', 1.3);
stairs((Lg(sel,1)-1)/cfg.fs, Lg(sel,4)*1e3, '--', 'Color', clr(2,:), 'LineWidth', 1.3);
q = P.qrs(P.qrs < 10*cfg.fs);  plot((q-1)/cfg.fs, P.mw(q)*1e3, 'v', 'Color', clr(1,:), 'MarkerFaceColor', clr(1,:));
xlabel('Time (s)'); ylabel('Amplitude (\times10^{-3})'); title('Dual adaptive thresholding');
legend('Integrated signal', 'SPKI', 'NPKI', 'THRESHOLD I1', 'Accepted QRS', 'Location', 'northoutside', 'NumColumns', 5);
save_png(cfg, 'a05_thr');

% H3: detection with beat types
figure('Position', [40 40 1100 380]);
w = t0 < 20;  plot(t0(w), ecg0(w), 'Color', clr(1,:)); hold on; grid on;
mk = {1, 'o', clr(3,:); 8, 's', clr(4,:); 5, 'd', clr(2,:)};
for k = 1:3
    z = P.r(typ == mk{k,1} & P.r <= 20*cfg.fs0);
    if ~isempty(z), plot((z-1)/cfg.fs0, ecg0(z), mk{k,2}, 'Color', mk{k,3}, 'MarkerSize', 8, 'LineWidth', 1.4); end
end
xlabel('Time (s)'); ylabel('mV'); title('Detected R-peaks (o normal, \diamond PVC)');
save_png(cfg, 'a06_detect');

% H4: tachogram + heart rate
figure('Position', [40 40 1100 600]);
subplot(2,1,1); plot(tRR, RR, '.-', 'Color', clr(1,:)); hold on; grid on;
plot(tRR(~okAuto), RR(~okAuto), 'x', 'Color', clr(2,:), 'MarkerSize', 9, 'LineWidth', 1.5);
ylabel('RR (ms)'); title('(a) RR tachogram'); legend('RR', 'Rejected by 20 % rule');
subplot(2,1,2); plot(tRR, HR, 'Color', clr(3,:)); hold on; grid on;
plot([0 cfg.tLen], 60000/mean(RR)*[1 1], '--', 'Color', clr(4,:));
xlabel('Time within segment (s)'); ylabel('HR (bpm)'); title('(b) Instantaneous heart rate');
save_png(cfg, 'a07_rr_hr');

% H5: NN histogram + Lomb-Scargle spectrum
figure('Position', [40 40 1100 400]);
subplot(1,2,1); histogram(nn, 20, 'FaceColor', clr(1,:)); grid on;
xlabel('NN interval (ms)'); ylabel('Count'); title('(a) NN distribution');
subplot(1,2,2); plot(f, PSD, 'k'); hold on; grid on;
iL = f >= 0.04 & f < 0.15;
area(f(iL), PSD(iL), 'FaceColor', clr(3,:), 'FaceAlpha', 0.5);
area(f(mH), PSD(mH), 'FaceColor', clr(4,:), 'FaceAlpha', 0.5);
xlim([0 0.4]); xlabel('Frequency (Hz)'); ylabel('PSD (ms^2/Hz)'); title('(b) Lomb-Scargle periodogram');
legend('PSD', sprintf('LF %.0f ms^2', LF), sprintf('HF %.0f ms^2', HF));
save_png(cfg, 'a08_lomb');

% H6: noise robustness
figure('Position', [40 40 1100 400]);
subplot(1,2,1); hold on; grid on; mks = 'os^d';
for a = 1:4, plot(snrList, PPtab(a,:), ['-' mks(a)], 'Color', clr(a,:), 'LineWidth', 1.3); end
set(gca, 'XDir', 'reverse'); xlabel('SNR (dB)'); ylabel('+P (%)'); title('(a) +P vs. SNR');
legend(noiseName, 'Location', 'southwest');
subplot(1,2,2); w = t0 >= 16 & t0 < 22; z = rNoisy(rNoisy > 16*cfg.fs0 & rNoisy <= 22*cfg.fs0);
plot(t0(w), xNoisy(w), 'Color', [0.55 0.55 0.55]); hold on; grid on;
plot((z-1)/cfg.fs0, xNoisy(z), 'o', 'Color', clr(2,:), 'LineWidth', 1.4);
xlabel('Time (s)'); ylabel('mV'); title('(b) Combined noise, SNR = -10 dB');
save_png(cfg, 'a09_noise');
fprintf('\nAll figures saved in %s (600 dpi)\n', cfg.figDir);

% =========================================================================
%                              FUNCTIONS
% =========================================================================
function P = run_pan_tompkins(ecg0, cfg)
% complete detector: resample -> filters -> thresholds -> R-peak refinement
    P.x = resample_59(ecg0);
    [P.lp, P.hp, P.dv, P.sq, P.mw] = pt_filters(P.x);
    [P.qrs, P.nCand, P.log] = detect_qrs(P.mw, P.hp, P.dv, cfg.fs);
    P.r = refine_r(P.qrs, P.hp, ecg0, cfg.fs, cfg.fs0);
end

function v = read_mitbih(fname)
% MIT format 212: 3 bytes = two 12-bit samples; channel 1 = MLII
    fid = fopen(fname, 'r');  b = fread(fid, inf, 'uint8=>double');  fclose(fid);
    b = reshape(b, 3, []).';
    v = b(:,1) + mod(b(:,2), 16) * 256;
    v(v > 2047) = v(v > 2047) - 4096;
    v = (v - 1024) / 200;                    % ADC zero 1024, 200 units/mV
end

function [S, C] = read_ann(fname)
% MIT annotation format: 16-bit words, code = top 6 bits, interval = low 10
    fid = fopen(fname, 'r');  b = fread(fid, inf, 'uint8=>double');  fclose(fid);
    i = 1;  t = 0;  S = [];  C = [];
    while i + 1 <= numel(b)
        w = b(i) + 256*b(i+1);  code = floor(w/1024);  iv = mod(w, 1024);  i = i + 2;
        if code == 0 && iv == 0, break; end
        if code == 59, t = t + (b(i)+256*b(i+1))*65536 + (b(i+2)+256*b(i+3)); i = i + 4; continue; end
        if code == 63, i = i + iv + mod(iv, 2); continue; end
        if any(code == [60 61 62]), continue; end
        t = t + iv;  S(end+1,1) = t + 1;  C(end+1,1) = code; %#ok<AGROW>
    end
end

function y = resample_59(x)
% 360 Hz -> 200 Hz: up 5, Blackman-windowed sinc low-pass, down 9
    up = 5;  down = 9;  M = 12*down;  n = -M:M;  fc = 0.45/down;
    a = 2*fc*n;  sn = ones(size(a));  sn(a ~= 0) = sin(pi*a(a ~= 0)) ./ (pi*a(a ~= 0));
    win = 0.42 - 0.5*cos(2*pi*(n+M)/(2*M)) + 0.08*cos(4*pi*(n+M)/(2*M));
    h = 2*fc*sn .* win;   h = up*h/sum(h);
    xu = zeros(numel(x)*up, 1);  xu(1:up:end) = x;
    y = conv(xu, h(:));  y = y(M+1 : M+numel(xu));  y = y(1:down:end);
end

function [lp, hp, dv, sq, mw] = pt_filters(x)
% Pan-Tompkins (1985) filter chain for fs = 200 Hz
    lp = filter([1 0 0 0 0 0 -2 0 0 0 0 0 1], [1 -2 1], x) / 36;          % low-pass
    hp = filter([-1/32 zeros(1,15) 1 -1 zeros(1,14) 1/32], [1 -1], lp);   % high-pass
    dv = filter([2 1 0 -1 -2]/8, 1, hp);                                  % derivative
    sq = dv.^2;                                                           % squaring
    mw = filter(ones(1,30)/30, 1, sq);                                    % 150 ms MWI
end

function [q, nCand, lg] = detect_qrs(mw, hp, dv, fs)
% dual adaptive thresholds (integrated + band-pass), refractory period,
% T-wave slope test and search-back
    W = round(0.15*fs);  RF = round(0.2*fs);  TW = round(0.36*fs);  n = numel(mw);
    H = floor(W/2);  loc = movmax(mw, [H H]) == mw;           % max within +-75 ms
    pk = [];
    for k = W+1 : n-1
        if mw(k) > mw(k-1) && mw(k) >= mw(k+1) && loc(k), pk(end+1) = k; end %#ok<AGROW>
    end
    nCand = numel(pk);
    seg  = W+1 : 2*fs;                                        % learning phase (2 s)
    SPKI = 0.25*max(mw(seg));       NPKI = 0.5*mean(mw(seg));
    SPKF = 0.25*max(abs(hp(seg)));  NPKF = 0.5*mean(abs(hp(seg)));
    THI = NPKI + 0.25*(SPKI - NPKI);  THF = NPKF + 0.25*(SPKF - NPKF);
    q = [];  slopes = [];  buf = zeros(0, 4);  lg = zeros(nCand, 4);
    for j = 1:nCand
        k = pk(j);
        PI = mw(k);  PF = max(abs(hp(k-W:k)));  SL = max(abs(dv(k-W:k)));
        % ---- search-back
        if numel(q) >= 2
            rrAvg = mean(diff(q(max(1, end-8):end)));
            if k - q(end) > 1.66*rrAvg && ~isempty(buf)
                c = buf(buf(:,1) - q(end) > RF & buf(:,2) > 0.5*THI & buf(:,3) > 0.5*THF, :);
                if ~isempty(c)
                    [~, ib] = max(c(:,2));  kb = c(ib,:);
                    q(end+1) = kb(1);  slopes(end+1) = kb(4); %#ok<AGROW>
                    SPKI = 0.25*kb(2) + 0.75*SPKI;  SPKF = 0.25*kb(3) + 0.75*SPKF;
                    THI = NPKI + 0.25*(SPKI - NPKI);  THF = NPKF + 0.25*(SPKF - NPKF);
                end
                buf = zeros(0, 4);
            end
        end
        % ---- classify
        ok = PI > THI && PF > THF;
        if ok && ~isempty(q)
            if k - q(end) < RF
                ok = false;                                   % refractory 200 ms
            elseif k - q(end) < TW && SL < 0.5*slopes(end)
                ok = false;                                   % T wave
            end
        end
        if ok
            q(end+1) = k;  slopes(end+1) = SL;  buf = zeros(0, 4); %#ok<AGROW>
            SPKI = 0.125*PI + 0.875*SPKI;  SPKF = 0.125*PF + 0.875*SPKF;
        else
            buf(end+1, :) = [k PI PF SL]; %#ok<AGROW>
            NPKI = 0.125*PI + 0.875*NPKI;  NPKF = 0.125*PF + 0.875*NPKF;
        end
        THI = NPKI + 0.25*(SPKI - NPKI);  THF = NPKF + 0.25*(SPKF - NPKF);
        lg(j, :) = [k SPKI NPKI THI];
    end
    q = q(:);
end

function r = refine_r(q, hp, ecg0, fs, fs0)
% QRS position from the band-pass signal, delay removed (LP 5 + HP 16 = 21
% samples), then the largest deviation from the local baseline within
% +-50 ms on the original 360 Hz ECG (works for upright and inverted beats)
    W = round(0.15*fs);  w0 = round(0.05*fs0);  wb = round(0.2*fs0);  N = numel(ecg0);
    r = zeros(numel(q), 1);
    for i = 1:numel(q)
        k = q(i);
        [~, im] = max(abs(hp(k-W:k)));  j = k - W + im - 1;   % 1-based index at 200 Hz
        c0 = round((j - 1 - 21) / fs * fs0);                  % 0-based index at 360 Hz
        lo = max(c0 - w0, 0);  hi = min(c0 + w0, N - 1);
        b0 = max(c0 - wb, 0);  b1 = min(c0 + wb, N - 1);
        base = median(ecg0(b0+1 : b1+1));
        [~, im] = max(abs(ecg0(lo+1 : hi+1) - base));
        r(i) = lo + im;                                        % 1-based
    end
end

function [tp, fn, fp, e] = score(ref, det, tol)
% one-to-one matching of detections with reference beats (AAMI EC57)
    used = false(size(det));  tp = 0;  e = [];
    for i = 1:numel(ref)
        d = abs(det - ref(i));  d(used) = inf;  [m, j] = min(d);
        if m <= tol, used(j) = true;  tp = tp + 1;  e(end+1) = det(j) - ref(i); end %#ok<AGROW>
    end
    fn = numel(ref) - tp;  fp = sum(~used);
end

function ok = ectopic_filter(rr)
% reject an RR interval differing > 20 % from the mean of the previous
% 5 accepted intervals (needs at least 3 accepted intervals)
    ok = true(size(rr));
    for i = 1:numel(rr)
        prev = rr(1:i-1);  prev = prev(ok(1:i-1));  prev = prev(max(1, end-4):end);
        if numel(prev) >= 3 && abs(rr(i) - mean(prev)) > 0.2*mean(prev), ok(i) = false; end
    end
end

function H = hrv_time(rr, ok)
% time-domain HRV; successive differences only between two valid intervals
    nn = rr(ok);  d = [];
    for i = 1:numel(rr)-1
        if ok(i) && ok(i+1), d(end+1) = rr(i+1) - rr(i); end %#ok<AGROW>
    end
    H.mNN = mean(nn);  H.SDNN = std(nn);  H.RMSSD = sqrt(mean(d.^2));  H.SDSD = std(d);
    H.NN50 = sum(abs(d) > 50);  H.pNN50 = 100*mean(abs(d) > 50);
    H.mHR = mean(60000./nn);    H.sHR = std(60000./nn);
end

function P = lomb(t, y, f)
% classical Lomb-Scargle periodogram for unevenly sampled data
    y = y(:) - mean(y);  t = t(:);  P = zeros(size(f));
    for i = 1:numel(f)
        w = 2*pi*f(i);
        tau = atan2(sum(sin(2*w*t)), sum(cos(2*w*t))) / (2*w);
        c = cos(w*(t - tau));  s = sin(w*(t - tau));
        P(i) = 0.5 * ((y'*c)^2/(c'*c) + (y'*s)^2/(s'*s));
    end
end

function z = park_miller(n, seed)
% repeatable Gaussian noise: Park-Miller generator + Box-Muller transform
    m = 2147483647;  a = 16807;  s = seed;  u = zeros(2*n, 1);
    for k = 1:2*n, s = mod(a*s, m);  u(k) = s/m; end
    z = sqrt(-2*log(u(1:n))) .* cos(2*pi*u(n+1:end));
end

function save_png(cfg, name)
    print(gcf, fullfile(cfg.figDir, [name '.png']), '-dpng', '-r600');
end
