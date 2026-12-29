%% PHASE 4 - WHAT HAPPENS AFTER THE ADC: FFT, PHASE AND DECOMPOSITION
% The dataset stores raw ADC samples (time domain, complex I/Q). Everything
% below is PROCESSING done after capture, exactly as with real DCA1000 data:
%
%   step 1  range FFT          fast time -> range bins      (time -> frequency)
%   step 2  phase of the chest bin over the chirps          -> chest displacement
%   step 3  spectrum of the displacement                    (time -> frequency)
%   step 4  decomposition      band-split into respiration and heartbeat
%
% The respiration and heartbeat components are compared with the true
% components of the simulation (x_resp, x_heart from Phase 1).
%
% Change category_idx / sample_id to see how an impairment changes each step.

clear; clc; close all;

out_root = 'D:\main project\minor\dataset\mmwave_radar_dataset_v2';
p1_file  = 'D:\main project\minor\dataset\phase1_chest_motion_model\dataset_output\phase1_chest_motion_dataset.mat';
category_idx = 1;        % 1 Normal, 2 Noise, 3 LowSNR, 4 BodySway, 5 SuddenMotion,
sample_id    = 1;        % 6 Multipath, 7 Clutter, 8 DebrisAttenuation, 9 Combined

categories = {'Normal','Noise','LowSNR','BodySway','SuddenMotion', ...
              'Multipath','Clutter','DebrisAttenuation','Combined'};
folder = sprintf('%02d_%s', category_idx, categories{category_idx});

cfg = jsondecode(fileread(fullfile(out_root, 'Metadata', 'radar_config.json')));
load(p1_file, 'dataset');
smp = dataset(sample_id).sample;

cube = read_dca1000_bin(fullfile(out_root, 'Raw_Bin', folder, sprintf('sample_%03d.bin', sample_id)), ...
                        cfg.NumRx, cfg.NumChirps, cfg.Ns, cfg.AdcScale);
fs = cfg.ChirpRateHz;
tt = (0:cfg.NumChirps-1).' / fs;

%% step 1: range FFT (fast time -> range)
X  = fft(squeeze(cube(1, :, :)), [], 2);               % [chirps x range bins]
RT = abs(X(:, 1:cfg.Ns/2));
range_axis_m = (0:cfg.Ns/2-1) * (cfg.Fs/cfg.Ns) / cfg.slope_Hz_per_m;
pw = sum(abs(X(:, 2:cfg.Ns/2)).^2, 1);
[~, bi] = max(pw);
b = bi + 1;                                            % chest range bin (column)

%% step 2: phase of the chest bin -> displacement
z = X(:, b);
z = z - fit_circle_center(z);
x_rec = (cfg.lambda/(4*pi)) * unwrap(angle(z)) * 1000;
x_rec = x_rec - mean(x_rec);
x_true = smp.x_total(1:cfg.DEC:end).';  x_true = x_true - mean(x_true);

%% step 3: spectrum of the displacement (time -> frequency)
n    = numel(x_rec);
k    = (0:n-1).';
xd   = x_rec - polyval(polyfit(k, x_rec, 1), k);
w    = 0.5 - 0.5*cos(2*pi*k/(n-1));
nfft = 2^nextpow2(8*n);
SP   = abs(fft(xd .* w, nfft));
f_bpm = (0:nfft-1).' * fs/nfft * 60;
show = f_bpm <= 200;
rr_est = estimate_rate_hann(x_rec, fs, [6 36]);
hr_est = estimate_rate_hann(x_rec, fs, [45 140]);

%% step 4: decomposition into respiration and heartbeat
x_resp_est  = band_component(x_rec, fs, [6 36],   4);
x_heart_est = band_component(x_rec, fs, [45 140], 4);
x_resp_true  = smp.x_resp(1:cfg.DEC:end).';   x_resp_true  = x_resp_true  - mean(x_resp_true);
x_heart_true = smp.x_heart(1:cfg.DEC:end).';  x_heart_true = x_heart_true - mean(x_heart_true);
c1 = corrcoef(x_resp_est,  x_resp_true);   r_resp  = c1(1, 2);
c2 = corrcoef(x_heart_est, x_heart_true);  r_heart = c2(1, 2);

fprintf('%s, sample %d\n', folder, sample_id);
fprintf('  RR : true %2d bpm, estimated %.1f bpm\n', smp.RR_nominal_bpm, rr_est);
fprintf('  HR : true %3d bpm, estimated %.1f bpm\n', smp.HR_nominal_bpm, hr_est);
fprintf('  respiration component vs true x_resp : correlation %.3f\n', r_resp);
fprintf('  heartbeat   component vs true x_heart: correlation %.3f\n', r_heart);
fprintf('  (the heartbeat model has a 2nd harmonic above 140 bpm for most HR values,\n');
fprintf('   so a correlation near 0.9 is the best a 45-140 bpm band can reach)\n');

%% figure
fig = figure('Color','w', 'Name','Phase 4: processing after the ADC', 'Position',[40 40 1300 800]);

subplot(2, 3, 1);
imagesc(range_axis_m, tt, RT); axis xy; colorbar;
xlabel('Range (m)'); ylabel('Time (s)');
title('1. Range FFT: range-time map');

subplot(2, 3, 2);
plot(range_axis_m, mean(RT, 1), 'b', 'LineWidth', 1.2); hold on; grid on;
xline(range_axis_m(b), 'r--', 'chest bin');
xlabel('Range (m)'); ylabel('Mean |range FFT|');
title('1. Range profile: chest = strongest bin');

subplot(2, 3, 3);
plot(tt, x_true, 'b', 'LineWidth', 1.3); hold on;
plot(tt, x_rec, 'r--', 'LineWidth', 1.0); grid on;
xlabel('Time (s)'); ylabel('mm'); legend('True', 'From radar phase', 'Location', 'best');
title('2. Phase to displacement');

subplot(2, 3, 4);
plot(f_bpm(show), SP(show)/max(SP(show)), 'k', 'LineWidth', 1.1); hold on; grid on;
xline(smp.RR_nominal_bpm, 'b--', 'true RR');
xline(smp.HR_nominal_bpm, 'r--', 'true HR');
xlabel('Rate (per minute)'); ylabel('Normalized amplitude');
title(sprintf('3. Spectrum: RR %.1f, HR %.1f bpm', rr_est, hr_est));

subplot(2, 3, 5);
plot(tt, x_resp_true, 'b', 'LineWidth', 1.3); hold on;
plot(tt, x_resp_est, 'r--', 'LineWidth', 1.0); grid on;
xlabel('Time (s)'); ylabel('mm'); legend('True x_{resp}', 'Decomposed', 'Location', 'best');
title(sprintf('4. Respiration component (r = %.2f)', r_resp));

subplot(2, 3, 6);
plot(tt, x_heart_true, 'b', 'LineWidth', 1.3); hold on;
plot(tt, x_heart_est, 'r--', 'LineWidth', 1.0); grid on; xlim([0 8]);
xlabel('Time (s)'); ylabel('mm'); legend('True x_{heart}', 'Decomposed', 'Location', 'best');
title(sprintf('4. Heartbeat component (r = %.2f), first 8 s', r_heart));

sgtitle(sprintf('After the ADC: %s, sample %03d', folder, sample_id), 'Interpreter', 'none');
exportgraphics(fig, fullfile(out_root, sprintf('phase4_processing_demo_%s_%03d.png', categories{category_idx}, sample_id)), 'Resolution', 130);

%% ---------------- local function ----------------
function y = band_component(x, fs, band_bpm, order)
% Zero-phase Butterworth band-pass: keeps only the part of x inside band_bpm.
[z, p, kk] = butter(order, band_bpm/60/(fs/2), 'bandpass');
[sos, g] = zp2sos(z, p, kk);
y = filtfilt(sos, g, x(:) - mean(x(:)));
end
