%% PHASE 4 - VISUALIZE A REAL EXPORTED RADAR CUBE
% Reads one .bin file from the dataset and shows
%   (top)          the raw ADC cube slice  (Rx1, first 200 chirps x ADC samples)
%   (bottom left)  the range-time map      (the chest shows up as a bright line)
%   (bottom right) the displacement recovered from that line
% Change category_idx / sample_id to look at any of the 900 recordings.

clear; clc; close all;

out_root     = 'D:\main project\minor\dataset\mmwave_radar_dataset_v2';
category_idx = 1;        % 1 Normal, 2 Noise, 3 LowSNR, 4 BodySway, 5 SuddenMotion,
sample_id    = 1;        % 6 Multipath, 7 Clutter, 8 DebrisAttenuation, 9 Combined

categories = {'Normal','Noise','LowSNR','BodySway','SuddenMotion', ...
              'Multipath','Clutter','DebrisAttenuation','Combined'};
folder = sprintf('%02d_%s', category_idx, categories{category_idx});

cfg  = jsondecode(fileread(fullfile(out_root, 'Metadata', 'radar_config.json')));
file = fullfile(out_root, 'Raw_Bin', folder, sprintf('sample_%03d.bin', sample_id));
cube = read_dca1000_bin(file, cfg.NumRx, cfg.NumChirps, cfg.Ns, cfg.AdcScale);

fprintf('%s  ->  cube [Rx x chirps x ADC samples] = [%d x %d x %d]\n', file, size(cube,1), size(cube,2), size(cube,3));

figure('Color','w', 'Name','Phase 4: real ADC radar cube', 'Position',[80 60 1200 820]);

% --- 1) raw cube slice ---
subplot(2, 2, [1 2]);
nshow = min(200, cfg.NumChirps);
sl = real(squeeze(cube(1, 1:nshow, :)));                 % [chirps x samples]
mesh(1:cfg.Ns, 1:nshow, sl);
colormap(jet); colorbar;
xlabel('Fast time: ADC sample inside the chirp');
ylabel('Slow time: chirp index');
zlabel('I amplitude (normalized units)');
title(sprintf('%s, sample %03d - raw ADC cube slice (Rx1, I channel)', folder, sample_id), 'Interpreter', 'none');
view(-35, 45);

% --- 2) range-time map ---
subplot(2, 2, 3);
X  = fft(squeeze(cube(1, :, :)), [], 2);
RT = abs(X(:, 1:cfg.Ns/2));
tt = (0:cfg.NumChirps-1) / cfg.ChirpRateHz;
range_axis_m = (0:cfg.Ns/2-1) * (cfg.Fs/cfg.Ns) / cfg.slope_Hz_per_m;
imagesc(range_axis_m, tt, RT); axis xy; colorbar;
xlabel('Range (m)'); ylabel('Time (s)');
title('Range-time map (Rx1)');

% --- 3) recovered displacement ---
subplot(2, 2, 4);
pw = sum(abs(X(:, 2:cfg.Ns/2)).^2, 1);
[~, bi] = max(pw);
z = X(:, bi + 1);
z = z - fit_circle_center(z);
x_rec = (cfg.lambda/(4*pi)) * unwrap(angle(z)) * 1000;
plot(tt, x_rec - mean(x_rec), 'r', 'LineWidth', 1.1); grid on;
xlabel('Time (s)'); ylabel('Displacement (mm)');
title('Chest displacement recovered from the strongest range bin');
