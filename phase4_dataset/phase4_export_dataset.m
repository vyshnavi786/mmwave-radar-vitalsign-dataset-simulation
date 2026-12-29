%% PHASE 4 - HARDWARE-FORMAT DATASET EXPORT
% Turns the 900 Phase 3 signals into DCA1000-style raw ADC files.
%
% For every signal an ADC radar cube [Rx channels x chirps x ADC samples] is
% built: each chirp carries the intermediate-frequency (beat) tone of the
% target, f_beat = 2*B*R/(c*Tc), multiplied by that chirp's slow-time value
% (which holds the chest phase and every Phase 3 impairment). The cube is
% quantized to 16-bit I/Q with ONE global scale for the whole dataset (so
% categories stay comparable and nothing clips) and written as:
%
%   per chirp: [Rx1 samples][Rx2 samples][Rx3 samples][Rx4 samples]
%   packed in groups of four int16:  I(a) I(b) Q(a) Q(b)   (a,b = consecutive samples)
%
% Output layout (out_root):
%   Raw_Bin/01_Normal ... 09_Combined/sample_001.bin ... sample_100.bin
%   Plots/                         copy of the Phase 3 category plots (if found)
%   Metadata/radar_config.json     machine-readable radar + ADC + format settings
%   Metadata/radar_config.txt      same, human-readable
%   Metadata/master_ground_truth.csv   900 rows: labels + impairment parameters + file paths
%
% Needs about 3.7 GB of free disk space. Close any CSV files that are open in Excel.

clear; clc; close all;

%% ---------------- SETTINGS (edit the paths if yours are different) ----------------
root_dir  = 'D:\main project\minor\dataset';
p1_file   = fullfile(root_dir, 'phase1_chest_motion_model', 'dataset_output', 'phase1_chest_motion_dataset.mat');
p3_dir    = fullfile(root_dir, 'phase3_impairments', 'dataset_output', 'phase3');
p3_gt_csv = fullfile(root_dir, 'phase3_impairments', 'dataset_output', 'phase3_ground_truth.csv');
p3_plots  = fullfile(root_dir, 'phase3_impairments', 'dataset_output', 'phase3_plots');
out_root  = fullfile(root_dir, 'mmwave_radar_dataset_v2');

cfg.c       = 3e8;                 % speed of light (m/s)
cfg.fc      = 77e9;                % carrier frequency (Hz)
cfg.B       = 4e9;                 % chirp bandwidth (Hz)
cfg.Tc      = 40e-6;               % chirp duration (s)
cfg.NumRx   = 4;                   % receive channels
cfg.Ns      = 64;                  % ADC samples per chirp
cfg.Fs      = 2.5e6;               % ADC sampling rate (Hz)
cfg.DEC     = 5;                   % keep every 5th slow-time sample: 1000 Hz -> 200 chirps/s
cfg.lambda  = cfg.c / cfg.fc;                       % wavelength (m)
cfg.slope_Hz_per_m = 2*cfg.B / (cfg.c * cfg.Tc);    % beat frequency per metre of range

%% ---------------- Check inputs ----------------
need = {p1_file, p3_dir, p3_gt_csv};
for k = 1:numel(need)
    if ~exist(need{k}, 'file')
        error('Not found: %s\nEdit the paths at the top of this script.', need{k});
    end
end

categories = {'Normal','Noise','LowSNR','BodySway','SuddenMotion', ...
              'Multipath','Clutter','DebrisAttenuation','Combined'};
num_cat = numel(categories);

load(p1_file, 'dataset');
num_samples = numel(dataset);
GT = readtable(p3_gt_csv);
if height(GT) ~= num_cat * num_samples
    error('phase3_ground_truth.csv has %d rows, expected %d.', height(GT), num_cat*num_samples);
end

first_mat = fullfile(p3_dir, sprintf('phase3_%02d_%s.mat', 1, categories{1}));
S0 = load(first_mat, 't', 'fs');
N_full = numel(S0.t);
cfg.NumChirps   = numel(1:cfg.DEC:N_full);
cfg.ChirpRateHz = S0.fs / cfg.DEC;
cfg.DurationS   = S0.t(end);

%% ---------------- Pass 1: global peak -> one ADC scale for everything ----------------
fprintf('Pass 1/2: finding the global signal peak ...\n');
gmax = 0;
for c = 1:num_cat
    f = fullfile(p3_dir, sprintf('phase3_%02d_%s.mat', c, categories{c}));
    S = load(f, 'signals');
    gmax = max(gmax, double(max(abs(S.signals(:)))));
end
cfg.GlobalPeakAbs = gmax;
cfg.AdcScale      = 30000 / gmax;      % counts per unit; int16 full scale = 32767
fprintf('   global peak |z| = %.3f  ->  %.1f counts per unit\n', gmax, cfg.AdcScale);

%% ---------------- Folders ----------------
meta_dir = fullfile(out_root, 'Metadata');
bin_root = fullfile(out_root, 'Raw_Bin');
if ~exist(meta_dir, 'dir'), mkdir(meta_dir); end
for c = 1:num_cat
    d = fullfile(bin_root, sprintf('%02d_%s', c, categories{c}));
    if ~exist(d, 'dir'), mkdir(d); end
end

%% ---------------- Pass 2: build cubes and write .bin files ----------------
total = num_cat * num_samples;
BinaryFile   = strings(total, 1);
BinaryBytes  = zeros(total, 1);
ClippedCount = zeros(total, 1);
PlotFile     = strings(total, 1);
have_plots   = exist(p3_plots, 'dir') == 7;

fprintf('Pass 2/2: writing %d cubes (%d chirps x %d samples x %d Rx each) ...\n', ...
        total, cfg.NumChirps, cfg.Ns, cfg.NumRx);
row = 0;
for c = 1:num_cat
    folder = sprintf('%02d_%s', c, categories{c});
    S = load(fullfile(p3_dir, sprintf('phase3_%02d_%s.mat', c, categories{c})));

    for i = 1:num_samples
        row = row + 1;
        if GT.BaseSampleID(row) ~= i || ~strcmp(string(GT.Category(row)), categories{c})
            error('CSV row %d does not match category %s / sample %d.', row, categories{c}, i);
        end

        % Slow-time baseband signal per Rx channel, and the range per chirp
        s_d  = double(squeeze(S.signals(i, :, 1:cfg.DEC:end)));                    % [NumRx x Nd]
        x_mm = dataset(i).sample.x_total(1:cfg.DEC:end) + double(S.x_extra_all(i, 1:cfg.DEC:end));
        R    = GT.R0_m(row) + x_mm/1000;                                           % [1 x Nd], metres
        Nd   = numel(R);

        % ADC radar cube [Rx x chirps x samples]
        tone = exp(1j * 2*pi * (cfg.slope_Hz_per_m * R(:)) * (0:cfg.Ns-1) / cfg.Fs);   % [Nd x Ns]
        cube = complex(zeros(cfg.NumRx, Nd, cfg.Ns));
        for m = 1:cfg.NumRx
            cube(m, :, :) = reshape(s_d(m, :).' .* tone, 1, Nd, cfg.Ns);
        end

        % DCA1000-style packing
        P  = permute(cube, [3 1 2]);                          % [Ns x NumRx x Nd]
        M  = reshape(P, cfg.Ns*cfg.NumRx, Nd);                % one column per chirp
        I2 = reshape(real(M), 2, [], Nd);
        Q2 = reshape(imag(M), 2, [], Nd);
        G  = cat(1, I2, Q2) * cfg.AdcScale;                   % [4 x (Ns*NumRx/2) x Nd]
        ClippedCount(row) = nnz(abs(G(:)) > 32767);
        raw = int16(G(:));

        bin_name = sprintf('sample_%03d.bin', i);
        fid = fopen(fullfile(bin_root, folder, bin_name), 'wb');
        fwrite(fid, raw, 'int16');
        fclose(fid);

        BinaryFile(row)  = sprintf('Raw_Bin/%s/%s', folder, bin_name);
        BinaryBytes(row) = numel(raw) * 2;
        if have_plots
            PlotFile(row) = sprintf('Plots/%s/sample_%03d.png', folder, i);
        end
    end
    fprintf('   [%d/%d] %-18s done\n', c, num_cat, categories{c});
end

%% ---------------- Plots (copied if the Phase 3 plot folder exists) ----------------
if have_plots
    copyfile(p3_plots, fullfile(out_root, 'Plots'));
    fprintf('Copied Phase 3 plots -> %s\n', fullfile(out_root, 'Plots'));
else
    fprintf('No Phase 3 plot folder found at %s (PlotFile column left empty).\n', p3_plots);
end

%% ---------------- master_ground_truth.csv ----------------
drop = intersect(GT.Properties.VariableNames, {'GlobalID','SignalFile','Plot_File'});
if ~isempty(drop), GT = removevars(GT, drop); end
GT.BinaryFile   = BinaryFile;
GT.BinaryBytes  = BinaryBytes;
GT.ClippedCount = ClippedCount;
GT.PlotFile     = PlotFile;
GT.RowID        = (1:total).';
GT = movevars(GT, 'RowID', 'Before', 1);
writetable(GT, fullfile(meta_dir, 'master_ground_truth.csv'));

%% ---------------- radar_config.json / radar_config.txt ----------------
cfg.DataType   = 'int16';
cfg.CubeLayout = 'per chirp: [Rx1 samples][Rx2 samples][Rx3 samples][Rx4 samples]; groups of 4 int16 = I(a) I(b) Q(a) Q(b)';
cfg.Units      = 'normalized amplitude: echo at R0 = 1.0 before impairments; value = int16 / AdcScale';
fid = fopen(fullfile(meta_dir, 'radar_config.json'), 'w');
fwrite(fid, jsonencode(cfg, 'PrettyPrint', true));
fclose(fid);

fid = fopen(fullfile(meta_dir, 'radar_config.txt'), 'w');
fprintf(fid, 'IWR1443-class 77 GHz FMCW radar - simulated, DCA1000-style raw ADC output\n');
fprintf(fid, '===========================================================================\n');
fprintf(fid, 'Carrier frequency        : %.3f GHz\n', cfg.fc/1e9);
fprintf(fid, 'Wavelength               : %.4f mm\n', cfg.lambda*1e3);
fprintf(fid, 'Chirp bandwidth          : %.3f GHz\n', cfg.B/1e9);
fprintf(fid, 'Chirp duration           : %.1f us   (slope %.1f MHz/us)\n', cfg.Tc*1e6, cfg.B/cfg.Tc/1e12);
fprintf(fid, 'Beat frequency per metre : %.1f kHz/m\n', cfg.slope_Hz_per_m/1e3);
fprintf(fid, 'RX channels              : %d\n', cfg.NumRx);
fprintf(fid, 'ADC samples per chirp    : %d at %.2f MHz\n', cfg.Ns, cfg.Fs/1e6);
fprintf(fid, 'Chirps per recording     : %d  (%.0f chirps/s, %.1f s)\n', cfg.NumChirps, cfg.ChirpRateHz, cfg.DurationS);
fprintf(fid, 'Sample format            : int16 I/Q, %.1f counts per unit amplitude\n', cfg.AdcScale);
fprintf(fid, 'File size per recording  : %d bytes\n', 4*cfg.NumRx*cfg.Ns*cfg.NumChirps);
fprintf(fid, 'Layout                   : %s\n', cfg.CubeLayout);
fclose(fid);

fprintf('\nDone.\n  Raw_Bin : %d files, %.2f GB\n  Clipped samples in the whole dataset: %d (must be 0)\n', ...
        total, sum(BinaryBytes)/1e9, sum(ClippedCount));
fprintf('  Metadata: master_ground_truth.csv, radar_config.json, radar_config.txt\n  Output  : %s\n', out_root);
