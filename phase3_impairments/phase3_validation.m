%% PHASE 3 - VALIDATION
% Two checks, matching the phase-wise validation used in Phases 1 and 2:
%
%   1. NOISE CALIBRATION: for categories with receiver noise, the SNR that
%      was actually realised in the generated noise is compared with the
%      requested (reference) SNR.
%
%   2. RECOVERABILITY: every impaired signal is demodulated the way a real
%      radar processing chain would do it (circle-fit to remove static
%      clutter / DC, then arctangent phase demodulation), and compared
%      with the true displacement:
%         - displacement error (median MAE, mm)
%         - respiration rate recovered within 2 bpm (count out of 100)
%      Normal/Noise/Clutter should be easy; LowSNR, BodySway, Multipath
%      and Combined should be progressively harder. That graded difficulty
%      is what makes the categories useful for training robust algorithms.
%
% IMPORTANT: Run phase3_main_generate_categorized_dataset.m FIRST.
% Needs the Signal Processing Toolbox (bandpass) and estimate_rate_fft.m
% (copy it from the Phase 1 folder into this folder).

clear; clc; close all;

%% --- Load Phase 1 / Phase 2 data ---
p1 = 'dataset_output/phase1_chest_motion_dataset.mat';
p2 = 'dataset_output/phase2_radar_dataset.mat';
if ~exist(p1, 'file')
    p1 = 'D:\main project\minor\phase1_chest_motion_model\dataset_output\phase1_chest_motion_dataset.mat';
end
if ~exist(p2, 'file')
    p2 = 'D:\main project\minor\phase2_radar_simulation\dataset_output\phase2_radar_dataset.mat';
end
load(p1, 'dataset');
load(p2, 'radar_params');
lambda = radar_params.lambda;

categories = {'Normal','Noise','LowSNR','BodySway','SuddenMotion', ...
              'Multipath','Clutter','DebrisAttenuation','Combined'};
num_cat     = numel(categories);
num_samples = numel(dataset);
resp_band_hz = [6 36] / 60;

GT = readtable('dataset_output/phase3_ground_truth.csv');

medMAE   = zeros(num_cat,1);
rr_ok    = zeros(num_cat,1);
snr_gap  = nan(num_cat,1);
example_true = cell(num_cat,1);
example_rec  = cell(num_cat,1);

for c = 1:num_cat
    category_name = categories{c};
    S = load(fullfile('dataset_output/phase3', sprintf('phase3_%02d_%s.mat', c, category_name)));
    fs = S.fs;
    t  = S.t;

    mae = zeros(num_samples,1);
    rr_err = zeros(num_samples,1);

    for i = 1:num_samples
        z = double(squeeze(S.signals(i, 1, :)));        % Rx channel 1, column vector
        z = z - fit_circle_center(z);                   % remove static offset
        x_rec = (lambda/(4*pi)) * unwrap(angle(z)) * 1000;   % mm

        x_true = dataset(i).sample.x_total(:) + double(S.x_extra_all(i,:)).';
        e = (x_rec - mean(x_rec)) - (x_true - mean(x_true));
        mae(i) = mean(abs(e));

        x_f = bandpass(x_rec, resp_band_hz, fs, 'Steepness', 0.9, 'StopbandAttenuation', 60);
        rr_est = estimate_rate_fft(x_f, fs, resp_band_hz);
        rr_err(i) = abs(rr_est - dataset(i).sample.RR_nominal_bpm);

        if i == 1
            example_true{c} = x_true - mean(x_true);
            example_rec{c}  = x_rec - mean(x_rec);
        end
    end

    medMAE(c) = median(mae);
    rr_ok(c)  = sum(rr_err < 2);

    rows = strcmp(GT.Category, category_name) & ~isnan(GT.SNR_meas_dB);
    if any(rows)
        snr_gap(c) = mean(abs(GT.SNR_meas_dB(rows) - GT.SNR_ref_dB(rows)));
    end
end

%% --- Report ---
fprintf('=== Phase 3 Validation (n = %d samples per category) ===\n\n', num_samples);
fprintf('%-18s %14s %16s %18s\n', 'Category', 'Median MAE(mm)', 'RR within 2 bpm', '|SNR meas - ref| dB');
for c = 1:num_cat
    if isnan(snr_gap(c)), snr_txt = '-'; else, snr_txt = sprintf('%.3f', snr_gap(c)); end
    fprintf('%-18s %14.3f %12d/%d %18s\n', categories{c}, medMAE(c), rr_ok(c), num_samples, snr_txt);
end

Summary = table(categories(:), medMAE, rr_ok, snr_gap, ...
    'VariableNames', {'Category','Median_MAE_mm','RR_within_2bpm_count','SNR_calibration_gap_dB'});
writetable(Summary, 'dataset_output/phase3_validation_summary.csv');
fprintf('\nSaved -> dataset_output/phase3_validation_summary.csv\n');

%% --- Figure 1: RR recovery per category ---
figure('Color','w', 'Name','Phase 3 Validation: RR Recovery', 'Position',[80 80 900 420]);
bar(reordercats(categorical(categories), categories), 100*rr_ok/num_samples, 'FaceColor',[0.11 0.45 0.58]);
ylabel('Samples with RR error < 2 bpm (%)'); ylim([0 105]); grid on;
title('Phase 3: Respiration-Rate Recovery by Impairment Category');
exportgraphics(gcf, 'dataset_output/phase3_validation_summary.png', 'Resolution', 130);

%% --- Figure 2: true vs recovered displacement, Sample 1, every category ---
figure('Color','w', 'Name','Phase 3 Validation: Sample 1', 'Position',[60 60 1150 800]);
for c = 1:num_cat
    subplot(3, 3, c);
    plot(t, example_true{c}, 'b', 'LineWidth', 1.2); hold on;
    plot(t, example_rec{c}, 'r--', 'LineWidth', 1.0); grid on;
    title(categories{c});
    xlabel('Time (s)'); ylabel('mm');
    if c == 1, legend('True', 'Recovered', 'Location', 'best'); end
end
sgtitle('Sample 1: true displacement vs displacement recovered from the impaired radar signal');
