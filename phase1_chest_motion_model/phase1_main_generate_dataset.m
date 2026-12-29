


























































%% PHASE 1 - PHYSIOLOGICAL CHEST-WALL MOTION MODELING
% Generates a dataset of synthetic chest-wall displacement waveforms
% (respiration + heartbeat + body sway)
% input for the Phase 2 (77 GHz FMCW radar-physics simulation) stage.


clear; clc; close all;

%% Configuration parameters
params.fs               = 1000;         % sampling frequency (Hz)
params.duration         = 20;           % duration per sample (s)

params.RR_range_bpm     = [10 30];      % nominal respiration rate range
params.HR_range_bpm     = [50 120];     % nominal heart rate range

params.RR_drift_amp_bpm = 2;            % slow RR drift amplitude (bpm)
params.HR_drift_amp_bpm = 5;            % slow HR drift amplitude / HRV (bpm)
params.drift_freq_hz    = 0.05;         % ~20 s slow-drift cycle

params.A_resp_range_mm  = [4 12];       % respiration displacement amplitude
params.A_heart_range_mm = [0.2 0.5];    % heartbeat displacement amplitude
params.A_sway_range_mm  = [0.5 3];      % body-sway displacement amplitude
params.f_sway_hz        = 0.1;          % sway low-frequency content

num_samples = 100;

%%  Generate dataset
dataset = struct([]);
ground_truth = table('Size', [num_samples 7], ...
    'VariableTypes', {'double','double','double','double','double','double','double'}, ...
    'VariableNames', {'SampleID','RR_bpm','HR_bpm','A_resp_mm','A_heart_mm','A_sway_mm','Total_displacement_range_mm'});

for i = 1:num_samples
    sample = generate_chest_motion_sample(params, i);  
    dataset(i).sample = sample;

    ground_truth.SampleID(i)   = i;
    ground_truth.RR_bpm(i)     = sample.RR_nominal_bpm;
    ground_truth.HR_bpm(i)     = sample.HR_nominal_bpm;
    ground_truth.A_resp_mm(i)  = sample.A_resp_mm;
    ground_truth.A_heart_mm(i) = sample.A_heart_mm;
    ground_truth.A_sway_mm(i)  = sample.A_sway_mm;
    ground_truth.Total_displacement_range_mm(i) = max(sample.x_total) - min(sample.x_total);
end

fprintf('Generated %d synthetic chest-wall motion samples.\n', num_samples);

%%  Save outputs 
if ~exist('dataset_output', 'dir')
    mkdir('dataset_output');
end
save('dataset_output/phase1_chest_motion_dataset.mat', 'dataset', 'params');
writetable(ground_truth, 'dataset_output/phase1_ground_truth.csv');

fprintf('Saved dataset  -> dataset_output/phase1_chest_motion_dataset.mat\n');
fprintf('Saved GT log   -> dataset_output/phase1_ground_truth.csv\n');

%%  Visualize one example sample
example = dataset(1).sample;

figure('Name','Phase 1: Example Chest-Wall Motion Sample','Color','w');

subplot(4,1,1);
plot(example.t, example.x_resp, 'b'); grid on;
title(sprintf('Respiration Displacement (RR = %d bpm)', example.RR_nominal_bpm));
ylabel('mm');

subplot(4,1,2);
plot(example.t, example.x_heart, 'r'); grid on;
title(sprintf('Heartbeat Displacement (HR = %d bpm)', example.HR_nominal_bpm));
ylabel('mm');

subplot(4,1,3);
plot(example.t, example.x_sway, 'k'); grid on;
title('Body Sway Displacement');
ylabel('mm');

subplot(4,1,4);
plot(example.t, example.x_total, 'm'); grid on;
title('Combined Chest-Wall Displacement:  x(t) = x_{resp} + x_{heart} + x_{sway}');
xlabel('Time (s)'); ylabel('mm');

sgtitle('Phase 1: Synthetic Chest-Wall Motion Components');

