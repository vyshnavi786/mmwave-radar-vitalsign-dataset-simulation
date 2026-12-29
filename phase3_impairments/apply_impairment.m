function [s_out, x_extra_mm, info] = apply_impairment(radar, t, radar_params, category_name, seed)
% APPLY_IMPAIRMENT Applies one real-world impairment category to a
% Phase 2 simulated radar signal (4-channel complex baseband).
%
% Categories:
%   'Normal'             no impairment (reference)
%   'Noise'              receiver noise, SNR 15..30 dB
%   'LowSNR'             receiver noise, SNR -5..15 dB
%   'BodySway'           strong slow body sway (4..10 mm)
%   'SuddenMotion'       1-3 transient body-motion events (5..20 mm)
%   'Multipath'          1-3 delayed, attenuated reflected paths
%   'Clutter'            static clutter + hardware DC leakage
%   'DebrisAttenuation'  echo attenuated by rubble (x0.15..0.40) against
%                        a FIXED receiver noise floor (disaster scenario)
%   'Combined'           all of the above together (hardest case)
%
% SNR definition (important): the noise floor is always defined relative
% to the UNATTENUATED target echo (power = 1). With debris attenuation the
% EFFECTIVE SNR of the vital-sign echo is therefore SNR_ref + 20*log10(att).
%
% Inputs:
%   radar         - Phase 2 radar struct (fields: s, R, R0, theta_deg)
%   t             - time vector (s), row vector
%   radar_params  - struct with lambda, d_rx, num_rx
%   category_name - one of the names above
%   seed          - RNG seed (makes every sample reproducible)
%
% Outputs:
%   s_out      - impaired complex signal, [num_rx x N]
%   x_extra_mm - extra body displacement added (sway/motion), mm, 1 x N
%   info       - struct with the injected parameters (for the CSV log)

rng(seed);

lambda = radar_params.lambda;
d_rx   = radar_params.d_rx;
num_rx = radar_params.num_rx;

N  = numel(t);
T  = t(end);
if isfield(radar, 'R0')
    R0 = radar.R0;                        % per-sample baseline distance (m)
else
    R0 = radar_params.R0;                 % older Phase 2 dataset: fixed R0
end
x_mm = (radar.R - R0) * 1000;            % chest displacement (mm), 1 x N

% --- Which impairments does this category use? ---
use_noise = false; use_sway = false; use_motion = false;
use_mp = false; use_clutter = false; use_debris = false;
snr_ref_range = [NaN NaN];

switch category_name
    case 'Normal'
    case 'Noise'
        use_noise = true;  snr_ref_range = [15 30];
    case 'LowSNR'
        use_noise = true;  snr_ref_range = [-5 15];
    case 'BodySway'
        use_sway = true;
    case 'SuddenMotion'
        use_motion = true;
    case 'Multipath'
        use_mp = true;
    case 'Clutter'
        use_clutter = true;
    case 'DebrisAttenuation'
        use_debris = true; use_noise = true; snr_ref_range = [20 30];
    case 'Combined'
        use_noise = true; use_sway = true; use_motion = true;
        use_mp = true; use_clutter = true; use_debris = true;
        snr_ref_range = [20 30];
    otherwise
        error('Unknown category: %s', category_name);
end

info = struct('SNR_ref_dB', NaN, 'SNR_eff_dB', NaN, 'SNR_meas_dB', NaN, ...
              'Attenuation', 1, 'ExtraSway_mm', 0, 'NumMotionEvents', 0, ...
              'NumMultipath', 0, 'ClutterAmp', 0, 'DCLeak', 0);

s = radar.s;                              % [num_rx x N], unit-amplitude echo
x_extra_mm = zeros(1, N);

% --- Strong body sway (slow, large) ---
if use_sway
    A = 4 + 6*rand();                     % 4..10 mm
    f = 0.05 + 0.2*rand();                % 0.05..0.25 Hz
    x_extra_mm = x_extra_mm ...
        + A*sin(2*pi*f*t + 2*pi*rand()) ...
        + 0.5*A*sin(2*pi*1.7*f*t + 2*pi*rand());
    info.ExtraSway_mm = A;
end

% --- Sudden motion events (bump = returns to baseline, or posture-shift step) ---
if use_motion
    nEv = randi([1 3]);
    for k = 1:nEv
        D  = 0.3 + 0.7*rand();                    % event duration (s)
        t0 = 0.5 + rand()*(T - D - 1.0);          % start time (s)
        A  = (5 + 15*rand()) * sign(rand() - 0.5);% 5..20 mm, random direction
        u  = min(max((t - t0)/D, 0), 1);
        if rand() < 0.5
            burst = A*0.5*(1 - cos(2*pi*u));      % bump, returns to baseline
        else
            burst = A*0.5*(1 - cos(pi*u));        % posture-shift step
        end
        x_extra_mm = x_extra_mm + burst;
    end
    info.NumMotionEvents = nEv;
end

% Extra displacement phase-modulates the main echo on every channel
s = s .* exp(1j * 4*pi*(x_extra_mm/1000) / lambda);

% --- Multipath: delayed, attenuated copies that also follow the chest ---
if use_mp
    nMP = randi([1 3]);
    x_total_m = (x_mm + x_extra_mm) / 1000;
    for k = 1:nMP
        a_k  = 0.2 + 0.4*rand();                  % relative amplitude
        d_k  = 0.1 + 0.5*rand();                  % extra path length (m)
        al_k = deg2rad(20 + 40*rand());           % reflection geometry factor
        th_k = deg2rad(-30 + 60*rand());          % arrival angle
        ph_k = 4*pi*(R0 + d_k + x_total_m*cos(al_k)) / lambda;
        for m = 1:num_rx
            s(m,:) = s(m,:) + a_k*exp(1j*(ph_k + 2*pi*(m-1)*d_rx*sin(th_k)/lambda));
        end
    end
    info.NumMultipath = nMP;
end

% --- Debris attenuation of the echo (noise floor is added afterwards) ---
if use_debris
    att = 0.15 + 0.25*rand();                     % 0.15..0.40
    s = s * att;
    info.Attenuation = att;
end

% --- Static clutter + hardware DC leakage (constant complex offsets) ---
if use_clutter
    Ac   = 0.5 + 1.5*rand();                      % clutter amplitude vs unit echo
    th_c = deg2rad(-40 + 80*rand());
    psi  = 2*pi*rand();
    L    = 0.05 + 0.15*rand();                    % DC leakage magnitude
    for m = 1:num_rx
        s(m,:) = s(m,:) + Ac*exp(1j*(psi + 2*pi*(m-1)*d_rx*sin(th_c)/lambda)) ...
                        + L*exp(1j*2*pi*rand());
    end
    info.ClutterAmp = Ac;
    info.DCLeak     = L;
end

% --- Receiver noise (independent on every channel) ---
if use_noise
    snr_ref   = snr_ref_range(1) + diff(snr_ref_range)*rand();
    noise_var = 10^(-snr_ref/10);                 % vs UNATTENUATED echo power (=1)
    noise = sqrt(noise_var/2) * (randn(num_rx, N) + 1j*randn(num_rx, N));
    s = s + noise;

    info.SNR_ref_dB  = snr_ref;
    info.SNR_eff_dB  = snr_ref + 20*log10(info.Attenuation);
    info.SNR_meas_dB = 10*log10(1 / mean(abs(noise(:)).^2));
end

s_out = s;

end
