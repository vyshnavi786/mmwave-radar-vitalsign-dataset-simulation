function [x_resp, f_resp_inst] = generate_respiration(t, RR0_bpm, RR_drift_amp_bpm, RR_drift_freq_hz, A_resp_mm)
% GENERATE_RESPIRATION Generates a synthetic respiration-induced
% chest-wall displacement waveform using phase integration of a slowly
% time-varying respiration rate.
%
% Physiological model (as defined in the system design):
%   f_resp(t) = f0 + df*sin(2*pi*f_drift*t)     -> instantaneous rate (Hz)
%   theta(t)  = integral( 2*pi*f_resp(t) ) dt   -> instantaneous phase
%   x_resp(t) = A_resp * sin(theta(t))          -> displacement (mm)
%
% Inputs:
%   t                  - time vector (seconds), row vector
%   RR0_bpm            - nominal respiration rate (breaths per minute)
%   RR_drift_amp_bpm   - amplitude of slow RR drift (bpm)
%   RR_drift_freq_hz   - frequency of the slow RR drift (Hz)
%   A_resp_mm          - respiration displacement amplitude (mm)
%
% Outputs:
%   x_resp             - respiration displacement waveform (mm)
%   f_resp_inst        - instantaneous respiration rate (Hz), for ground truth

f0 = RR0_bpm / 60;                      % nominal rate: bpm -> Hz
df = RR_drift_amp_bpm / 60;             % drift amplitude in Hz

% Slowly time-varying instantaneous respiration rate
f_resp_inst = f0 + df * sin(2*pi*RR_drift_freq_hz*t);

% Phase integration: theta(t) = ∫ 2*pi*f(t) dt
theta_resp = 2*pi*cumtrapz(t, f_resp_inst);

% Respiration displacement
x_resp = A_resp_mm * sin(theta_resp);

end
