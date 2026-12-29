function radar = simulate_radar_signal(t, x_total_mm, radar_params, seed)
% SIMULATE_RADAR_SIGNAL Converts a chest-wall displacement signal x(t)
% into a simulated 77 GHz FMCW radar baseband signal, with a simulated
% 4-channel receive-antenna array response.
%
% Physics implemented (matches Section 3.7 of the thesis methodology):
%   R(t)      = R0 + x(t)                  instantaneous range (m)
%   f_beat(t) = 2*B*R(t) / (c*T_chirp)      FMCW beat frequency (Hz)
%   phi(t)    = 4*pi*R(t) / lambda          round-trip phase (rad)
%   s(t)      = exp(j*phi(t))               complex baseband signal
%
% A linear array phase term is added per receive channel to emulate a
% uniform linear Rx array (spacing d_rx) observing the target at a
% (randomized) angle of arrival theta.
%
% Inputs:
%   t             - time vector (s), from the Phase 1 sample
%   x_total_mm    - combined chest-wall displacement (mm), Phase 1 sample.x_total
%   radar_params  - struct with fields: c, fc, lambda, B, T_chirp, R0,
%                   num_rx, d_rx
%   seed          - RNG seed (randomizes the angle of arrival per sample)
%
% Output: radar struct with fields:
%   R         - instantaneous range (m), 1 x N
%   f_beat    - FMCW beat frequency (Hz), 1 x N
%   phi       - round-trip phase (rad), 1 x N (reference/boresight phase)
%   s         - complex baseband signal, [num_rx x N] (one row per Rx channel)
%   theta_deg - simulated angle of arrival used for the Rx array (deg)

if nargin >= 4 && ~isempty(seed)
    rng(seed);
end

c       = radar_params.c;
lambda  = radar_params.lambda;
B       = radar_params.B;
T_chirp = radar_params.T_chirp;
R0      = radar_params.R0;
num_rx  = radar_params.num_rx;
d_rx    = radar_params.d_rx;

x_total_m = x_total_mm / 1000;              % mm -> m

R      = R0 + x_total_m;                     % instantaneous range (m)
f_beat = (2*B*R) / (c*T_chirp);              % FMCW beat frequency (Hz)
phi    = (4*pi*R) / lambda;                  % round-trip phase (rad)

theta_deg = -10 + 20*rand();                 % random angle-of-arrival, +-10 deg
theta_rad = deg2rad(theta_deg);

s = zeros(num_rx, length(t));
for m = 1:num_rx
    array_phase = 2*pi*(m-1)*d_rx*sin(theta_rad)/lambda;
    s(m,:) = exp(1j*(phi + array_phase));
end

radar.R         = R;
radar.f_beat    = f_beat;
radar.phi       = phi;
radar.s         = s;
radar.theta_deg = theta_deg;

end
