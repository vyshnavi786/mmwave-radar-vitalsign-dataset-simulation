function rate_bpm = estimate_rate_hann(x, fs, band_bpm)
% ESTIMATE_RATE_HANN Dominant rate (per minute) of a signal inside a band.
%
% The linear trend is removed, a Hann window suppresses leakage from the
% much larger respiration component into the heart-rate band, and the FFT is
% zero-padded so the peak can be located more finely than 1/duration.
%
% Inputs:
%   x         - signal (vector), e.g. chest displacement recovered from radar
%   fs        - sampling rate of x (Hz)
%   band_bpm  - [low high] search band in beats/breaths per minute
% Output:
%   rate_bpm  - rate at the strongest spectral peak inside the band

x = x(:);
n = (0:numel(x)-1).';
x = x - polyval(polyfit(n, x, 1), n);                 % remove linear trend

w = 0.5 - 0.5*cos(2*pi*n/(numel(x)-1));               % Hann window

nfft = 2^nextpow2(numel(x) * 8);
X = abs(fft(x .* w, nfft));
k = (0:nfft-1).';
f_bpm = k * (fs/nfft) * 60;

in_band = (f_bpm >= band_bpm(1)) & (f_bpm <= band_bpm(2)) & (k <= nfft/2);
[~, idx] = max(X .* in_band);
rate_bpm = f_bpm(idx);

end
