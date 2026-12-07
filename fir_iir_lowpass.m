%% FIR and IIR low-pass filters from scratch
% Windowed-sinc FIR (Hamming) and first-order IIR (RC equivalent), both with
% a 40 rad/s cutoff, applied to three tones plus a ramp. Only base MATLAB is
% used (no Signal Processing Toolbox).
clc; clear; close all;

%% Parameters
fs = 1000;              % sampling frequency (Hz)
n  = 10000;             % number of samples (10 s)
t  = (0:n-1) / fs;      % time vector (s)
Ts = 1 / fs;            % sample period (s)
wc = 40;                % cutoff frequency (rad/s)
k  = 401;               % FIR length; odd, so the group delay is an integer
w  = 5;                 % base frequency (rad/s)

%% Test signal: three tones, each riding on a ramp
tone_w  = [2*w, 20*w, 40*w];                      % 10, 100, 200 rad/s
ramp    = 3 * t;
signals = cos(tone_w.' * t) + repmat(ramp, numel(tone_w), 1);   % one row per signal
x       = sum(signals, 1);                        % input to both filters
% What an ideal low-pass at 40 rad/s would leave: the 10 rad/s tone and the summed ramps
x_ideal = cos(tone_w(1) * t) + 3 * numel(tone_w) * t;

figure;
plot(t, signals.'); hold on;
plot(t, x, 'k', 'LineWidth', 1.5); hold off; grid on;
title('Input signals and their sum');
xlabel('Time (s)'); ylabel('Amplitude');
legend('10 rad/s + ramp', '100 rad/s + ramp', '200 rad/s + ramp', 'Sum', 'Location', 'northwest');

%% FIR filter: windowed sinc, Hamming window
fcn = wc / (pi * fs);                  % cutoff as a fraction of Nyquist
m   = (0:k-1) - (k-1)/2;               % tap index centred on zero
arg = fcn * m;
h_ideal = fcn * ones(1, k);            % sinc(0) = 1 at the centre tap
nz = (arg ~= 0);
h_ideal(nz) = fcn * sin(pi * arg(nz)) ./ (pi * arg(nz));   % normalized sinc

win = 0.54 - 0.46 * cos(2*pi*(0:k-1) / (k-1));             % Hamming window
b   = h_ideal .* win;
b   = b / sum(b);                      % unity gain at DC

% Direct-form convolution, written by hand and looped over taps (not samples)
y_full = zeros(1, n + k - 1);
for j = 1:k
    y_full(j : j+n-1) = y_full(j : j+n-1) + b(j) * x;
end
fprintf('Hand-written convolution vs conv(): max difference = %.2e\n', ...
        max(abs(y_full - conv(x, b))));

% Remove the linear-phase delay so the output lines up with the input
delay = (k - 1) / 2;                   % samples
y_fir = y_full(delay + 1 : delay + n);
valid = (delay + 1) : (n - delay);     % samples where the filter has full input history

%% IIR filter: first-order RC low-pass, backward-Euler discretization
tau   = 1 / wc;                        % 0.025 s
R_1   = 1000;                          % ohms
C_1   = tau / R_1;                     % 25 uF gives tau = 0.025 s
alpha = tau / (tau + Ts);
y_iir = zeros(1, n);
y_iir(1) = x(1);
for i = 2:n
    y_iir(i) = (1 - alpha) * x(i) + alpha * y_iir(i-1);
end

%% Time-domain comparison
figure;
plot(t, x, 'Color', [0.75 0.75 0.75]); hold on;
plot(t, x_ideal, 'k--', 'LineWidth', 1);
plot(t, y_fir, 'r', 'LineWidth', 1.5);
plot(t, y_iir, 'b', 'LineWidth', 1.5);
xline(t(valid(1)), ':'); xline(t(valid(end)), ':');
hold off; grid on;
title('FIR vs IIR output (dotted lines mark the FIR valid region)');
xlabel('Time (s)'); ylabel('Amplitude');
legend('Input sum', 'Ideal low-pass', 'FIR (delay removed)', 'IIR', 'Location', 'northwest');

%% Frequency responses
Nfft  = 2^16;
om    = (0:Nfft/2) * 2*pi*fs / Nfft;    % rad/s
H_fir = fft(b, Nfft);
H_fir = H_fir(1 : Nfft/2 + 1);
H_iir = (1 - alpha) ./ (1 - alpha * exp(-1j * om / fs));
mag_fir_dB = 20 * log10(abs(H_fir) + eps);
mag_iir_dB = 20 * log10(abs(H_iir));

figure;
plot(om, mag_fir_dB, 'r', 'LineWidth', 1.5); hold on;
plot(om, mag_iir_dB, 'b', 'LineWidth', 1.5);
xline(wc, 'k--');
hold off; grid on;
xlim([0 400]); ylim([-90 5]);
title('Magnitude response');
xlabel('Frequency (rad/s)'); ylabel('Magnitude (dB)');
legend('FIR (401 taps, Hamming)', 'IIR (1st order)', 'Cutoff', 'Location', 'southwest');

%% Numbers
att_fir = interp1(om, mag_fir_dB, tone_w);
att_iir = interp1(om, mag_iir_dB, tone_w);
rms_fir = sqrt(mean((y_fir(valid) - x_ideal(valid)).^2));
rms_iir = sqrt(mean((y_iir(valid) - x_ideal(valid)).^2));
fprintf('\nFIR: %d taps, group delay %.3f s, gain at cutoff %.1f dB\n', ...
        k, delay / fs, interp1(om, mag_fir_dB, wc));
fprintf('Gain at %3d / %3d / %3d rad/s:  FIR %6.1f / %6.1f / %6.1f dB   IIR %6.1f / %6.1f / %6.1f dB\n', ...
        tone_w, att_fir, att_iir);
fprintf('RMS error vs ideal low-pass (FIR valid region): FIR %.4f, IIR %.4f\n', rms_fir, rms_iir);
fprintf('The IIR output lags the ramp by about tau * slope = %.3f.\n', tau * 3 * numel(tone_w));
