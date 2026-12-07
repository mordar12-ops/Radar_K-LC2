# FIR and IIR low-pass filters in MATLAB

Two low-pass filters with a 40 rad/s cutoff, written from scratch in base MATLAB (no Signal Processing Toolbox), applied to three tones plus a ramp.

| Filter | Design | Notes |
|---|---|---|
| FIR | 401-tap windowed sinc, Hamming window, unity DC gain | Linear phase, group delay 0.2 s (200 samples), removed before plotting. The convolution is written by hand and checked against `conv`. |
| IIR | First-order RC low-pass, backward-Euler discretization | `tau = 1/wc = 25 ms` (R = 1 kOhm, C = 25 uF), `alpha = tau / (tau + Ts)`. |

Test signal at fs = 1 kHz: `cos(10t)`, `cos(100t)` and `cos(200t)`, each on a `3t` ramp, summed. An ideal 40 rad/s low-pass keeps the 10 rad/s tone and the summed ramp (`9t`).

## Run

```
fir_iir_lowpass.m
```

The script produces three figures (input signals, time-domain comparison, magnitude response) and prints the gains at each tone, the group delay and the RMS error of each filter against the ideal output.

## Design notes

- The windowed-sinc design is 6 dB down at the cutoff, not 3 dB. The first-order IIR is 3 dB down there.
- The FIR output is only valid where the filter has its full input history, which excludes 200 samples at each end. The script marks that region on the plot.
- A first-order low-pass lags a ramp by `tau * slope`, so the IIR output sits about 0.225 below the ideal ramp. The FIR has no such offset after the delay is removed.
- The sampling rate is chosen so the filter lengths stay small. A 6 Hz cutoff at a very high sampling rate would need thousands of taps for the same transition width.
