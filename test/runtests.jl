using Chronux, DSP, GLUtilities
@static if VERSION < v"0.7.0-DEV.2005"
    using Base.Test
else
    using Test
end

function make_test_tone(N, fs, amp, snr, tonef, tonep)
    t = (0:(N - 1)) / fs
    tone = amp * snr * cos.(tonep + 2 * pi * tonef * t)
    noise = (1 - snr) * amp * randn(N)
    test_tone = tone + noise
    t, test_tone, tone, noise
end

function reconstr(freq::Real, phasor::Complex, timebasis::AbstractVector, fs::Real)
    sig = abs(phasor) * cos.(2 * pi * freq * timebasis + angle(phasor))
end

const amp = 5
const snr = 0.8
const N = 2000
const fs = 100

const tonef = 2.0
const tonep = pi

const t, test_tone, tone, noise = make_test_tone(N, fs, amp, snr, tonef, tonep)

const window = dpss(N, 4, 7)

@testset "mixed_spectral" begin

    fit_spectral_lines(test_tone; fs = fs)
    A, flog = fit_spectral_lines(test_tone; fs = fs, window = window)
end

const A, freqs, flog = fit_spectral_lines(test_tone; fs = fs, window = window)

const pthresh = log(0.05/N)
const fpeaks = local_extrema(flog, <)
const sig_idx = find(flog .<= pthresh)[1]
const rec_sig = reconstr(freqs[sig_idx], A[sig_idx], t, fs)

sig_idx = 41

const t, test_tone, tone, noise = make_test_tone(N, fs, amp, snr, tonef, tonep)
const A, freqs, flog = fit_spectral_lines(test_tone; fs = fs, window = window)
const rec_sig = reconstr(freqs[sig_idx], A[sig_idx], t, fs)
plot(t, rec_sig)
plot(t, tone)
