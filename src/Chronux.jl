module Chronux

using DSP: DSP, dpss, fftintype, fftouttype, freq, nextfastfft
using FFTW: FFTW, plan_rfft
using StatsFuns: StatsFuns, fdistlogccdf

export
    fit_spectral_lines

include("mixed_spectral.jl")
include("util.jl")

end # module
