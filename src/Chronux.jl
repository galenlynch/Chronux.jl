module Chronux

using DSP, StatsFuns, Missings

export
    fit_spectral_lines

include("mixed_spectral.jl")
include("util.jl")

end # module
