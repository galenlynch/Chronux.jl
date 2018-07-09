function make_spectral_lines(
    timebasis::AbstractVector,
    freqs::AbstractVector{<:Real},
    phasors::AbstractVector{Complex{T}}
) where T<:Number
    nt = length(freqs)
    nt == length(phasors) || throw(
        ArgumentError("freqs and phasors must be same length")
    )
    n = length(timebasis)
    tones = Vector{Vector{T}}(nt)
    for i in 1:nt
        tones[i] = Vector{T}(n)
        _reconstr!(tones[i], freqs[i], phasors[i], timebasis)
    end
    tones
end

function fit_spectral_lines(
    s::AbstractVector{T};
    nfft::Int = nextfastfft(length(s)),
    fs::Real = 1,
    nw::Integer = 4,
    ntapers::Integer = ceil(Int, 2nw) - 1,
    window::Union{AbstractMatrix, Missing} = missing
) where T<:Real
    ns = length(s)
    window = validate_or_make_tapers(window, ns, ntapers, nw, fs)
    ntapers = typeof(ntapers)(size(window, w))
    nfreq = div(nfft, 2) + 1

    input = zeros(fftintype(T), nfft)
    sfft = Array{fftouttype(T)}(nfreq, ntapers)
    fits = zeros(fftouttype(T), nfreq)
    f_log = zeros(Float32, nfreq)

    plan = plan_rfft(input)

    taper_sums = zeros(eltype(window), ntapers)
    for taper_no = 1:ntapers
        @inbounds @simd for elno = 1:ns
            taper_sums[taper_no] += window[elno, taper_no]
            input[elno] = window[elno, taper_no] * s[elno] # tapered input
        end
        DSP.mul!(view(sfft, :, taper_no), plan, input) # do fft transform
        if isodd(taper_no) # If this taper has EVEN symmetry (odd number)
            @inbounds @simd for fno = 1:nfreq
                fits[fno] += taper_sums[taper_no] * sfft[fno, taper_no]
            end
        end
    end
    taper_energy = sum(abs2, taper_sums)
    @inbounds @simd for fno = 1:nfreq
        fits[fno] /= taper_energy
    end
    _line_fstat!(f_log, nfreq, fits, sfft, taper_sums, taper_energy, ntapers)
    if nfreq > 0
        @inbounds @simd for fno = 2:nfreq - 1
            fits[fno] = 2 * fits[fno]
        end
        @inbounds fits[end] = fits[end] * ifelse(iseven(nfft), 1, 2)
    end
    freqs = collect(DSP.rfftfreq(nfft, fs))
    fits, freqs, f_log
end

# Doesn't do error checking, strictly a sub-routine of ftestc
function _line_fstat!(
    f_log, nfreq, fits, sfft, taper_sums, taper_energy, ntapers
)
    # see, e.g., http://www.spectraworks.com/Help/mtmtheory.html for alg
    # Going to build up denominator (psi) first, then numerator (theta)
    nfreq = length(fits)
    for taper_no = 1:ntapers
        @inbounds @simd for fno = 1:nfreq
            f_log[fno] += abs2( # psi term
                sfft[fno, taper_no] - fits[fno] * taper_sums[taper_no]
            )
        end
    end

    dim_coeff = (ntapers - 1) * taper_energy
    @inbounds @simd for fno = 1:nfreq
        f_log[fno] = dim_coeff * abs2(fits[fno]) / f_log[fno]
    end
    dof = 2 * ntapers - 2
    @. f_log = fdistlogccdf(2, dof, f_log) # log of complimentary cdf for f-dist
end

function validate_or_make_tapers(
    window::Missing,
    ns::Integer,
    ntapers::Int = ceil(Int, 2nw) - 1,
    nw::Real = 4,
    fs::Real = 1
)
    make_tapers(ns, nw, ntapers, fs)
end

function validate_or_make_tapers(
    window::AbstractMatrix,
    ns::Integer,
    ntapers::Int = ceil(Int, 2nw) - 1,
    nw::Real = 4,
    fs::Real = 1
)
    taper_ok = check_tapers(window, ns)
    if ! taper_ok
        warn("Tapers are length ", size(window, 1), ", but should be $ns")
        warn("Regenerating tapers...")
        window = make_tapers(ns, nw, ntapers, fs)
    end
    window
end

check_tapers(window::AbstractMatrix, ns::Integer) = size(window, 1) == ns

function make_tapers(
    ns::Integer,
    nw::Real = 4,
    ntapers::Int = ceil(Int, 2nw) - 1,
    fs::Real = 1
)
    dpss(ns, nw, ntapers)::Array{Float64, 2}
end
