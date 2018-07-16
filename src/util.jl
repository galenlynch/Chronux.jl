function reconstr(
    freq::Real, phasor::Complex{T}, timebasis::AbstractVector
) where T<:Number
    out = zeros(T, length(timebasis))
    _reconstr!(out, freq, phasor, timebasis)
    out
end
function reconstr!(
    out::AbstractVector{T},
    freq::Real,
    phasor::Complex{T},
    timebasis::AbstractVector
) where T
    size(out) == size(timebasis) || throw(
        ArugmentError("out and timebasis must be the same size")
    )
    _reconstr!(out, freq, phasor, timebasis)
end
function _reconstr!(
    out::AbstractVector{T},
    freq::Real,
    phasor::Complex{T},
    timebasis::AbstractVector
) where T
    amp = abs(phasor)
    phase = angle(phasor)
    @inbounds @simd for i in 1:length(out)
        out[i] += amp * cos.(2 * pi * freq * timebasis[i] + phase)
    end
    nothing
end

