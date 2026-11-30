
const DEFAULT_ABS_DELTA = 1.0e-6
const DEFAULT_KS_HARDNESS = 50.0

pv_smooth_abs(x; delta::Real=DEFAULT_ABS_DELTA) =
    abs_smooth(x, delta * one(x))

pv_smooth_max(a, b; hardness::Real=DEFAULT_KS_HARDNESS) =
    ksmax([a, b], hardness)

pv_smooth_min(a, b; hardness::Real=DEFAULT_KS_HARDNESS) =
    ksmin([a, b], hardness)

pv_smooth_clamp(x, lo, hi; hardness::Real=DEFAULT_KS_HARDNESS) =
    pv_smooth_min(
        pv_smooth_max(x, lo; hardness=hardness),
        hi;
        hardness=hardness,
    )

pv_smooth_step(x; hardness::Real=DEFAULT_KS_HARDNESS) =
    (one(x) + tanh(hardness * x)) / 2

datapath(parts...) = joinpath(pkgdir(@__MODULE__), "data", parts...)

@inline _value_at(x::Real, ii) = x
@inline _value_at(x::AbstractVector, ii) = x[ii]

function _check_length(name::AbstractString, x::AbstractVector, n::Integer)
    length(x) == n || throw(
        DimensionMismatch(
            "$name has length $(length(x)) but expected $n",
        ),
    )

    return nothing
end

_check_length(name::AbstractString, x::Real, n::Integer) = nothing

@inline _value_at(x::WeatherSample, ii) = x
@inline _value_at(x::SolarPosition, ii) = x

_check_length(name::AbstractString, x::WeatherSample, n::Integer) = nothing
_check_length(name::AbstractString, x::SolarPosition, n::Integer) = nothing