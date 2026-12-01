"""
    SolarPosition{T}

Solar position quantities at a single timestamp.

Typically computed from location and weather inputs using `get_solar_position`.

# Fields:

  - `time`: Timestamp associated with this solution
  - `apparent_zenith`: Apparent zenith angle (degrees)
  - `zenith`: Geometric zenith angle (degrees)
  - `apparent_elevation`: Apparent elevation angle (degrees)
  - `elevation`: Geometric elevation angle (degrees)
  - `azimuth`: Azimuth angle (degrees)
  - `equation_of_time`: Equation of time (minutes)
"""
struct SolarPosition{T}
    time::Any
    apparent_zenith::T
    zenith::T
    apparent_elevation::T
    elevation::T
    azimuth::T
    equation_of_time::T

    function SolarPosition(
        time,
        apparent_zenith,
        zenith,
        apparent_elevation,
        elevation,
        azimuth,
        equation_of_time,
    )
        # Promote all numeric outputs to a common type (helps type-stability)
        T = promote_type(
            typeof(apparent_zenith),
            typeof(zenith),
            typeof(apparent_elevation),
            typeof(elevation),
            typeof(azimuth),
            typeof(equation_of_time),
        )

        apz, z, ape, e, az, eot = convert.(
            T,
            (
                apparent_zenith,
                zenith,
                apparent_elevation,
                elevation,
                azimuth,
                equation_of_time,
            ),
        )

        # Example sanity checks (edit/remove as appropriate)
        @assert isfinite(apz) &&
                isfinite(z) &&
                isfinite(ape) &&
                isfinite(e) &&
                isfinite(az) &&
                isfinite(eot) "Non-finite solar position value."
        # optional: enforce typical angle ranges if you want:
        # @assert 0 ≤ z ≤ 180 "zenith out of range"

        return new{T}(time, apz, z, ape, e, az, eot)
    end
end

@inline _sp_apparent_zenith(pos::SP.AbstractApparentSolPos) = pos.apparent_zenith
@inline _sp_apparent_zenith(pos::SP.AbstractSolPos) = pos.zenith

@inline _sp_apparent_elevation(pos::SP.AbstractApparentSolPos) = pos.apparent_elevation
@inline _sp_apparent_elevation(pos::SP.AbstractSolPos) = pos.elevation

function _solarposition_algorithm(
    algorithm,
    weather_data::WeatherSample;
    delta_t,
    atmos_refract,
    pressure_scale::Real,
)
    if algorithm === :SPA
        ismissing(weather_data.pressure) &&
            throw(ArgumentError("weather_data.pressure is missing; SPA requires pressure."))

        ismissing(weather_data.temp_air) &&
            throw(ArgumentError("weather_data.temp_air is missing; SPA requires temp_air."))

        pressure = pressure_scale * Float64(weather_data.pressure)
        temperature = Float64(weather_data.temp_air)

        kwargs = (pressure = pressure, temperature = temperature)

        if delta_t !== nothing
            kwargs = merge(kwargs, (delta_t = Float64(delta_t),))
        end

        if atmos_refract !== nothing
            kwargs = merge(kwargs, (atmos_refract = Float64(atmos_refract),))
        end

        return SP.SPA(; kwargs...)

    elseif algorithm isa Function
        if delta_t !== nothing || atmos_refract !== nothing
            throw(
                ArgumentError(
                    "`delta_t` and `atmos_refract` are only applied when `algorithm = :SPA`. " *
                    "When passing an algorithm function, include those settings inside the function.",
                ),
            )
        end

        return algorithm(weather_data)

    elseif algorithm isa SP.SolarAlgorithm
        if delta_t !== nothing || atmos_refract !== nothing
            throw(
                ArgumentError(
                    "`delta_t` and `atmos_refract` are only applied when `algorithm = :SPA`. " *
                    "When passing a SolarPosition.jl algorithm object, configure it directly, e.g. " *
                    "`algorithm = SP.SPA(delta_t = 67.0, atmos_refract = -0.5667)`.",
                ),
            )
        end

        return algorithm

    else
        throw(
            ArgumentError(
                "algorithm must be `:SPA`, a SolarPosition.jl SolarAlgorithm, " *
                "or a function mapping `WeatherSample -> SolarAlgorithm`.",
            ),
        )
    end
end

function _get_solar_position(
    obs,
    weather_data::WeatherSample;
    algorithm = :SPA,
    delta_t = nothing,
    atmos_refract = nothing,
    pressure_scale::Real = 1.0,
)
    time_utc = DateTime(astimezone(weather_data.time, TimeZone("UTC")))

    alg = _solarposition_algorithm(
        algorithm,
        weather_data;
        delta_t = delta_t,
        atmos_refract = atmos_refract,
        pressure_scale = pressure_scale,
    )

    sp = SP.solar_position(obs, time_utc, alg)

    return SolarPosition(
        time_utc,
        _sp_apparent_zenith(sp),
        sp.zenith,
        _sp_apparent_elevation(sp),
        sp.elevation,
        sp.azimuth,
        0.0,
    )
end

"""
    get_solar_position(
        lat::Real,
        lon::Real,
        elev::Real,
        weather_data::WeatherSample;
        algorithm=:SPA,
        delta_t=nothing,
        atmos_refract=nothing,
        pressure_scale::Real=1.0
    ) -> SolarPosition

    get_solar_position(
        lat::Real,
        lon::Real,
        elev::Real,
        weather_data::AbstractArray{<:WeatherSample};
        algorithm=:SPA,
        delta_t=nothing,
        atmos_refract=nothing,
        pressure_scale::Real=1.0
    ) -> Vector{<:SolarPosition}

Compute solar position quantities using SolarPosition.jl, returning results in
PVlib.jl's `SolarPosition` output format.

The input `weather_data` must provide `time` as a `ZonedDateTime` and the
meteorological quantities needed for refraction: `pressure` and `temp_air`.
The timestamp is converted to UTC before being passed to SolarPosition.jl.

This wrapper is intended as a transition path for using SolarPosition.jl internally
while preserving the existing PVlib.jl `SolarPosition` struct output format.

# Arguments:

  - `lat`: Observer latitude, in degrees.
  - `lon`: Observer longitude, in degrees.
  - `elev`: Observer elevation, in meters.
  - `weather_data`: Either a `WeatherSample` for a single timestamp or an array of `WeatherSample` values for a time series.
  - `algorithm`: SolarPosition.jl algorithm selector. Use `:SPA` to construct `SP.SPA` from each weather sample. Alternatively, pass a fully configured SolarPosition.jl algorithm object such as `SP.PSA()`, `SP.NOAA()`, or `SP.SPA(...)`, or a function mapping `WeatherSample -> SolarAlgorithm`.
  - `delta_t`: Optional ΔT value passed to `SP.SPA` when `algorithm = :SPA`. If `nothing`, SolarPosition.jl's default is used.
  - `atmos_refract`: Optional atmospheric refraction parameter passed to `SP.SPA` when `algorithm = :SPA`. If `nothing`, SolarPosition.jl's default is used.
  - `pressure_scale`: Multiplicative factor applied to `weather_data.pressure` before passing it to SolarPosition.jl. Use `1.0` when pressure is already in Pa, or `100.0` when pressure is in hPa/mbar.

# Returns:

  - `SolarPosition` for a single `WeatherSample`, or `Vector{<:SolarPosition}` for a time series.
    Angles are in degrees. `equation_of_time` is set to `0.0` because it is not provided by this SolarPosition.jl wrapper path.

```jldoctest
julia> using Dates
       using TimeZones

julia> w = WeatherSample{Float64}(
           ZonedDateTime(2020, 6, 1, 12, 0, 0, TimeZone("UTC")),
           1.0,       # ghi
           1.0,       # dni
           1.0,       # dhi
           20.0,      # temp_air
           missing,   # temp_dew
           1.0,       # relative_humidity
           101325.0,  # pressure
           1.0,       # wind_speed
           1.0,       # wind_direction
           missing,   # albedo
       );

julia> sp = get_solar_position(35.1, -106.6, 1600.0, w);

julia> (0.0 <= sp.azimuth < 360.0) && (0.0 <= sp.apparent_zenith <= 180.0)
true

julia> isfinite(sp.apparent_elevation)
true
```
"""
function get_solar_position(
    latitude::Real,
    longitude::Real,
    altitude::Real,
    weather_data::WeatherSample;
    algorithm = :SPA,
    delta_t = nothing,
    atmos_refract = nothing,
    pressure_scale::Real = 1.0,
)
    obs = SP.Observer(latitude, longitude, altitude)

    return _get_solar_position(
        obs,
        weather_data;
        algorithm = algorithm,
        delta_t = delta_t,
        atmos_refract = atmos_refract,
        pressure_scale = pressure_scale,
    )
end

function get_solar_position(
    latitude::Real,
    longitude::Real,
    altitude::Real,
    weather_data::AbstractArray{<:WeatherSample};
    algorithm = :SPA,
    delta_t = nothing,
    atmos_refract = nothing,
    pressure_scale::Real = 1.0,
)
    obs = SP.Observer(latitude, longitude, altitude)
    weather_vec = vec(weather_data)

    return [
        _get_solar_position(
            obs,
            w;
            algorithm = algorithm,
            delta_t = delta_t,
            atmos_refract = atmos_refract,
            pressure_scale = pressure_scale,
        ) for w in weather_vec
    ]
end

# SolarPosition pretty printer (shared implementation)
function _show_solpos_pretty(io::IO, sp::SolarPosition)
    println(io, "SolarPosition at ", sp.time)
    println(io, "────────────────────────────")
    println(io, "apparent_zenith    │ ", sp.apparent_zenith)
    println(io, "zenith             │ ", sp.zenith)
    println(io, "apparent_elevation │ ", sp.apparent_elevation)
    println(io, "elevation          │ ", sp.elevation)
    println(io, "azimuth            │ ", sp.azimuth)
    println(io, "equation_of_time   │ ", sp.equation_of_time)
end

function Base.show(io::IO, sp::SolarPosition)
    _show_solpos_pretty(io, sp)
end

function Base.show(io::IO, ::MIME"text/plain", sp::SolarPosition)
    _show_solpos_pretty(io, sp)
end

# SolarPosition vector pretty printer (shared implementation)
function _show_solpos_vec_pretty(io::IO, v::AbstractVector{<:SolarPosition})
    header = [
        "time",
        "apparent_zenith",
        "zenith",
        "apparent_elevation",
        "elevation",
        "azimuth",
        "equation_of_time",
    ]
    _show_table(
        io,
        "SolarPosition",
        header,
        i -> begin
            x = v[i]
            [
                string(x.time),
                string(x.apparent_zenith),
                string(x.zenith),
                string(x.apparent_elevation),
                string(x.elevation),
                string(x.azimuth),
                string(x.equation_of_time),
            ]
        end,
        length(v),
    )
end

function Base.show(io::IO, v::AbstractVector{<:SolarPosition})
    _show_solpos_vec_pretty(io, v)
end

function Base.show(io::IO, ::MIME"text/plain", v::AbstractVector{<:SolarPosition})
    _show_solpos_vec_pretty(io, v)
end
