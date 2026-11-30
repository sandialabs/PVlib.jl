"""
    TotalIrradiance{T}

Total plane-of-array (POA) irradiance components for a single timestamp.

Typically computed from weather inputs and solar position using
`get_total_irradiance`.

# Fields:
* `time`: Timestamp
* `poa_global`: Total POA irradiance (W/m^2)
* `poa_direct`: POA direct component (W/m^2)
* `poa_diffuse`: POA diffuse component (W/m^2)
* `poa_sky_diffuse`: POA sky diffuse component (W/m^2)
* `poa_ground_diffuse`: POA ground-reflected diffuse component (W/m^2)
"""
struct TotalIrradiance{T}
    time::Any
    poa_global::T
    poa_direct::T
    poa_diffuse::T
    poa_sky_diffuse::T
    poa_ground_diffuse::T
end

function rrule(
    ::Type{TotalIrradiance},
    time,
    poa_global,
    poa_direct,
    poa_diffuse,
    poa_sky_diffuse,
    poa_ground_diffuse,
)
    y = TotalIrradiance{
        promote_type(
            typeof(poa_global),
            typeof(poa_direct),
            typeof(poa_diffuse),
            typeof(poa_sky_diffuse),
            typeof(poa_ground_diffuse),
        ),
    }(
        time,
        poa_global,
        poa_direct,
        poa_diffuse,
        poa_sky_diffuse,
        poa_ground_diffuse,
    )

    function pullback(ȳ)
        return (
            NoTangent(),
            NoTangent(),
            getproperty(ȳ, :poa_global),
            getproperty(ȳ, :poa_direct),
            getproperty(ȳ, :poa_diffuse),
            getproperty(ȳ, :poa_sky_diffuse),
            getproperty(ȳ, :poa_ground_diffuse),
        )
    end

    return y, pullback
end

const solar_constant = 1366.1  # W/m^2

"""
    get_projection(
        surface_tilt::Real,
        surface_azimuth::Real,
        solar_zenith::Real,
        solar_azimuth::Real
    ) -> Real

Compute the cosine projection (dot product) between a tilted surface normal and
the solar vector.

The returned value is clamped to `[-1, 1]`.

# Arguments:
* `surface_tilt`: Surface tilt angle (degrees)
* `surface_azimuth`: Surface azimuth angle (degrees)
* `solar_zenith`: Solar zenith angle (degrees)
* `solar_azimuth`: Solar azimuth angle (degrees)

# Returns:
* Scalar projection based on the angle of incidence (unitless)
"""
function get_projection(
    surface_tilt::Real,
    surface_azimuth::Real,
    solar_zenith::Real,
    solar_azimuth::Real,
)

    projection =
        cosd(surface_tilt) * cosd(solar_zenith) +
            sind(surface_tilt) * sind(solar_zenith) * cosd(solar_azimuth - surface_azimuth)
    projection = pv_smooth_clamp(projection, -one(projection), one(projection))

    return projection
end

"""
    haydavies(
        surface_tilt::Real,
        surface_azimuth::Real,
        dhi::Real,
        dni::Real,
        dni_extra::Real,
        solar_zenith::Real,
        solar_azimuth::Real
    ) -> Real

    haydavies(
        surface_tilt::Union{Real, AbstractVector{<:Real}},
        surface_azimuth::Union{Real, AbstractVector{<:Real}},
        dhi::AbstractVector{<:Real},
        dni::AbstractVector{<:Real},
        dni_extra::AbstractVector{<:Real},
        solar_zenith::AbstractVector{<:Real},
        solar_azimuth::AbstractVector{<:Real}
    ) -> Vector{<:Real}

Compute plane-of-array (POA) sky diffuse irradiance using the Hay & Davies model.

For vectorized calls, `dhi`, `dni`, `dni_extra`, `solar_zenith`, and `solar_azimuth`
must have the same length. `surface_tilt` and `surface_azimuth` may be either scalars
or vectors of the same length.

# Arguments:
* `surface_tilt`: Surface tilt angle(s), in degrees.
* `surface_azimuth`: Surface azimuth angle(s), in degrees.
* `dhi`: Diffuse horizontal irradiance, in W/m².
* `dni`: Direct normal irradiance, in W/m².
* `dni_extra`: Extraterrestrial direct normal irradiance, in W/m².
* `solar_zenith`: Solar zenith angle(s), in degrees.
* `solar_azimuth`: Solar azimuth angle(s), in degrees.

# Returns:
* POA sky diffuse irradiance value(s), in W/m².
"""
function haydavies(
    surface_tilt::Real,
    surface_azimuth::Real,
    dhi::Real,
    dni::Real,
    dni_extra::Real,
    solar_zenith::Real,
    solar_azimuth::Real,
)

    projection = get_projection(
        surface_tilt,
        surface_azimuth,
        solar_zenith,
        solar_azimuth,
    )

    cos_tt = pv_smooth_max(projection, zero(projection))

    cos_solar_zenith = cosd(solar_zenith)

    Rb = cos_tt / pv_smooth_max(
        cos_solar_zenith,
        oftype(cos_solar_zenith, 0.01745),
    )

    AI = dni / dni_extra

    term1 = 1 - AI
    term2 = 0.5 * (1 + cosd(surface_tilt))

    poa_isotropic = pv_smooth_max(dhi * term1 * term2, zero(dhi))
    poa_circumsolar = pv_smooth_max(dhi * AI * Rb, zero(dhi))

    sky_diffuse = poa_isotropic + poa_circumsolar

    return sky_diffuse
end

function haydavies(
    surface_tilt::Union{Real,AbstractVector{<:Real}},
    surface_azimuth::Union{Real,AbstractVector{<:Real}},
    dhi::AbstractVector{<:Real},
    dni::AbstractVector{<:Real},
    dni_extra::AbstractVector{<:Real},
    solar_zenith::AbstractVector{<:Real},
    solar_azimuth::AbstractVector{<:Real},
)

    n = length(dhi)

    _check_length("surface_tilt", surface_tilt, n)
    _check_length("surface_azimuth", surface_azimuth, n)
    _check_length("dni", dni, n)
    _check_length("dni_extra", dni_extra, n)
    _check_length("solar_zenith", solar_zenith, n)
    _check_length("solar_azimuth", solar_azimuth, n)

    return [
        haydavies(
            _value_at(surface_tilt, ii),
            _value_at(surface_azimuth, ii),
            dhi[ii],
            dni[ii],
            dni_extra[ii],
            solar_zenith[ii],
            solar_azimuth[ii],
        )
        for ii in eachindex(dhi)
    ]
end

"""
    get_extra_radiation(time::ZonedDateTime) -> Real

    get_extra_radiation(time::AbstractVector{<:ZonedDateTime}) -> Vector{<:Real}

Compute extraterrestrial direct normal irradiance (DNI) using a day-of-year correction
to the solar constant.

# Arguments:
* `time`: Timestamp(s) as `ZonedDateTime`.

# Returns:
* Extraterrestrial direct normal irradiance value(s), in W/m².
"""
function get_extra_radiation(time::ZonedDateTime)
    # Convert to day of year
    doy = dayofyear(time)

    B = (2 * π / 365) * (doy - 1)
    RoverR0sqrd = (
        1.00011 +
            0.034221 * cos(B) +
            0.00128 * sin(B) +
            0.000719 * cos(2 * B) +
            7.7e-05 * sin(2 * B)
    )

    Ea = solar_constant * RoverR0sqrd

    return Ea
end

function get_extra_radiation(time::AbstractVector{<:ZonedDateTime})

    Ea = [get_extra_radiation(t) for t in time]

    return Ea
end

"""
    get_poa_ground_diffuse(
        ghi::Real,
        albedo::Real,
        surface_tilt::Real
    ) -> Real

    get_poa_ground_diffuse(
        ghi::AbstractVector{<:Real},
        albedo::Union{Real, AbstractVector{<:Real}},
        surface_tilt::Union{Real, AbstractVector{<:Real}}
    ) -> Vector{<:Real}

Compute plane-of-array (POA) ground-reflected diffuse irradiance.

For vectorized calls, `ghi` determines the output length. `albedo` and `surface_tilt`
may each be either scalars or vectors matching the length of `ghi`.

# Arguments:
* `ghi`: Global horizontal irradiance, in W/m².
* `albedo`: Ground albedo value(s), unitless and typically in `[0, 1]`.
* `surface_tilt`: Surface tilt angle(s), in degrees.

# Returns:
* POA ground-reflected diffuse irradiance value(s), in W/m².
"""
function get_poa_ground_diffuse(
    ghi::Real,
    albedo::Real,
    surface_tilt::Real,
)

    poa_ground_diffuse = ghi * albedo * (1 - cosd(surface_tilt)) * 0.5

    return poa_ground_diffuse
end

function get_poa_ground_diffuse(
    ghi::AbstractVector{<:Real},
    albedo::Union{Real,AbstractVector{<:Real}},
    surface_tilt::Union{Real,AbstractVector{<:Real}},
)

    n = length(ghi)

    _check_length("albedo", albedo, n)
    _check_length("surface_tilt", surface_tilt, n)

    return [
        get_poa_ground_diffuse(
            ghi[ii],
            _value_at(albedo, ii),
            _value_at(surface_tilt, ii),
        )
        for ii in eachindex(ghi)
    ]
end

"""
    get_angle_of_incidence(
        surface_tilt::Real,
        surface_azimuth::Real,
        solar_zenith::Real,
        solar_azimuth::Real
    ) -> Real

    get_angle_of_incidence(
        surface_tilt::Union{Real, AbstractVector{<:Real}},
        surface_azimuth::Union{Real, AbstractVector{<:Real}},
        solar_zenith::AbstractVector{<:Real},
        solar_azimuth::AbstractVector{<:Real}
    ) -> Vector{<:Real}

Compute the angle of incidence (AOI) between incoming solar rays and a tilted surface.

For vectorized calls, `solar_zenith` and `solar_azimuth` must have the same length.
`surface_tilt` and `surface_azimuth` may be either scalars or vectors of the same length.

# Arguments:
* `surface_tilt`: Surface tilt angle(s), in degrees.
* `surface_azimuth`: Surface azimuth angle(s), in degrees.
* `solar_zenith`: Solar zenith angle(s), in degrees.
* `solar_azimuth`: Solar azimuth angle(s), in degrees.

# Returns:
* Angle-of-incidence value(s), in degrees.
"""
function get_angle_of_incidence(
    surface_tilt::Real,
    surface_azimuth::Real,
    solar_zenith::Real,
    solar_azimuth::Real,
)

    projection = get_projection(
        surface_tilt,
        surface_azimuth,
        solar_zenith,
        solar_azimuth,
    )

    angle_of_incidence = acosd(projection)

    return angle_of_incidence
end

function get_angle_of_incidence(
    surface_tilt::Union{Real,AbstractVector{<:Real}},
    surface_azimuth::Union{Real,AbstractVector{<:Real}},
    solar_zenith::AbstractVector{<:Real},
    solar_azimuth::AbstractVector{<:Real},
)

    n = length(solar_zenith)

    _check_length("surface_tilt", surface_tilt, n)
    _check_length("surface_azimuth", surface_azimuth, n)
    _check_length("solar_azimuth", solar_azimuth, n)

    return [
        get_angle_of_incidence(
            _value_at(surface_tilt, ii),
            _value_at(surface_azimuth, ii),
            solar_zenith[ii],
            solar_azimuth[ii],
        )
        for ii in eachindex(solar_zenith)
    ]
end

"""
    get_poa_direct(dni::Real, angle_of_incidence::Real) -> Real
    get_poa_direct(dni::Vector{<:Real}, angle_of_incidence::Vector{<:Real}) -> Vector{<:Real}

Compute plane-of-array (POA) direct irradiance from direct normal irradiance (DNI)
and angle of incidence (AOI).

The output is floored at `0` to avoid negative irradiance when the sun is behind
the plane.

# Arguments:
* `dni`: Direct normal irradiance (W/m^2)
* `angle_of_incidence`: Angle of incidence (degrees)

# Returns:
* POA direct irradiance value(s) (W/m^2)
"""
function get_poa_direct(dni::Real, angle_of_incidence::Real)
    poa_direct = dni * cosd(angle_of_incidence)
    poa_direct = pv_smooth_max(poa_direct, zero(poa_direct))

    return poa_direct
end

function get_poa_direct(
    dni::AbstractVector{<:Real},
    angle_of_incidence::AbstractVector{<:Real},
)
    n = length(dni)

    length(angle_of_incidence) == n || throw(
        DimensionMismatch(
            "angle_of_incidence has length $(length(angle_of_incidence)) but dni has length $n",
        ),
    )

    return [
        get_poa_direct(dni[ii], angle_of_incidence[ii])
        for ii in eachindex(dni)
    ]
end

"""
    get_total_irradiance(
        surface_tilt::Real,
        surface_azimuth::Real,
        weather_data::WeatherSample,
        solar_position::SolarPosition,
        albedo::Real,
        time::ZonedDateTime
    ) -> TotalIrradiance

    get_total_irradiance(
        surface_tilt::Real,
        surface_azimuth::Real,
        weather_data::WeatherSample,
        solar_position::SolarPosition,
        albedo::Real
    ) -> TotalIrradiance

    get_total_irradiance(
        surface_tilt::Union{Real, AbstractVector{<:Real}},
        surface_azimuth::Union{Real, AbstractVector{<:Real}},
        weather_data::AbstractVector{<:WeatherSample},
        solar_position::AbstractVector{<:SolarPosition},
        albedo::Union{Real, AbstractVector{<:Real}}
    ) -> Vector{<:TotalIrradiance}

    get_total_irradiance(
        surface_tilt::Union{Real, AbstractVector{<:Real}},
        surface_azimuth::Union{Real, AbstractVector{<:Real}},
        weather_data::WeatherSample,
        solar_position::SolarPosition,
        albedo::Union{Real, AbstractVector{<:Real}},
        sim_time::AbstractVector{<:Real}
    ) -> Vector{<:TotalIrradiance}

Compute total plane-of-array (POA) irradiance components using weather inputs,
solar position, the Hay & Davies sky diffuse model, and a ground-reflection term.

Returns a `TotalIrradiance` or vector of `TotalIrradiance` with fields:
`time`, `poa_global`, `poa_direct`, `poa_diffuse`, `poa_sky_diffuse`,
and `poa_ground_diffuse`.

# Arguments:
* `surface_tilt`: Surface tilt angle(s), in degrees.
* `surface_azimuth`: Surface azimuth angle(s), in degrees.
* `weather_data`: Weather input(s) containing at least `time`, `ghi`, `dhi`, and `dni`.
* `solar_position`: Solar position input(s) containing at least `apparent_zenith` and `azimuth`.
* `albedo`: Ground albedo value(s), unitless.
* `time`: Optional explicit timestamp for the returned `TotalIrradiance`. If omitted, `weather_data.time` is used.
* `sim_time`: Simulation time offsets in seconds from `weather_data.time`. Used when a single `WeatherSample` and `SolarPosition` are reused across multiple simulated times.

For vectorized calls, `surface_tilt`, `surface_azimuth`, and `albedo` may each be
either scalar or vectors matching the length of `weather_data` or `sim_time`.

# Returns:
* Total POA irradiance components, in W/m².

```jldoctest
julia> using TimeZones

julia> weather_data = WeatherSample(
           ZonedDateTime(2020, 6, 1, 12, 0, 0, tz"UTC"),
           800.0,       # ghi
           100.0,       # dhi
           900.0,       # dni
           25.0,        # temp_air
           20.0,        # temp_dewpoint
           50.0,        # relative_humidity
           101325.0,    # pressure
           5.0,         # wind_speed
           180.0,       # wind_direction
           0.1,         # albedo
       );

julia> solar_pos = SolarPosition(
           ZonedDateTime(2020, 6, 1, 12, 0, 0, tz"UTC"),
           30.0,   # apparent_zenith
           30.0,   # zenith
           60.0,   # apparent_elevation
           60.0,   # elevation
           180.0,  # azimuth
           1.0,    # equation_of_time
       );

julia> out = get_total_irradiance(30.0, 180.0, weather_data, solar_pos, 0.2);

julia> fieldnames(typeof(out)) == (:time,:poa_global,:poa_direct,:poa_diffuse,:poa_sky_diffuse,:poa_ground_diffuse)
true

julia> out.poa_global ≈ out.poa_direct + out.poa_diffuse
true

julia> out.poa_diffuse ≈ out.poa_sky_diffuse + out.poa_ground_diffuse
true

julia> isapprox(out.poa_global, 962.9920322637975; atol=1e-6)
true
```
"""
function get_total_irradiance(
    surface_tilt::Real,
    surface_azimuth::Real,
    weather_data::WeatherSample,
    solar_position::SolarPosition,
    albedo::Real,
    time::ZonedDateTime,
)
    dni_extra = get_extra_radiation(time)

    angle_of_incidence = get_angle_of_incidence(
        surface_tilt,
        surface_azimuth,
        solar_position.apparent_zenith,
        solar_position.azimuth,
    )

    poa_sky_diffuse = haydavies(
        surface_tilt,
        surface_azimuth,
        weather_data.dhi,
        weather_data.dni,
        dni_extra,
        solar_position.apparent_zenith,
        solar_position.azimuth,
    )

    poa_ground_diffuse = get_poa_ground_diffuse(
        weather_data.ghi,
        albedo,
        surface_tilt,
    )

    poa_diffuse = poa_sky_diffuse + poa_ground_diffuse
    poa_direct = get_poa_direct(weather_data.dni, angle_of_incidence)
    poa_global = poa_direct + poa_diffuse

    return TotalIrradiance(
        time,
        poa_global,
        poa_direct,
        poa_diffuse,
        poa_sky_diffuse,
        poa_ground_diffuse,
    )
end
function get_total_irradiance(
    surface_tilt::Real,
    surface_azimuth::Real,
    weather_data::WeatherSample,
    solar_position::SolarPosition,
    albedo::Real,
)
    return get_total_irradiance(
        surface_tilt,
        surface_azimuth,
        weather_data,
        solar_position,
        albedo,
        weather_data.time,
    )
end

function get_total_irradiance(
    surface_tilt::Union{Real,AbstractVector{<:Real}},
    surface_azimuth::Union{Real,AbstractVector{<:Real}},
    weather_data::AbstractVector{<:WeatherSample},
    solar_position::AbstractVector{<:SolarPosition},
    albedo::Union{Real,AbstractVector{<:Real}},
)
    n = length(weather_data)

    length(solar_position) == n || throw(
        DimensionMismatch(
            "solar_position has $(length(solar_position)) rows but weather_data has $n rows",
        ),
    )

    _check_length("surface_tilt", surface_tilt, n)
    _check_length("surface_azimuth", surface_azimuth, n)
    _check_length("albedo", albedo, n)

    return map(1:n) do ii
        get_total_irradiance(
            _value_at(surface_tilt, ii),
            _value_at(surface_azimuth, ii),
            weather_data[ii],
            solar_position[ii],
            _value_at(albedo, ii),
            weather_data[ii].time,
        )
    end
end

function get_total_irradiance(
    surface_tilt::Union{Real,AbstractVector{<:Real}},
    surface_azimuth::Union{Real,AbstractVector{<:Real}},
    weather_data::WeatherSample,
    solar_position::SolarPosition,
    albedo::Union{Real,AbstractVector{<:Real}},
    sim_time::AbstractVector{<:Real},
)
    n = length(sim_time)

    _check_length("surface_tilt", surface_tilt, n)
    _check_length("surface_azimuth", surface_azimuth, n)
    _check_length("albedo", albedo, n)

    time_zdt = ignore_derivatives() do
        _sim_to_zoneddt(weather_data.time, sim_time)
    end

    return map(1:n) do ii
        get_total_irradiance(
            _value_at(surface_tilt, ii),
            _value_at(surface_azimuth, ii),
            weather_data,
            solar_position,
            _value_at(albedo, ii),
            time_zdt[ii],
        )
    end
end

# TotalIrradiance pretty printer (shared implementation)
function _show_total_irradiance_pretty(io::IO, ti::TotalIrradiance)
    println(io, "TotalIrradiance")
    println(io, "────────────")
    println(io, "time               │ ", ti.time)
    println(io, "poa_global         │ ", ti.poa_global)
    println(io, "poa_direct         │ ", ti.poa_direct)
    println(io, "poa_diffuse        │ ", ti.poa_diffuse)
    println(io, "poa_sky_diffuse    │ ", ti.poa_sky_diffuse)
    println(io, "poa_ground_diffuse │ ", ti.poa_ground_diffuse)
end

function Base.show(io::IO, ti::TotalIrradiance)
    _show_total_irradiance_pretty(io, ti)
end

function Base.show(io::IO, ::MIME"text/plain", ti::TotalIrradiance)
    _show_total_irradiance_pretty(io, ti)
end

# TotalIrradiance vector pretty printer (shared implementation)
function show_total_irradiance_vec_pretty(io::IO, v::AbstractVector{<:TotalIrradiance})
    header = [
        "time",
        "poa_global",
        "poa_direct",
        "poa_diffuse",
        "poa_sky_diffuse",
        "poa_ground_diffuse",
    ]

    _show_table(
        io,
        "TotalIrradiance",
        header,
        i -> begin
            x = v[i]
            [
                string(x.time),
                string(x.poa_global),
                string(x.poa_direct),
                string(x.poa_diffuse),
                string(x.poa_sky_diffuse),
                string(x.poa_ground_diffuse),
            ]
        end,
        length(v),
    )
end

function Base.show(io::IO, v::AbstractVector{<:TotalIrradiance})
    show_total_irradiance_vec_pretty(io, v)
end

function Base.show(io::IO, ::MIME"text/plain", v::AbstractVector{<:TotalIrradiance})
    show_total_irradiance_vec_pretty(io, v)
end
