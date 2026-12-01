"""
    ModuleTemperature{T}

Module back-surface temperature for a single timestamp.

Typically computed from POA irradiance and weather inputs using
`sapm_module_temperature`.

# Fields:

  - `time`: Timestamp
  - `module_temperature`: Module temperature (°C)
"""
struct ModuleTemperature{T}
    time::Any
    module_temperature::T
end

function rrule(::Type{ModuleTemperature}, time, module_temperature)
    y = ModuleTemperature{typeof(module_temperature)}(time, module_temperature)

    function pullback(ȳ)
        return NoTangent(), NoTangent(), getproperty(ȳ, :module_temperature)
    end

    return y, pullback
end

"""
    CellTemperature{T}

Cell temperature for a single timestamp.

Typically computed from module temperature and POA irradiance using
`sapm_cell_temperature`.

# Fields:

  - `time`: Timestamp
  - `cell_temperature`: Cell temperature (°C)
"""
struct CellTemperature{T}
    time::Any
    cell_temperature::T
end

function rrule(::Type{CellTemperature}, time, cell_temperature)
    y = CellTemperature{typeof(cell_temperature)}(time, cell_temperature)

    function pullback(ȳ)
        return NoTangent(), NoTangent(), getproperty(ȳ, :cell_temperature)
    end

    return y, pullback
end

"""
    sapm_module_temperature(
        total_irradiance::TotalIrradiance,
        weather_data::WeatherSample;
        a::Real=-3.47,
        b::Real=-0.0594
    ) -> ModuleTemperature

    sapm_module_temperature(
        total_irradiance::AbstractVector{<:TotalIrradiance},
        weather_data::Union{WeatherSample, AbstractVector{<:WeatherSample}};
        a::Real=-3.47,
        b::Real=-0.0594
    ) -> Vector{<:ModuleTemperature}

Compute module back-surface temperature using the Sandia Module Temperature Model.

For vectorized calls, `total_irradiance` determines the output length. `weather_data`
may be either a single `WeatherSample` reused for all entries or a vector matching the
length of `total_irradiance`.

# Arguments:

  - `total_irradiance`: POA irradiance input(s) containing at least `poa_global`, in W/m².
  - `weather_data`: Weather input(s) containing at least `wind_speed`, in m/s, and `temp_air`, in °C.
  - `a`, `b`: Empirical coefficients for the SAPM module temperature model.

# Returns:

  - Module back-surface temperature(s), in °C, as `ModuleTemperature` or `Vector{<:ModuleTemperature}`.

```jldoctest
julia> using TimeZones

julia> total_irradiance = TotalIrradiance(
           ZonedDateTime(2023, 1, 1, tz"America/Denver"),
           1000.0,
           0.0,
           0.0,
           0.0,
           0.0,
       );

julia> weather_data = WeatherSample{Float64}(
           ZonedDateTime(2023, 1, 1, tz"America/Denver"),
           1.0,        # ghi
           1.0,        # dni
           1.0,        # dhi
           25.0,       # temp_air
           20.0,       # temp_dew
           1.0,        # relative_humidity
           101325.0,   # pressure
           1.0,        # wind_speed
           1.0,        # wind_direction
           0.1,        # albedo
       );

julia> module_temp = sapm_module_temperature(total_irradiance, weather_data);

julia> isapprox(module_temp.module_temperature, 54.322504092500964; atol = 1e-6)
true
```
"""
function sapm_module_temperature(
    total_irradiance::TotalIrradiance,
    weather_data::WeatherSample;
    a::Real = -3.47,
    b::Real = -0.0594,
)
    total_irradiance.time == weather_data.time || throw(
        ArgumentError(
            "Time mismatch: total_irradiance=$(total_irradiance.time) weather_data=$(weather_data.time)",
        ),
    )

    module_temperature =
        total_irradiance.poa_global * exp(a + b * weather_data.wind_speed) +
        weather_data.temp_air

    return ModuleTemperature(total_irradiance.time, module_temperature)
end

function sapm_module_temperature(
    total_irradiance::AbstractVector{<:TotalIrradiance},
    weather_data::Union{WeatherSample,AbstractVector{<:WeatherSample}};
    a::Real = -3.47,
    b::Real = -0.0594,
)
    n = length(total_irradiance)

    _check_length("weather_data", weather_data, n)

    return map(1:n) do ii
        sapm_module_temperature(
            total_irradiance[ii],
            _value_at(weather_data, ii);
            a = a,
            b = b,
        )
    end
end

"""
    sapm_cell_temperature(
        total_irradiance::TotalIrradiance,
        weather_data::WeatherSample;
        a::Real=-3.47,
        b::Real=-0.0594,
        deltaT::Real=3.0,
        irrad_ref::Real=1000.0
    ) -> CellTemperature

    sapm_cell_temperature(
        total_irradiance::AbstractVector{<:TotalIrradiance},
        weather_data::Union{WeatherSample, AbstractVector{<:WeatherSample}};
        a::Real=-3.47,
        b::Real=-0.0594,
        deltaT::Real=3.0,
        irrad_ref::Real=1000.0
    ) -> Vector{<:CellTemperature}

Compute SAPM cell temperature from SAPM module temperature and POA irradiance.

For vectorized calls, `total_irradiance` determines the output length. `weather_data`
may be either a single `WeatherSample` reused for all entries or a vector matching the
length of `total_irradiance`.

# Arguments:

  - `total_irradiance`: POA irradiance input(s) containing at least `poa_global`, in W/m².
  - `weather_data`: Weather input(s) containing at least `wind_speed`, in m/s, and `temp_air`, in °C.
  - `a`, `b`: Empirical coefficients for the SAPM module temperature model.
  - `deltaT`: Cell-to-module temperature difference at reference irradiance, in °C.
  - `irrad_ref`: Reference irradiance used for scaling `deltaT`, in W/m².

# Returns:

  - Cell temperature(s), in °C, as `CellTemperature` or `Vector{<:CellTemperature}`.

```jldoctest
julia> using TimeZones

julia> total_irradiance = TotalIrradiance(
           ZonedDateTime(2023, 1, 1, tz"America/Denver"),
           1000.0,
           0.0,
           0.0,
           0.0,
           0.0,
       );

julia> weather_data = WeatherSample{Float64}(
           ZonedDateTime(2023, 1, 1, tz"America/Denver"),
           1.0,        # ghi
           1.0,        # dni
           1.0,        # dhi
           25.0,       # temp_air
           20.0,       # temp_dew
           1.0,        # relative_humidity
           101325.0,   # pressure
           1.0,        # wind_speed
           1.0,        # wind_direction
           0.1,        # albedo
       );

julia> cell_temp = sapm_cell_temperature(total_irradiance, weather_data);

julia> isapprox(cell_temp.cell_temperature, 57.322504092500964; atol = 1e-6)
true
```
"""
function sapm_cell_temperature(
    total_irradiance::TotalIrradiance,
    weather_data::WeatherSample;
    a::Real = -3.47,
    b::Real = -0.0594,
    deltaT::Real = 3.0,
    irrad_ref::Real = 1000.0,
)
    total_irradiance.time == weather_data.time || throw(
        ArgumentError(
            "Time mismatch: total_irradiance=$(total_irradiance.time) weather_data=$(weather_data.time)",
        ),
    )

    module_temperature =
        sapm_module_temperature(total_irradiance, weather_data; a = a, b = b)

    cell_temperature =
        module_temperature.module_temperature +
        (total_irradiance.poa_global / irrad_ref) * deltaT

    return CellTemperature(total_irradiance.time, cell_temperature)
end

function sapm_cell_temperature(
    total_irradiance::AbstractVector{<:TotalIrradiance},
    weather_data::Union{WeatherSample,AbstractVector{<:WeatherSample}};
    a::Real = -3.47,
    b::Real = -0.0594,
    deltaT::Real = 3.0,
    irrad_ref::Real = 1000.0,
)
    n = length(total_irradiance)

    _check_length("weather_data", weather_data, n)

    return map(1:n) do ii
        sapm_cell_temperature(
            total_irradiance[ii],
            _value_at(weather_data, ii);
            a = a,
            b = b,
            deltaT = deltaT,
            irrad_ref = irrad_ref,
        )
    end
end

# ModuleTemperature pretty printer (shared implementation)
function _show_moduletemp_pretty(io::IO, mt::ModuleTemperature)
    println(io, "Module Temperature:")
    println(io, "──────────────────")
    println(io, "time     │ ", mt.time)
    println(io, "module temperature │ ", mt.module_temperature)
end

function Base.show(io::IO, mt::ModuleTemperature)
    _show_moduletemp_pretty(io, mt)
end

function Base.show(io::IO, ::MIME"text/plain", mt::ModuleTemperature)
    _show_moduletemp_pretty(io, mt)
end

# ModuleTemperature vector pretty printer (shared implementation)
function _show_moduletemp_vec_pretty(io::IO, v::AbstractVector{<:ModuleTemperature})
    header = ["time", "module_temperature"]
    _show_table(
        io,
        "ModuleTemperature",
        header,
        i -> begin
            x = v[i]
            [string(x.time), string(x.module_temperature)]
        end,
        length(v),
    )
end

function Base.show(io::IO, v::AbstractVector{<:ModuleTemperature})
    _show_moduletemp_vec_pretty(io, v)
end

function Base.show(io::IO, ::MIME"text/plain", v::AbstractVector{<:ModuleTemperature})
    _show_moduletemp_vec_pretty(io, v)
end

# CellTemperature pretty printer (shared implementation)
function _show_celltemp_pretty(io::IO, ct::CellTemperature)
    println(io, "Cell Temperature:")
    println(io, "──────────────")
    println(io, "time   │ ", ct.time)
    print(io, "cell temperature │ ", ct.cell_temperature)
end

function Base.show(io::IO, ct::CellTemperature)
    _show_celltemp_pretty(io, ct)
end

function Base.show(io::IO, ::MIME"text/plain", ct::CellTemperature)
    _show_celltemp_pretty(io, ct)
end

# CellTemperature vector pretty printer (shared implementation)
function _show_celltemp_vec_pretty(io::IO, v::AbstractVector{<:CellTemperature})
    header = ["time", "cell_temperature"]
    _show_table(
        io,
        "CellTemperature",
        header,
        i -> begin
            x = v[i]
            [string(x.time), string(x.cell_temperature)]
        end,
        length(v),
    )
end

function Base.show(io::IO, v::AbstractVector{<:CellTemperature})
    _show_celltemp_vec_pretty(io, v)
end

function Base.show(io::IO, ::MIME"text/plain", v::AbstractVector{<:CellTemperature})
    _show_celltemp_vec_pretty(io, v)
end
