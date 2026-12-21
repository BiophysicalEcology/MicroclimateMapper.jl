"""
    cloud_from_solar_radiation!(out, solar_out, solar_radiation, solar_terrain,
                                days_of_year, solar_buffers; solar_model, hours,
                                sunshine_fraction_model = Angstrom())

Estimate fractional cloud cover (0–1) for each day in `days_of_year` from
observed mean daily shortwave radiation `solar_radiation[i]`, by inverting
`sunshine_fraction_model` against the clear-sky daily mean from
`SolarRadiation.solar_radiation!`.

`solar_radiation` is the observed mean over 24 hours (including night = 0).
Days with zero clear-sky radiation (polar night) get `1.0`.

Caller-supplied buffers (written-to objects come first):
- `out` — length `length(days_of_year)`
- `solar_out`     — from `SolarRadiation.allocate_output_arrays`, sized for
                    `length(hours) * length(days_of_year)`
- `solar_buffers` — from `SolarRadiation.allocate_buffers`
"""
function cloud_from_solar_radiation!(
    out::AbstractVector,
    solar_out,
    solar_radiation::AbstractVector,
    solar_terrain::SolarTerrain,
    days_of_year::AbstractVector{Int},
    solar_buffers;
    solar_model::SolarProblem = SolarProblem(),
    hours = collect(0.0:1.0:23.0),
    sunshine_fraction_model = Angstrom(),
)
    solar_radiation!(solar_out, solar_buffers, solar_model;
        solar_terrain, days = days_of_year, hours)
    _cloud_from_solar_output!(out, solar_radiation,
        solar_out.global_horizontal, length(hours), sunshine_fraction_model)
    return out
end

# `global_horizontal` is laid out as ndays blocks of nhours.
function _cloud_from_solar_output!(out, solar_radiation, global_horizontal, nhours,
                                   sunshine_fraction_model)
    @inbounds for i in eachindex(solar_radiation)
        clearsky_mean = zero(eltype(global_horizontal))
        for j in 1:nhours
            clearsky_mean += global_horizontal[(i - 1) * nhours + j]
        end
        clearsky_mean /= nhours
        if clearsky_mean <= zero(clearsky_mean)
            out[i] = 1.0
        else
            fraction = ustrip(u"W/m^2", solar_radiation[i]) / ustrip(u"W/m^2", clearsky_mean)
            out[i] = cloud_from_sunshine_fraction(sunshine_fraction_model, fraction)
        end
    end
    return out
end

"""
    cloud_from_sunshine_fraction(model, sunshine_fraction)

Cloud cover (0–1) at which `Microclimate.sunshine_fraction(model, cloud)` equals
`sunshine_fraction`.
"""
function cloud_from_sunshine_fraction(m::Angstrom, sunshine_fraction)
    x = clamp((sunshine_fraction - m.a) / m.b, zero(sunshine_fraction), one(sunshine_fraction))
    return 1 - x^(1 / m.gamma)
end

"""
    conserve_daily_cloud!(outputs::NamedTuple, cloud, spec, solar_out, hours, ratios::NamedTuple)

Set each day's diel cloud inputs to `ratios × k × cloud[i]`, each capped at 1, with `k`
chosen so the clear-sky-weighted hourly cloud on `spec.curve` equals `cloud[i]`. Under a
linear sunshine fraction (Ångström, `gamma = 1`) this conserves the daily shortwave total.

`outputs` and `ratios` are keyed by the input names of `spec` (a `Microclimate.ForcingSpec`).
`solar_out` holds the clear-sky field for `hours` (clock hours) of each day.
"""
function conserve_daily_cloud!(outputs::NamedTuple, cloud::AbstractVector, spec,
                               solar_out, hours, ratios::NamedTuple)
    names = Microclimate.forcing_inputs(spec)
    _conserve_daily_cloud!(values(NamedTuple{names}(outputs)), cloud, spec.curve, solar_out,
        hours, values(NamedTuple{names}(ratios)))
    return outputs
end

function _conserve_daily_cloud!(buffers::Tuple, cloud, curve, solar_out, hours, r::Tuple)
    gh = solar_out.global_horizontal
    nh = length(hours)
    @inbounds for i in eachindex(cloud)
        day = Microclimate.solar_day(solar_out, i)
        weights, total = _clearsky_basis_weights(curve, day, view(gh, (i - 1) * nh + 1:i * nh), hours)
        c = cloud[i]
        k = _cloud_scale(weights, r, c, total)
        map(buffers, r) do b, rj
            b[i] = min(rj * k * c, one(rj * k * c))
        end
    end
    return buffers
end

# Σ_h S_h w_hj for each curve input j (w_hj: hourly weight of input j), and Σ_h S_h.
function _clearsky_basis_weights(curve::Microclimate.DielCurve{<:Any, I}, day, clearsky,
                                 hours) where {I}
    basis = _unit_basis(Val(fieldcount(I)))
    zero_weight = ustrip(u"W/m^2", zero(eltype(clearsky)))
    weights = map(_ -> zero_weight, basis)
    total = zero_weight
    for h in eachindex(hours)
        s = ustrip(u"W/m^2", clearsky[h])
        total += s
        weights = _add_weighted(weights, basis, curve, Float64(hours[h]), day, s)
    end
    return weights, total
end

@inline _unit_basis(::Val{N}) where {N} = ntuple(j -> ntuple(m -> Float64(m == j), Val(N)), Val(N))

@inline _add_weighted(weights, basis, curve, t, day, s) =
    map((w, e) -> w + s * Microclimate.sample(curve, t, day, e, e, e), weights, basis)

# Solve Σ_j W_j min(r_j k c, 1) = c S for k; terms reaching 1 are held there.
function _cloud_scale(weights, r, c, total)
    k = one(c) * one(total)
    (c > 0 && total > 0) || return k
    for _ in 0:length(r)
        saturated = zero(k)
        unsaturated = zero(k)
        for j in eachindex(r)
            if r[j] * k * c >= 1
                saturated += weights[j]
            else
                unsaturated += weights[j] * r[j]
            end
        end
        unsaturated > 0 || return k
        k_new = (c * total - saturated) / (c * unsaturated)
        k_new == k && return k
        k = k_new
    end
    return k
end
