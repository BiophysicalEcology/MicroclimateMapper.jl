using MicroclimateMapper, Microclimate, SolarRadiation, Unitful, ForwardDiff, Test
using Microclimate: sunshine_fraction, DielForcing, evaluate!, forcing_inputs
using ConstructionBase: setproperties
const MM = MicroclimateMapper

cc = MM._build_cloud_constants()
ndays = 365
nmax = cc.solar_model.wavelength_count
solar = allocate_output_arrays(24ndays, ndays, nmax)
terrain = setproperties(cc.flat_terrain_template, (; latitude = -19.29u"°", longitude = 146.77u"°"))
solar_radiation!(solar, allocate_buffers(nmax, cc.solar_model.diffuse_model), cc.solar_model;
    solar_terrain = terrain, days = collect(1:ndays), hours = cc.hours)
spec = Microclimate.MINMAX_FORCING_MODEL.cloud_cover
angstrom = Angstrom()
S = reshape(ustrip.(u"W/m^2", solar.global_horizontal), 24, ndays)

function shortwave_totals(cloud)
    T = eltype(cloud)
    outputs = (cloud_cover_mean = zeros(T, ndays), cloud_cover_max = zeros(T, ndays),
               cloud_cover_min = zeros(T, ndays))
    MM.conserve_daily_cloud!(outputs, cloud, spec, solar, cc.hours, MM._CLOUD_RATIOS)
    hourly = zeros(T, 24ndays)
    evaluate!(hourly, DielForcing(spec.curve, values(NamedTuple{forcing_inputs(spec)}(outputs))), solar, false)
    return [sum(S[h, i] * sunshine_fraction(angstrom, hourly[24(i - 1) + h]) for h in 1:24) for i in 1:ndays]
end

cloud = collect(range(0.0, 1.0; length = ndays))
target = [sum(S[:, i]) * sunshine_fraction(angstrom, cloud[i]) for i in 1:ndays]
@test shortwave_totals(cloud) ≈ target rtol = 1e-12

@test MM.cloud_from_sunshine_fraction(angstrom, sunshine_fraction(angstrom, 0.3)) ≈ 0.3

outputs = (cloud_cover_mean = zeros(ndays), cloud_cover_max = zeros(ndays), cloud_cover_min = zeros(ndays))
@inferred MM.conserve_daily_cloud!(outputs, cloud, spec, solar, cc.hours, MM._CLOUD_RATIOS)
allocations(o, c, s, so, h, r) = @allocated MM.conserve_daily_cloud!(o, c, s, so, h, r)
allocations(outputs, cloud, spec, solar, cc.hours, MM._CLOUD_RATIOS)
@test allocations(outputs, cloud, spec, solar, cc.hours, MM._CLOUD_RATIOS) == 0

day_total(c) = shortwave_totals(fill(c, ndays))[10]
@test ForwardDiff.derivative(day_total, 0.4) ≈ sum(S[:, 10]) * -angstrom.b rtol = 1e-10
