# Writes `clm_irrigated_fraction.nc`: the fraction of the land under irrigated crops in
# the CLM5 surface data for the year 2000 (0.9°×1.25°), NaN over ocean. It is the crop
# land unit (`PCT_CROP`) times the share of its irrigated crop type (`PCT_CFT`, cft 16).
# Until it moves to the `optimal_lai_state_and_clm_maps` artifact, run it with the
# surface data (sha256 b1062bac7a907e5841ec4217cc29a9159758c40c385a4248125a958caa1891c8) from
# https://svn-ccsm-inputdata.cgd.ucar.edu/trunk/inputdata/lnd/clm2/surfdata_map/surfdata_0.9x1.25_16pfts__CMIP6_simyr2000_c170616.nc
#
#     julia --project=.buildkite land_use_maps/make_clm_irrigated_fraction.jl <surfdata.nc>

using NCDatasets

const IRRIGATED_CFT = 16

surfdata = only(ARGS)
ds = NCDataset(surfdata)
lon = Array(ds["LONGXY"][:, 1])
lat = Array(ds["LATIXY"][1, :])
cft = Array(ds["cft"][:])
pct_crop = Array(ds["PCT_CROP"][:, :])
pct_cft = Array(ds["PCT_CFT"][:, :, :])
land_fraction = Array(ds["LANDFRAC_PFT"][:, :])
close(ds)

irrigated = findfirst(==(IRRIGATED_CFT), cft)
irrigated_fraction = @. ifelse(
    land_fraction > 0,
    pct_crop / 100 * pct_cft[:, :, irrigated] / 100,
    NaN,
)

NCDataset(joinpath(@__DIR__, "clm_irrigated_fraction.nc"), "c") do out
    out.attrib["title"] = "Irrigated crop fraction of the land, CLM5 surface data, year 2000"
    out.attrib["source"] = basename(surfdata)
    defVar(out, "lon", lon, ("lon",); attrib = ["units" => "degrees_east"])
    defVar(out, "lat", lat, ("lat",); attrib = ["units" => "degrees_north"])
    defVar(
        out,
        "irrigated_fraction",
        Float32.(irrigated_fraction),
        ("lon", "lat");
        deflatelevel = 9,
        attrib = [
            "units" => "fraction",
            "long_name" => "Fraction of the land under irrigated crops",
        ],
    )
end
