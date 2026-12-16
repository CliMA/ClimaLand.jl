const NOISE_SCALARS = Dict("snowc" => 0.001)

"""
    get_calibration_prior()

Return the combined prior distribution for the calibration parameters.

Calibrates one parameter: soil emissivity. True value is near 0.96.
"""
function get_calibration_prior()
    priors = [
        EKP.constrained_gaussian("topo_scf_z0", 0.5, 0.2, 0.01, 2.0),
        EKP.constrained_gaussian("topo_scf_mu_exp", 0.3, 0.1, 0.01, 0.9),
        EKP.constrained_gaussian("topo_scf_xi_exp", 2.0, 0.3, 0.01, 4.0),
    ]
    return EKP.combine_distributions(priors)
end

const CALIBRATE_CONFIG = CalibrateConfig(;
    short_names = ["snowc"],
    minibatch_size = 1,
    n_iterations = 5,
     sample_date_ranges = [
        ("$(2001 + 2*i)-12-1", "$(2003 + 2*i)-9-1") for i in 0:5
    ], # 2000 to 2020
    extend = Dates.Month(3),
    spinup = Dates.Month(3),
    nelements = (180, 360, 15),
    output_dir = OUTPUT_DIR,
    rng_seed = 42,
    obs_vec_filepath = joinpath(
        "experiments",
        "calibration",
        "land_observation_vector.jld2",
    ),
    model_type = ClimaLand.LandModel,
)
