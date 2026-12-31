Rikard_2021_wound_angiogenesis_mouse <- function() {
  description <- paste(
    "Preclinical (mouse). QSP (spatial PDE). Radially symmetric",
    "reaction-diffusion-chemotaxis model of angiogenesis-driven closure of a",
    "circular full-thickness cutaneous wound (radius 5 mm) in diabetic db/db",
    "mice: sprouting capillary-tip density, chemoattractant (pro-angiogenic",
    "factor) concentration and blood-vessel density on the wound radius",
    "(Pettet 1996 model recast in cylindrical coordinates), with the",
    "anastomosis rate, tip production rate and chemotaxis coefficient fitted",
    "to vehicle-treated wound-area data (Rikard 2021). Solved by the method of",
    "lines on a 100-cell radial grid; the open wound is the region where the",
    "blood-vessel density is below 0.1. Vehicle (untreated) healing only: the",
    "AZD8601 (VEGF-A mRNA) injection layer of the paper is not included",
    "because its spatial injection profile is not reported."
  )
  reference <- paste(
    "Rikard SM, Myers PJ, Almquist J, Gennemark P, Bruce AC, Wagberg M,",
    "Fritsche-Danielson R, Hansson KM, Lazzara MJ, Peirce SM. Mathematical",
    "Model Predicts that Acceleration of Diabetic Wound Healing is Dependent",
    "on Spatial Distribution of VEGF-A mRNA (AZD8601). Cell Mol Bioeng.",
    "2021;14(4):321-338. doi:10.1007/s12195-021-00678-9.",
    "Cylindrical-coordinate equations, initial and boundary conditions from",
    "Eqs. 7-18 and Supplementary Sections S1-S3; parameter values from Table 3."
  )
  vignette <- "Rikard_2021_wound_angiogenesis"

  units <- list(
    time = "day",
    dosing = "(none; the model has no dosing)",
    concentration = "dimensionless (scaled densities and concentration)"
  )

  # Each gridded state expands to <name>_1 ... <name>_<n_grid> (cell 1 at
  # the wound centre, cell n_grid at the wound edge). They are the paper's
  # own dependent variables n, a and b, not PK compartments.
  paper_specific_compartment_pattern <- "^(tip_density|chemoattractant|vessel_density)_[0-9]+$"

  # One entry per grid cell for the default n_grid = 100.
  compartmentData <- c(
    stats::setNames(
      rep(
        list(list(
          analyte = "sprouting capillary tips (tip density n, scaled)",
          units = "unitless",
          specimen = "tissue",
          verified = TRUE
        )),
        100
      ),
      paste0("tip_density_", seq_len(100))
    ),
    stats::setNames(
      rep(
        list(list(
          analyte = "chemoattractant (pro-angiogenic factors from wound macrophages, concentration a, scaled)",
          units = "unitless",
          specimen = "tissue",
          verified = TRUE
        )),
        100
      ),
      paste0("chemoattractant_", seq_len(100))
    ),
    stats::setNames(
      rep(
        list(list(
          analyte = "blood vessels (vessel density b, scaled)",
          units = "unitless",
          specimen = "tissue",
          verified = TRUE
        )),
        100
      ),
      paste0("vessel_density_", seq_len(100))
    )
  )

  paper_specific_parameters <- c(
    "rate_anastomosis",
    "rate_tip_production",
    "rate_tip_decay",
    "motility_tip",
    "chemotaxis_tip",
    "tip_density_edge",
    "rate_edge_tip_decay",
    "rate_chemoattractant_decay",
    "rate_chemoattractant_vessel_removal",
    "rate_chemoattractant_edge_removal",
    "width_chemoattractant_switch",
    "motility_vessel",
    "vessel_density_edge",
    "radius_open0",
    "vessel_density_open0",
    "radius_wound",
    "diff_chemoattractant",
    "vessel_density_open_cut",
    "n_grid"
  )

  population <- list(
    species = "mouse (B6.BKS(D)-Leprdb/J, diabetic db/db)",
    n_studies = 3,
    age_range = "8 weeks at wounding",
    disease_state = "Diabetic (Leprdb/db) mice with one surgically created circular full-thickness dorsal skin wound of about 1 cm diameter",
    dose_range = "Fitted to the vehicle-injected groups only (vehicle on day 0, day 3, or days 0 and 3; 10 uL intradermal at four points around the wound edge)",
    regions = "University of Virginia, United States (Studies 1 and 2) and AstraZeneca, Gothenburg, Sweden (Study 3)",
    notes = "Rikard 2021 Methods 'Murine Model of Diabetic Wound Healing' and Table 1. The PDE parameters were fitted by particle swarm to the mean percent open wound area of the vehicle groups of the three studies (Fig. 3); 584 open-wound-area measurements were made across all groups. The number of vehicle-treated animals is not reported in this paper (the pooled studies are described in Almquist 2020)."
  )

  ini({
    # All parameters are dimensionless (Table 3, 'Parameter value in
    # cylindrical coordinates' column) unless a unit is given. Lengths are
    # scaled by the wound radius R and time by R^2/D. rate_anastomosis,
    # rate_tip_production and chemotaxis_tip were fitted by particle swarm
    # (Table 3 bracketed values); the others were fixed at the Pettet 1996
    # values rescaled from the half-width L = 2.5 mm to R = 2L = 5 mm.
    rate_anastomosis <- 856
    label("Rate of capillary-tip anastomosis lambda0 (unitless)") # Table 3 lambda0 cylindrical 200, fitted [856]
    rate_tip_production <- 3860
    label("Rate of capillary-tip production lambda1 (unitless)") # Table 3 lambda1 cylindrical 800, fitted [3860]
    rate_tip_decay <- fixed(40)
    label("Rate of decay of sprouting tips lambda2 (unitless)") # Table 3 lambda2 cylindrical 40
    motility_tip <- fixed(1e-3)
    label("Capillary-tip random-motility coefficient mu_n (unitless)") # Table 3 mu_n cylindrical 10^-3
    chemotaxis_tip <- 0.146
    label("Capillary-tip chemotaxis coefficient chi (unitless)") # Table 3 chi cylindrical 0.1, fitted [0.146]
    tip_density_edge <- fixed(2)
    label("Capillary-tip density at the wound edge n_hat (unitless)") # Table 3 n_hat cylindrical 2
    rate_edge_tip_decay <- fixed(10)
    label("Rate of decay of the wound-edge tip density alpha (unitless)") # Table 3 alpha cylindrical 10
    rate_chemoattractant_decay <- fixed(400)
    label("Rate of chemoattractant decay lambda4 (unitless)") # Table 3 lambda4 cylindrical 400
    rate_chemoattractant_vessel_removal <- fixed(40)
    label("Rate of chemoattractant removal by the vasculature lambda5 (unitless)") # Table 3 lambda5 cylindrical 40
    rate_chemoattractant_edge_removal <- fixed(20)
    label("Constant rate of blood-borne chemoattractant removal at the edge lambda7 (unitless)") # Table 3 lambda7 cylindrical 20
    width_chemoattractant_switch <- fixed(0.01)
    label("Width of the vessel-density switch of chemoattractant production delta (unitless)") # Table 3 delta cylindrical 0.01
    motility_vessel <- fixed(0.5e-3)
    label("Blood-vessel random-motility coefficient mu_b (unitless)") # Table 3 mu_b cylindrical 0.5 x 10^-3
    vessel_density_edge <- fixed(1.5)
    label("Blood-vessel density at the wound edge b_hat (unitless)") # Table 3 b_hat cylindrical 1.5
    radius_open0 <- fixed(0.95)
    label("Initial open-wound radius r_tilde as a fraction of R (unitless)") # Table 3 r_tilde cylindrical 0.95
    vessel_density_open0 <- fixed(0)
    label("Initial blood-vessel density inside the open wound b_tilde (unitless)") # Eq. 12 b_tilde; not tabulated, read as 0 from the t = 0 profile of Fig. 4f
    radius_wound <- fixed(0.5)
    label("Wound radius R (cm)") # Methods 'Conversion to Cylindrical Coordinates': R = 5 mm
    diff_chemoattractant <- fixed(1e-6)
    label("Chemoattractant diffusivity D (cm^2/s)") # Methods 'Conversion to Cylindrical Coordinates': D = 10^-6 cm^2/s, R^2/D = 2.89 days
    vessel_density_open_cut <- fixed(0.1)
    label("Blood-vessel density below which the wound counts as open (unitless)") # Methods: open wound area = area where b < 0.1
    n_grid <- fixed(100)
    label("Number of radial grid cells of the method-of-lines solution (count)") # numerical choice; the paper's explicit finite-difference step k is not reported (Supplement S3)
  })
  model({
    # Time scale of the dimensionless equations, R^2/D, in days.
    t_scale <- radius_wound^2 / diff_chemoattractant / 86400

    # Dimensionless wound radius r in [0, 1]: r = 0 is the wound centre and
    # r = 1 the wound edge; healing moves towards decreasing r.
    grid(r, from = 0, to = 1, n = n_grid)

    # Initial conditions (Eqs. 10-12). The cubic is Pettet's Cartesian
    # profile with x = 1 - r: it equals the edge value at r = 1, falls to the
    # open-wound value at r = radius_open0 and has zero slope at both ends.
    tip_density[r](0) <- (r > radius_open0) * tip_density_edge *
      (r - radius_open0)^2 * (3 - radius_open0 - 2 * r) / (1 - radius_open0)^3
    chemoattractant[r](0) <- 0
    vessel_density[r](0) <- vessel_density_open0 + (r > radius_open0) *
      (vessel_density_edge - vessel_density_open0) *
      (r - radius_open0)^2 * (3 - radius_open0 - 2 * r) / (1 - radius_open0)^3

    # Cylindrical Laplacian (1/r) d/dr(r dC/dr) = d2C/dr2 + (1/r) dC/dr.
    lap_tip[r] <- d2r(tip_density) + dr(tip_density, "central") / r
    lap_chemoattractant[r] <- d2r(chemoattractant) + dr(chemoattractant, "central") / r
    lap_vessel[r] <- d2r(vessel_density) + dr(vessel_density, "central") / r
    grad_tip[r] <- dr(tip_density, "central")
    grad_chemoattractant[r] <- dr(chemoattractant, "central")
    grad_vessel[r] <- dr(vessel_density, "central")

    # Capillary-tip density n (Eq. 7): random motility, chemotaxis up the
    # chemoattractant gradient, production by budding from vessels, decay and
    # tip-to-tip anastomosis.
    d/dt(tip_density[r]) <- (motility_tip * lap_tip[r] -
      chemotaxis_tip * tip_density[r] * lap_chemoattractant[r] -
      chemotaxis_tip * grad_chemoattractant[r] * grad_tip[r] +
      rate_tip_production * chemoattractant[r] * vessel_density[r] -
      rate_tip_decay * tip_density[r] -
      rate_anastomosis * tip_density[r]^2) / t_scale

    # Chemoattractant a (Eq. 8): diffusion, production by macrophages that
    # switches off where vessels are established, decay and removal by the
    # vasculature.
    d/dt(chemoattractant[r]) <- (lap_chemoattractant[r] +
      rate_chemoattractant_decay / 2 *
        (1 + tanh((1 - vessel_density[r]) / width_chemoattractant_switch)) -
      (rate_chemoattractant_decay +
        rate_chemoattractant_vessel_removal * vessel_density[r]) *
        chemoattractant[r]) / t_scale

    # Blood-vessel density b (Eq. 9, with the sign of the tip-flux terms set
    # for healing towards decreasing r and mu_b on the motility bracket; see
    # the vignette): random motility of the vessel network and vessels laid
    # down behind the inward-moving capillary tips.
    d/dt(vessel_density[r]) <- (motility_vessel *
      (tip_density[r] * lap_vessel[r] + grad_vessel[r] * grad_tip[r]) +
      motility_tip * grad_tip[r] -
      chemotaxis_tip * tip_density[r] * grad_chemoattractant[r]) / t_scale

    # Boundary conditions. Wound centre r = 0: zero gradient for all three
    # (Eqs. 13, 15, 17; the grid default). Wound edge r = 1: decaying tip
    # density (Eq. 14), Robin removal of chemoattractant (Eq. 16) and a fixed
    # vessel density (Eq. 18).
    value(tip_density, r = 1) <- tip_density_edge * exp(-rate_edge_tip_decay * t / t_scale)
    flux(chemoattractant, r = 1) <- -rate_chemoattractant_edge_removal *
      vessel_density_edge * chemoattractant[r = 1] / t_scale
    value(vessel_density, r = 1) <- vessel_density_edge

    # Open wound: the region where vessel density is below the cut. Each
    # cell contributes the fraction of its width that lies below the cut,
    # found by linear interpolation along the local vessel-density gradient
    # where the density rises outward (otherwise the cell is counted whole
    # or not at all).
    grad_pos[r] <- max(grad_vessel[r], 1e-12)
    open_interp[r] <- min(1, max(0, 0.5 + (vessel_density_open_cut - vessel_density[r]) * n_grid / grad_pos[r]))
    open_frac[r] <- (grad_vessel[r] > 0) * open_interp[r] +
      (grad_vessel[r] <= 0) * (vessel_density[r] < vessel_density_open_cut)

    # Open wound area (cm^2), Methods: the area where b < 0.1.
    wound_area <- pi * radius_wound^2 * integrate(2 * r * open_frac[r], r)
    # Percent open wound area relative to the initial open wound of radius
    # radius_open0 * R, as plotted in Fig. 3.
    wound_area_pct <- 100 * wound_area / (pi * (radius_open0 * radius_wound)^2)
  })
}
