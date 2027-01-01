Park_2025_rosiglitazone_invitro <- function() {
  description <- paste(
    "In vitro (cell-free biomimetic mesh-insert diffusion system). Mechanistic",
    "absorption (diffusion) model for rosiglitazone in a patented biomimetic",
    "porous-mesh insert system (Park 2025), the cell-free stage used to",
    "characterise how mesh pore size governs drug diffusion between the culture",
    "medium and the insert. Two states hold mass concentrations (ng/mL):",
    "rosiglitazone in the medium and in the insert, with no cells and no",
    "metabolism. Drug dosed to the medium diffuses into the insert at a rate",
    "Am * (media - insert) * wb, where wb = 1 - exp(-(ra*t)^gam1) is a Weibull",
    "time factor (maximal at t = 0, decaying to 0 as the chambers equilibrate)",
    "and ra = 1/alpha. The Weibull parameters (Am, alpha, beta) differ by mesh",
    "and are selected by the covariate MESH_COUNT from the per-mesh fitted",
    "values of Table 1 (125, 230 and 686 mesh); these reproduce the Figure 3",
    "insert-concentration plateaus. The regression equations the paper fits to",
    "pore size (Table 1, Figure 4) are used only to interpolate the 508-mesh",
    "diffusion parameters shared by the diclofenac and testosterone metabolism",
    "models (alpha = 1.565, beta = -3.3), not to reproduce Figure 3 (the",
    "regression under-predicts alpha at 125 mesh). Deterministic typical-value",
    "model; the Figure 3 90% prediction interval is produced by a simulation",
    "variability percentage the source does not print, so no random effects are",
    "encoded here.",
    sep = " "
  )
  reference <- paste(
    "Park S, Song SS, Jung W, Yun HY, Lee S, Kang SW, Chae JW. Mechanistic in",
    "vitro-in vivo extrapolation (IVIVE) approach using a biomimetic in vitro",
    "system for the prediction of hepatic clearance. Comput Struct Biotechnol",
    "J. 2025;27:2424-2433. doi:10.1016/j.csbj.2025.05.036. PMID: 40535108.",
    "PMCID: PMC12173689. Weibull diffusion equation (Eq. 1): Methods",
    "'Mechanistic IVIVE for absorption phase'. Per-mesh fitted Weibull",
    "parameters (Am, alpha, beta for 125/230/686 mesh): Table 1. Pore-size and",
    "Weibull regression equations: Table 1 and Figure 4. Simulated profiles",
    "validated against Figure 3. The absorption stage was built in mrgsolve",
    "(no code deposited); the ODE structure here mirrors the diffusion terms",
    "of the published diclofenac nlmixr2 code (Supplementary data).",
    sep = " "
  )
  vignette <- "Park_2025_biomimetic_ivive"

  # States hold mass concentrations (ng/mL); the insert volume vc is fixed to
  # 1 so the state value equals the concentration. The dose is the nominal
  # medium concentration x the 10 mL medium volume, in ng.
  units <- list(time = "h", dosing = "ng", concentration = "ng/mL")

  dosing <- c("media")

  covariateData <- list(
    MESH_COUNT = list(
      description = paste(
        "Mesh count (threads per inch) of the porous insert, which sets the",
        "pore size and hence the Weibull diffusion parameters. Selects the",
        "per-mesh fitted (Am, alpha, beta) from Table 1."
      ),
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Experimental design input, constant per run. The fitted meshes are",
        "125, 230 and 686 (Table 1; higher count = smaller pore = slower",
        "diffusion). A fourth mesh, 508, was not fit directly for rosiglitazone",
        "but its diffusion parameters (alpha = 1.565, beta = -3.3) were",
        "interpolated from the pore-size regression and reused by the",
        "diclofenac and testosterone metabolism models. This model's lookup",
        "covers only the three directly-fitted meshes; MESH_COUNT values other",
        "than 125, 230 or 686 select all-zero Weibull parameters (no",
        "diffusion).",
        sep = " "
      ),
      source_name = "mesh"
    )
  )

  compartmentData <- list(
    media = list(analyte = "rosiglitazone", units = "ng/mL", specimen = "culture medium", verified = TRUE),
    insert = list(analyte = "rosiglitazone", units = "ng/mL", specimen = "culture medium", verified = TRUE)
  )

  # Paper-mechanistic in-vitro assay states: the medium chamber and the
  # cell-free mesh insert. Neither is an instance of a canonical PK role.
  paper_specific_compartments <- c("media", "insert")

  population <- list(
    species = "in vitro (cell-free biomimetic mesh-insert diffusion system)",
    n_subjects = NA,
    disease_state = "in vitro drug-diffusion (absorption) assay, no cells",
    dose_range = "50 uM nominal rosiglitazone added to the culture medium",
    notes = paste(
      "Cell-free system; 50 uM rosiglitazone in the medium, triplicate",
      "cumulative insert measurements over time for 125, 230 and 686 mesh",
      "(686 pore size estimated by regression). Diffusion model built in",
      "mrgsolve (500 simulations per mesh).",
      sep = " "
    )
  )

  ini({
    # Per-mesh Weibull diffusion parameters (Table 1 fitted values), selected
    # in model() by MESH_COUNT. ra = 1/alpha so that (ra*t)^gam1 = (t/alpha)^beta.
    # The _mesh<n> suffix marks the mesh stratum each triple belongs to; this is
    # a deliberate deviation from the canonical bare lkamax/lra/gam1 names
    # because the model carries three fitted strata, selected by a covariate.
    # The negative sign of the Weibull shape (beta) is applied in model() via
    # the (-gam1) exponent, so each lgam1_mesh<n> stores the positive magnitude
    # log(|beta|). The _mesh<n> suffix marks the mesh stratum each triple
    # belongs to; it is a deliberate deviation from the canonical bare
    # lkamax/lra/lgam1 names because the model carries three fitted strata,
    # selected by the MESH_COUNT covariate.
    lkamax_mesh125 <- fixed(log(0.011))
    label("125-mesh Weibull diffusion rate constant, Am (1/h)") # Table 1, 125 mesh, Am = 0.011
    lrate_weibull_mesh125 <- fixed(log(1 / 0.15))
    label("125-mesh Weibull rate-scaling parameter, ra = 1/alpha (1/h)") # Table 1, 125 mesh, alpha = 0.15
    lshape_weibull_mesh125 <- fixed(log(12.1))
    label("125-mesh Weibull shape magnitude, |beta| (unitless)") # Table 1, 125 mesh, beta = -12.1

    lkamax_mesh230 <- fixed(log(0.0024))
    label("230-mesh Weibull diffusion rate constant, Am (1/h)") # Table 1, 230 mesh, Am = 0.0024
    lrate_weibull_mesh230 <- fixed(log(1 / 0.49))
    label("230-mesh Weibull rate-scaling parameter, ra = 1/alpha (1/h)") # Table 1, 230 mesh, alpha = 0.49
    lshape_weibull_mesh230 <- fixed(log(8.05))
    label("230-mesh Weibull shape magnitude, |beta| (unitless)") # Table 1, 230 mesh, beta = -8.05

    lkamax_mesh686 <- fixed(log(0.00064))
    label("686-mesh Weibull diffusion rate constant, Am (1/h)") # Table 1, 686 mesh, Am = 0.00064
    lrate_weibull_mesh686 <- fixed(log(1 / 1.66))
    label("686-mesh Weibull rate-scaling parameter, ra = 1/alpha (1/h)") # Table 1, 686 mesh, alpha = 1.66
    lshape_weibull_mesh686 <- fixed(log(2.61))
    label("686-mesh Weibull shape magnitude, |beta| (unitless)") # Table 1, 686 mesh, beta = -2.61

    # Insert volume, fixed to 1 so the state value equals its concentration.
    lvc <- fixed(log(1))
    label("Insert volume (mL)") # diclofenac code V2 <- fix(1)

    # Residual error fixed to zero (deterministic typical-value model).
    expSd <- fixed(0)
    label("Residual error SD on log rosiglitazone concentration (unitless)") # Figure 3 variability percentage not printed
  })

  model({
    # Select the per-mesh Weibull triple by MESH_COUNT (125, 230 or 686).
    i125 <- (MESH_COUNT == 125)
    i230 <- (MESH_COUNT == 230)
    i686 <- (MESH_COUNT == 686)

    kamax <- exp(lkamax_mesh125) * i125 + exp(lkamax_mesh230) * i230 + exp(lkamax_mesh686) * i686
    ra <- exp(lrate_weibull_mesh125) * i125 + exp(lrate_weibull_mesh230) * i230 + exp(lrate_weibull_mesh686) * i686
    gam1 <- exp(lshape_weibull_mesh125) * i125 + exp(lshape_weibull_mesh230) * i230 + exp(lshape_weibull_mesh686) * i686
    vc <- exp(lvc)

    # Negative exponent: the transfer rate decays with time (beta = -gam1).
    wb <- 1 - exp(-(ra * time)^(-gam1))
    flow_parent <- kamax * (media - insert) * wb

    d/dt(media) <- -flow_parent
    d/dt(insert) <- flow_parent

    Cc <- insert / vc
    Cc ~ lnorm(expSd)
  })
}
