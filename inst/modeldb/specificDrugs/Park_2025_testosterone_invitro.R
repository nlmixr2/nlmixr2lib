Park_2025_testosterone_invitro <- function() {
  description <- paste(
    "In vitro (HepaRG human hepatoma cell line). Mechanistic metabolism model",
    "for testosterone (CYP3A4 probe) in a patented biomimetic mesh-insert",
    "system (Park 2025), used as the in-vitro half of an in-vitro-in-vivo",
    "extrapolation (IVIVE) of hepatic clearance. Two states hold mass",
    "concentrations (ng/mL): testosterone in the culture medium and in the",
    "cell-seeded insert; unlike the diclofenac model, no metabolite is tracked",
    "(the second experiment measured parent disappearance only). Drug dosed to",
    "the medium diffuses into the insert at a rate driven by a Weibull time",
    "factor wb = 1 - exp(-(ra*t)^gam1) that multiplies the medium-to-insert",
    "concentration gradient; the shared 508-mesh Weibull diffusion parameters",
    "(ra = 1/1.565, gam1 = -3.3) are fixed from the cell-free rosiglitazone",
    "absorption model (see Park_2025_rosiglitazone_invitro). HepaRG cells in",
    "the insert clear testosterone by a per-cell first-order metabolic",
    "clearance cl scaled non-proportionally by the seeded cell count,",
    "cl = exp(lcl + cov_cell_count_cl*log(CELL_COUNT)). The model is a",
    "deterministic typical-value structure; the source states a 30%",
    "metabolic-parameter variability for validation, encoded here as a fixed",
    "IIV on cl so that simulation reproduces the Figure 5B 90% prediction",
    "interval. Residual error is fixed to zero as in the published code.",
    sep = " "
  )
  reference <- paste(
    "Park S, Song SS, Jung W, Yun HY, Lee S, Kang SW, Chae JW. Mechanistic in",
    "vitro-in vivo extrapolation (IVIVE) approach using a biomimetic in vitro",
    "system for the prediction of hepatic clearance. Comput Struct Biotechnol",
    "J. 2025;27:2424-2433. doi:10.1016/j.csbj.2025.05.036. PMID: 40535108.",
    "PMCID: PMC12173689. Model structure mirrors the published four-compartment",
    "diclofenac nlmixr2 code (Supplementary data) with the metabolite",
    "compartments removed. Final parameter estimates: Table 2 (Testosterone",
    "rows); the parent diffusion rate (vmax) is taken as the bootstrap median",
    "0.0253 1/h rather than the Table 2 Final-estimate column value 0.253,",
    "which is an apparent 10-fold decimal misprint (the bootstrap median",
    "reproduces Figure 5B, the Final-estimate value overshoots it ~7.4-fold).",
    "Fixed 508-mesh Weibull parameters (alpha = 1.565, beta = -3.3): Results",
    "p. 2429. 30% metabolic-parameter variability: Methods p. 2426. Simulated",
    "profiles validated against Figure 5B.",
    sep = " "
  )
  vignette <- "Park_2025_biomimetic_ivive"

  # States hold mass concentrations (ng/mL); the insert volume vc is fixed to
  # 1 (V2 = fix(1) in the published diclofenac code) so the state value equals
  # the concentration. The dose is the nominal medium concentration x the
  # 10 mL medium volume, in ng.
  units <- list(time = "h", dosing = "ng", concentration = "ng/mL")

  dosing <- c("media")

  covariateData <- list(
    CELL_COUNT = list(
      description = paste(
        "Number of HepaRG cells seeded into the insert. Drives the per-cell",
        "metabolic clearance non-proportionally through",
        "cl = exp(lcl + cov_cell_count_cl*log(CELL_COUNT))."
      ),
      units = "(count)",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Seeded (baseline) cell count. The testosterone experiment used a",
        "single fixed density of 5e5 cells per insert (Methods p. 2426), so",
        "CELL_COUNT is constant at 5e5 for this model; it is retained as a",
        "covariate because the cell-count scaling term is part of the shared",
        "structure. The in-model clearance cl behaves as a per-cell first-order",
        "rate (1/h/cell, Table 4), not the mL/min/cell label printed in",
        "Table 2.",
        sep = " "
      ),
      source_name = "Cell_Count"
    )
  )

  compartmentData <- list(
    media = list(analyte = "testosterone", units = "ng/mL", specimen = "culture medium", verified = TRUE),
    insert = list(analyte = "testosterone", units = "ng/mL", specimen = "tissue", verified = TRUE)
  )

  # Paper-mechanistic in-vitro assay states: the medium chamber and the
  # cell-seeded mesh insert. Neither is an instance of a canonical PK role.
  paper_specific_compartments <- c("media", "insert")

  population <- list(
    species = "in vitro (HepaRG human hepatoma cell line)",
    n_subjects = NA,
    disease_state = "in vitro hepatic metabolism assay (CYP3A4 probe testosterone)",
    dose_range = "1, 5 and 20 uM nominal testosterone added to the culture medium",
    notes = paste(
      "HepaRG cells seeded into the mesh insert at a fixed 5 x 10^5 cells per",
      "insert, 508 mesh. Parent testosterone measured in the insert at 1, 3, 6,",
      "12, 24, 36, 48 and 72 h; no metabolite measured. All conditions in",
      "triplicate. Model fit with nlmixr2 FOCEI (bootstrap n = 500).",
      sep = " "
    )
  )

  ini({
    # Weibull diffusion max-rate constant multiplying the medium-insert
    # concentration gradient (Park's vmax). Bootstrap median; see reference.
    lkamax <- log(0.0253)
    label("Testosterone medium-insert diffusion rate constant, kamax (1/h)") # Table 2 Testosterone vmax: bootstrap median 0.0253 (RSE 2.23%); Final-estimate column 0.253 is a 10x decimal misprint

    # Fixed 508-mesh Weibull diffusion shape, carried from the rosiglitazone
    # absorption model. ra = 1/alpha so that (ra*t)^gam1 = (t/alpha)^beta.
    lrate_weibull <- fixed(log(1 / 1.565))
    label("Weibull diffusion rate-scaling parameter, ra = 1/alpha (1/h)") # alpha = 1.565 (FIX); Results p.2429; Table 2 rounds to 1.56
    # Magnitude of the (negative) Weibull shape; the negative sign is applied in
    # model() so the transfer rate decays rather than rises (beta = -3.3).
    lshape_weibull <- fixed(log(3.3))
    label("Magnitude of the Weibull diffusion shape parameter, |beta| (unitless)") # beta = -3.3 (FIX); Table 2

    # Per-cell metabolic clearance and its cell-count scaling exponent.
    lcl <- log(9.56e-6)
    label("Per-cell metabolic clearance of testosterone, meta (1/h/cell)") # Table 2 Testosterone meta final = 9.56e-6 (RSE 137.6%); Table 4 unit 1/h/cell
    cov_cell_count_cl <- 0.589
    label("Cell-count scaling exponent on metabolic clearance (unitless)") # Table 2 Testosterone 'scaling factor' final = 0.589 (RSE 0.9%)

    # Insert volume, fixed to 1 so the state value equals its concentration.
    lvc <- fixed(log(1))
    label("Insert volume (mL)") # diclofenac code V2 <- fix(1)

    # Fixed 30% CV metabolic-parameter variability (Methods p.2426), encoded as
    # IIV on cl; log(0.30^2 + 1) is the log-normal variance for a 30% CV.
    etalcl ~ fixed(log(0.30^2 + 1))

    # Residual error fixed to zero, as in the published code.
    expSd <- fixed(0)
    label("Residual error SD on log testosterone concentration (unitless)") # diclofenac code add.err <- fix(0)
  })

  model({
    kamax <- exp(lkamax)
    rate_weibull <- exp(lrate_weibull)
    shape_weibull <- exp(lshape_weibull)
    cl <- exp(lcl + cov_cell_count_cl * log(CELL_COUNT) + etalcl)
    vc <- exp(lvc)

    # Weibull time factor: transfer rate is maximal at t = 0 and decays to 0 as
    # the chambers equilibrate. The negative exponent reproduces the published
    # (1 - exp(-((time/alpha)^beta))) with ra = 1/alpha and beta = -gam1.
    wb <- 1 - exp(-(rate_weibull * time)^(-shape_weibull))

    elim <- cl * insert
    flow_parent <- kamax * (media - insert) * wb

    d/dt(media) <- -flow_parent
    d/dt(insert) <- flow_parent - elim

    Cc <- insert / vc
    Cc ~ lnorm(expSd)
  })
}
