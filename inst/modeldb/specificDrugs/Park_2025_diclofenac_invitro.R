Park_2025_diclofenac_invitro <- function() {
  description <- paste(
    "In vitro (HepaRG human hepatoma cell line). Mechanistic metabolism model",
    "for diclofenac and its metabolite 4-hydroxydiclofenac in a patented",
    "biomimetic mesh-insert biomimetic system (Park 2025), used as the in-vitro",
    "half of an in-vitro-in-vivo extrapolation (IVIVE) of hepatic clearance.",
    "Four states hold mass concentrations (ng/mL): parent diclofenac in the",
    "culture medium and in the cell-seeded insert, and 4-hydroxydiclofenac in",
    "the medium and in the insert. Drug dosed to the medium diffuses into the",
    "insert at a rate driven by a Weibull time factor wb = 1 - exp(-(ra*t)^gam1)",
    "that multiplies the medium-to-insert concentration gradient; the shared",
    "508-mesh Weibull diffusion parameters (ra = 1/1.565, gam1 = -3.3) are fixed",
    "from the cell-free rosiglitazone absorption model (see",
    "Park_2025_rosiglitazone_invitro). HepaRG cells in the insert clear parent",
    "drug by a per-cell first-order metabolic clearance cl that is scaled",
    "non-proportionally by the seeded cell count,",
    "cl = exp(lcl + cov_cell_count_cl*log(CELL_COUNT)); a fraction fm of the",
    "cleared parent is converted to 4-hydroxydiclofenac (mass-balanced by the",
    "metabolite/parent molecular-weight ratio) and the remainder is eliminated",
    "by other routes. The model is a deterministic typical-value structure; the",
    "source fixes between-run variability to zero for estimation but states a",
    "30% metabolic-parameter variability for validation, encoded here as a fixed",
    "IIV on cl so that simulation reproduces the Figure 5A 90% prediction",
    "interval. Residual error is fixed to zero as in the published code.",
    sep = " "
  )
  reference <- paste(
    "Park S, Song SS, Jung W, Yun HY, Lee S, Kang SW, Chae JW. Mechanistic in",
    "vitro-in vivo extrapolation (IVIVE) approach using a biomimetic in vitro",
    "system for the prediction of hepatic clearance. Comput Struct Biotechnol",
    "J. 2025;27:2424-2433. doi:10.1016/j.csbj.2025.05.036. PMID: 40535108.",
    "PMCID: PMC12173689. Model structure (ODEs, Weibull diffusion, cell-count",
    "scaling, metabolite MW conversion) and the published nlmixr2 code are from",
    "Supplementary data 'R code for biomimetic in vitro system model",
    "development' (four-compartment diclofenac model). Final parameter",
    "estimates: Table 2 (Diclofenac rows). Fixed 508-mesh Weibull diffusion",
    "parameters (alpha = 1.565, beta = -3.3): Results 'Validation of the",
    "mechanistic metabolism model for IVIVE' (p. 2429). 30% metabolic-parameter",
    "variability: Methods 'Mechanistic IVIVE for metabolism phase' (p. 2426).",
    "Simulated profiles validated against Figure 5A.",
    sep = " "
  )
  vignette <- "Park_2025_biomimetic_ivive"

  # States hold mass concentrations (ng/mL); the insert volume vc is fixed to
  # 1 (V2 = fix(1) in the published code) so the state value equals the
  # concentration. The dose is the nominal medium concentration (40 uM
  # diclofenac x 296.15 g/mol, in ng/mL) multiplied by the medium volume, in ng.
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
        "Seeded (baseline) cell count, fixed per run at 1e5, 2e5 or 5e5 cells",
        "per insert (Methods 'Mechanistic IVIVE for metabolism phase',",
        "p. 2426). The paper's own finding is that per-cell clearance is NOT",
        "proportional to cell number (1.56-fold higher at 2e5 and 2.81-fold at",
        "5e5 versus 1e5; Discussion p. 2430), which the fractional power",
        "cov_cell_count_cl = 0.643 captures. The in-model clearance cl behaves as",
        "a per-cell first-order rate (1/h/cell, Table 4), not the mL/min/cell",
        "label printed in Table 2.",
        sep = " "
      ),
      source_name = "Cell_Count"
    )
  )

  compartmentData <- list(
    media = list(analyte = "diclofenac", units = "ng/mL", specimen = "culture medium", verified = TRUE),
    insert = list(analyte = "diclofenac", units = "ng/mL", specimen = "tissue", verified = TRUE),
    media_4ohdcf = list(analyte = "4-hydroxydiclofenac", units = "ng/mL", specimen = "culture medium", verified = TRUE),
    insert_4ohdcf = list(analyte = "4-hydroxydiclofenac", units = "ng/mL", specimen = "tissue", verified = TRUE)
  )

  # Paper-mechanistic in-vitro assay states: the medium chamber and the
  # cell-seeded mesh insert, for parent drug and for the 4-hydroxydiclofenac
  # metabolite (suffix 4ohdcf). None is an instance of a canonical PK role.
  paper_specific_compartments <- c("media", "insert", "media_4ohdcf", "insert_4ohdcf")

  population <- list(
    species = "in vitro (HepaRG human hepatoma cell line)",
    n_subjects = NA,
    disease_state = "in vitro hepatic metabolism assay (CYP2C9 probe diclofenac)",
    dose_range = "40 uM nominal diclofenac added to the culture medium",
    notes = paste(
      "HepaRG cells (derived from a female hepatocarcinoma / hepatitis-C",
      "patient) seeded into the mesh insert at 1, 2 or 5 x 10^5 cells per",
      "insert, 508 mesh. Parent diclofenac measured in the insert at 0.17,",
      "0.5, 1, 3, 6, 12, 24, 48 and 72 h; 4-hydroxydiclofenac at 3, 6, 12, 24,",
      "48 and 72 h. All conditions in triplicate. Model fit with nlmixr2 FOCEI",
      "(bootstrap n = 500).",
      sep = " "
    )
  )

  ini({
    # Weibull diffusion max-rate constants multiplying the medium-insert
    # concentration gradient (Park's vmax_p / vmax_m). Final estimates Table 2.
    lkamax <- log(0.0631)
    label("Diclofenac medium-insert diffusion rate constant, kamax (1/h)") # Table 2 Diclofenac vmax_p final = 0.0631 (RSE 20%); code lvmax_p <- log(0.0631)
    lkamax_4ohdcf <- log(0.0299)
    label("4-hydroxydiclofenac medium-insert diffusion rate constant (1/h)") # Table 2 Diclofenac vmax_m final = 0.0299 (RSE 1287%, unstable); code lvmax_m <- log(0.03)

    # Fixed 508-mesh Weibull diffusion shape, carried from the rosiglitazone
    # absorption model. ra = 1/alpha so that (ra*t)^gam1 = (t/alpha)^beta.
    lrate_weibull <- fixed(log(1 / 1.565))
    label("Weibull diffusion rate-scaling parameter, ra = 1/alpha (1/h)") # alpha = 1.565 (FIX); Results p.2429; Table 2 rounds to 1.56
    # Magnitude of the (negative) Weibull shape; the negative sign is applied in
    # model() so the transfer rate decays rather than rises (beta = -3.3).
    lshape_weibull <- fixed(log(3.3))
    label("Magnitude of the Weibull diffusion shape parameter, |beta| (unitless)") # beta = -3.3 (FIX); Table 2

    # Per-cell metabolic clearance and its cell-count scaling exponent.
    lcl <- log(4.71e-6)
    label("Per-cell metabolic clearance of diclofenac, meta (1/h/cell)") # Table 2 Diclofenac meta final = 4.7e-6 (RSE 392%); code lmeta <- log(4.71e-06); Table 4 unit 1/h/cell
    cov_cell_count_cl <- 0.643
    label("Cell-count scaling exponent on metabolic clearance (unitless)") # Table 2 Diclofenac 'scaling factor' final = 0.643 (RSE 31%); code sf <- 0.643

    # Fraction of cleared parent converted to 4-hydroxydiclofenac (logit scale).
    logitfm <- log(0.0154 / (1 - 0.0154))
    label("Logit of the fraction of cleared diclofenac converted to 4-OH-diclofenac (unitless)") # Table 2 Diclofenac 'portion' final = 0.0154 (RSE 55%); code lportion <- log(0.0155), portion = expit(lportion)

    # Insert volume, fixed to 1 so the state value equals its concentration.
    lvc <- fixed(log(1))
    label("Insert volume (mL)") # code V2 <- fix(1)

    # Fixed 30% CV metabolic-parameter variability (Methods p.2426). Encoded as
    # IIV on cl; log(0.30^2 + 1) is the log-normal variance for a 30% CV.
    # Supplement 1 fixes eta.meta to 0 for ESTIMATION; the 30% was added for
    # VALIDATION / Figure 5 (two different runs, not a conflict).
    etalcl ~ fixed(log(0.30^2 + 1))

    # Residual error fixed to zero, as in the published code (all run-to-run
    # spread is carried by the fixed 30% IIV above).
    expSd <- fixed(0)
    label("Residual error SD on log diclofenac concentration (unitless)") # code add.err <- fix(0)
    expSd_4ohdcf <- fixed(0)
    label("Residual error SD on log 4-OH-diclofenac concentration (unitless)") # code add.err_M <- fix(0)
  })

  model({
    kamax <- exp(lkamax)
    kamax_4ohdcf <- exp(lkamax_4ohdcf)
    rate_weibull <- exp(lrate_weibull)
    shape_weibull <- exp(lshape_weibull)
    cl <- exp(lcl + cov_cell_count_cl * log(CELL_COUNT) + etalcl)
    fm <- expit(logitfm)
    vc <- exp(lvc)

    # Weibull time factor: transfer rate is maximal at t = 0 and decays to 0 as
    # the chambers equilibrate. The negative exponent reproduces the published
    # (1 - exp(-((time/alpha)^beta))) with ra = 1/alpha and beta = -gam1.
    wb <- 1 - exp(-(rate_weibull * time)^(-shape_weibull))

    # Per-cell metabolic elimination of parent drug from the insert.
    elim <- cl * insert

    flow_parent <- kamax * (media - insert) * wb
    flow_metab <- kamax_4ohdcf * (media_4ohdcf - insert_4ohdcf) * wb

    d/dt(media) <- -flow_parent
    d/dt(insert) <- flow_parent - elim
    d/dt(media_4ohdcf) <- -flow_metab
    # Metabolite formed in the insert; (312.1/296.148) converts parent mass to
    # 4-OH-diclofenac mass (molecular-weight ratio).
    d/dt(insert_4ohdcf) <- flow_metab + elim * fm * (312.1 / 296.148)

    Cc <- insert / vc
    Cc_4ohdcf <- insert_4ohdcf / vc

    Cc ~ lnorm(expSd)
    Cc_4ohdcf ~ lnorm(expSd_4ohdcf)
  })
}
