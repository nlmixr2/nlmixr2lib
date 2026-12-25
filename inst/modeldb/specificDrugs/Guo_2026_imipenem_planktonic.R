Guo_2026_imipenem_planktonic <- function() {
  description <- paste(
    "In vitro (Pseudomonas aeruginosa PAO1 planktonic culture).",
    "Semi-mechanistic PK/PD time-kill model for imipenem against planktonic",
    "P. aeruginosa PAO1 (Guo 2026). Combines first-order in vitro imipenem",
    "degradation (k = 0.198 h^-1) with a two-subpopulation (susceptible S,",
    "non-growing resistant/persister R with kgr = 0) logistic-growth bacterial",
    "model featuring drug-induced S-to-R transfer (ksr, active only when",
    "imipenem is present) and linear killing of both S and R. One of four",
    "independent in vitro drug-by-lifestyle models from this paper (companions:",
    "Guo_2026_colistin_planktonic, Guo_2026_colistin_biofilm,",
    "Guo_2026_imipenem_biofilm)."
  )
  reference <- paste(
    "Guo Y, Yin J, Aulin LBS, Ciofu O, Moser C, Upadhyay PJ, Hoiby N,",
    "Wang H, Guo T, van Hasselt JGC. Pharmacodynamic modeling of colistin",
    "and imipenem against in vitro Pseudomonas aeruginosa biofilms.",
    "Biofilm. 2026;12:100387. doi:10.1016/j.bioflm.2026.100387.",
    "PMID:42598182; PMCID:PMC13471946.",
    "Structural PD equations: Eqs. 1, 2, 7, 8 and Fig. 1;",
    "PD parameter estimates: Table 1 (Planktonic, Imipenem column);",
    "in vitro imipenem degradation model: Supplementary Eq. S3 and Table S3",
    "(mean literature degradation rate from Swanson et al. 1986 and White et al. 1996)."
  )
  vignette <- "Guo_2026_colistin_imipenem_biofilm"
  dosing <- c("cdrug")
  units <- list(time = "h", dosing = "mg/L", concentration = "mg/L")

  # In vitro assay state for imipenem concentration in broth (Cdrug_exp).
  paper_specific_compartments <- c("cdrug")
  paper_specific_parameters <- c("neglog10ksr")

  compartmentData <- list(
    cdrug = list(
      analyte = "imipenem (in time-kill broth)",
      units = "mg/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    S = list(
      analyte = "Pseudomonas aeruginosa PAO1, imipenem-susceptible planktonic subpopulation",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    R = list(
      analyte = "Pseudomonas aeruginosa PAO1, imipenem-resistant/persister planktonic subpopulation",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "in vitro (Pseudomonas aeruginosa PAO1 planktonic)",
    n_subjects = 1L,
    n_studies = 1L,
    organism = "Pseudomonas aeruginosa reference strain PAO1 (planktonic culture; imipenem MIC = 1 mg/L, Hengzhuang et al. 2011)",
    model_system = paste(
      "Static in vitro time-kill assay in lysogeny broth (LB) medium over 24 h",
      "with nominal starting inoculum 10^6 CFU/mL; 168 CFU samples across",
      "imipenem concentrations 0, 0.5, 1, 2, 4, 8, 16, and 32 mg/L sampled at",
      "0, 1, 2, 4, 8, 12, and 24 h (Table S1); LLOQ = 10 CFU/mL (1 log10 CFU/mL)."
    ),
    disease_state = "In vitro P. aeruginosa PAO1 planktonic time-kill assay",
    dose_range = "Nominal imipenem 0, 0.5, 1, 2, 4, 8, 16, and 32 mg/L added at t = 0 h (Table S1)",
    regions = "Denmark and The Netherlands (University of Copenhagen / Leiden University)",
    notes = paste(
      "Estimated in NONMEM 7.5 on log10 CFU/mL observations with Beal M3 BLQ",
      "handling (LLOQ = 10 CFU/mL). Natural growth parameters (kgs, B0, Bmax)",
      "were estimated first on pooled planktonic control data from colistin and",
      "imipenem experiments and then held constant during treated-group PD",
      "estimation (Table 1 footnote a). Resistant-subpopulation growth rate kgr",
      "converged to 0 and was fixed to 0 (Table 1 footnote c, indicating",
      "non-growing persister emergence under imipenem). No inter-individual",
      "variability was estimated for the in vitro PD model. Companion models:",
      "Guo_2026_colistin_planktonic, Guo_2026_colistin_biofilm,",
      "Guo_2026_imipenem_biofilm."
    )
  )

  ini({
    # --- In vitro imipenem PK: first-order degradation (Suppl. Eq. S3, Table S3) ---
    lkel <- fixed(log(0.198)); label("First-order in vitro imipenem degradation rate constant, k; literature average (1/h)") # Table S3, Imipenem: k = 0.198 h^-1 (mean of Swanson 1986 and White 1996)

    # --- Planktonic natural growth kinetics (Eq. 1, Table 1, pooled control fit) ---
    kgrow_susceptible <- 0.9; label("Maximal growth rate constant of susceptible planktonic bacteria, kgs (1/h)") # Table 1, Planktonic (pooled controls, footnote a): kgs = 0.9 h^-1 (RSE 8%)
    kgrow_resistant <- fixed(0); label("Maximal growth rate constant of resistant planktonic bacteria, kgr (1/h)") # Table 1, Planktonic Imipenem (footnote c): converged to 0 and fixed as 0
    log10_cfu0 <- 5.67; label("Baseline planktonic bacterial count, B0 (log10 CFU/mL)") # Table 1, Planktonic (pooled controls, footnote a): B0 = 5.67 log10 CFU/mL (RSE 2%)
    log10_cfumax <- 9.52; label("Stationary-phase planktonic bacterial count, Bmax (log10 CFU/mL)") # Table 1, Planktonic (pooled controls, footnote a): Bmax = 9.52 log10 CFU/mL (RSE 1%)

    # --- Imipenem PD on planktonic bacteria (Eqs. 2, 7, 8, Table 1) ---
    neglog10ksr <- 1.46; label("Negative log10 susceptible-to-resistant transfer rate constant, -log10(ksr) (unitless)") # Table 1, Planktonic Imipenem: ksr = 1.46 (-log10 h^-1, RSE 8%); Discussion confirms 10^-1.46 h^-1
    slope_s <- 0.857; label("Linear drug-effect coefficient in susceptible planktonic bacteria, SlopeS (L/(mg*h))") # Table 1, Planktonic Imipenem: SlopeS = 0.857 L/(mg*h) (RSE 4%)
    slope_r <- 0.135; label("Linear drug-effect coefficient in resistant planktonic bacteria, SlopeR (L/(mg*h))") # Table 1, Planktonic Imipenem: SlopeR = 0.135 L/(mg*h) (RSE 4%)

    # --- Residual error (Table 1; verified against Fig. 2B 10th-90th VPC width as SD) ---
    addSd <- 1.25; label("Additive residual SD on log10 bacterial count, RES (log10 CFU/mL)") # Table 1, Planktonic Imipenem: RES = 1.25 (RSE 7%); Fig. 2B 10th-90th VPC ribbon confirms SD = 1.25
  })

  model({
    kel <- exp(lkel)
    bmax <- 10^log10_cfumax

    # In vitro imipenem degradation (Suppl. Eq. S3): dose nominal C0 (mg/L)
    # into cdrug at t = 0.
    d/dt(cdrug) <- -kel * cdrug

    # Linear drug killing and drug-induced S-to-R transfer (Eqs. 2, 7, 8).
    c_eff <- max(cdrug, 0)
    edrug_s <- slope_s * c_eff
    edrug_r <- slope_r * c_eff
    if (c_eff > 0) {
      ksr_eff <- 10^(-neglog10ksr)
    } else {
      ksr_eff <- 0
    }

    # Bacterial growth and killing ODEs (Eqs. 7-8)
    d/dt(S) <- (1 - (S + R) / bmax) * kgrow_susceptible * S - ksr_eff * S - edrug_s * S
    d/dt(R) <- (1 - (S + R) / bmax) * kgrow_resistant * R + ksr_eff * S - edrug_r * R

    # Initial conditions
    S(0) <- 10^log10_cfu0
    R(0) <- 0
    cdrug(0) <- 0

    # Observation: log10 total viable count (CFU/mL), floored to stay finite
    log_cfu <- log10(max(S + R, 1e-30))
    log_cfu ~ add(addSd)
  })
}
