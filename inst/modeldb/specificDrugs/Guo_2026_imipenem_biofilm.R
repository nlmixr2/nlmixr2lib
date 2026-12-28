Guo_2026_imipenem_biofilm <- function() {
  description <- paste(
    "In vitro (Pseudomonas aeruginosa PAO1 alginate-bead biofilm culture).",
    "Semi-mechanistic PK/PD time-kill model for imipenem against biofilm-embedded",
    "P. aeruginosa PAO1 (Guo 2026). Combines first-order in vitro imipenem",
    "degradation (k = 0.198 h^-1) with a 4-compartment biofilm",
    "diffusion-retardation transit delay (MTT = 3.2 h) driving a",
    "two-subpopulation (susceptible S, non-growing resistant/persister R with",
    "kgr = 0) logistic-growth bacterial model featuring drug-induced S-to-R",
    "transfer (ksr), Emax killing of S, and linear killing of R. One of four",
    "independent in vitro drug-by-lifestyle models from this paper (companions:",
    "Guo_2026_colistin_planktonic, Guo_2026_colistin_biofilm,",
    "Guo_2026_imipenem_planktonic)."
  )
  reference <- paste(
    "Guo Y, Yin J, Aulin LBS, Ciofu O, Moser C, Upadhyay PJ, Hoiby N,",
    "Wang H, Guo T, van Hasselt JGC. Pharmacodynamic modeling of colistin",
    "and imipenem against in vitro Pseudomonas aeruginosa biofilms.",
    "Biofilm. 2026;12:100387. doi:10.1016/j.bioflm.2026.100387.",
    "PMID:42598182; PMCID:PMC13471946.",
    "Structural PD equations: Eqs. 1, 2, 4, 5, 6, 7, 8 and Fig. 1;",
    "PD parameter estimates: Table 1 (Biofilm, Imipenem column);",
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
    effect1 = list(
      analyte = "imipenem (biofilm diffusion-retardation transit compartment 1)",
      units = "mg/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    effect2 = list(
      analyte = "imipenem (biofilm diffusion-retardation transit compartment 2)",
      units = "mg/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    effect3 = list(
      analyte = "imipenem (biofilm diffusion-retardation transit compartment 3)",
      units = "mg/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    effect4 = list(
      analyte = "imipenem (biofilm diffusion-retardation transit compartment 4)",
      units = "mg/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    S = list(
      analyte = "Pseudomonas aeruginosa PAO1, imipenem-susceptible biofilm subpopulation",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    R = list(
      analyte = "Pseudomonas aeruginosa PAO1, imipenem-resistant/persister biofilm subpopulation",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "in vitro (Pseudomonas aeruginosa PAO1 alginate-bead biofilm)",
    n_subjects = 1L,
    n_studies = 1L,
    organism = "Pseudomonas aeruginosa reference strain PAO1 embedded in 50-100 um seaweed alginate beads (imipenem MBIC = 8 mg/L, Hengzhuang et al. 2011, 2013)",
    model_system = paste(
      "Static in vitro alginate-bead biofilm time-kill assay in lysogeny broth",
      "(LB) medium over 24 h with nominal starting inoculum 10^6 CFU/mL; 168 CFU",
      "samples across imipenem concentrations 0, 0.5, 2, 8, 32, 128, 512, and",
      "2048 mg/L sampled at 0, 1, 2, 4, 8, 12, and 24 h (Table S1);",
      "LLOQ = 10 CFU/mL (1 log10 CFU/mL)."
    ),
    disease_state = "In vitro P. aeruginosa PAO1 alginate-bead biofilm time-kill assay",
    dose_range = "Nominal imipenem 0, 0.5, 2, 8, 32, 128, 512, and 2048 mg/L added at t = 0 h (Table S1)",
    regions = "Denmark and The Netherlands (University of Copenhagen / Leiden University)",
    notes = paste(
      "Estimated in NONMEM 7.5 on log10 CFU/mL observations with Beal M3 BLQ",
      "handling (LLOQ = 10 CFU/mL). Natural growth parameters (kgs, B0, Bmax)",
      "were estimated first on pooled biofilm control data from colistin and",
      "imipenem experiments and then held constant during treated-group PD",
      "estimation (Table 1 footnote a). Resistant-subpopulation growth rate kgr",
      "converged to 0 and was fixed to 0 (Table 1 footnote c). Biofilm",
      "diffusion delay uses n = 4 transit compartments (effect1-effect4) with",
      "ktr = 1.57 h^-1, giving MTT = (n+1)/ktr = 3.18 h (reported as 3.2 h).",
      "No inter-individual variability was estimated for the in vitro PD model.",
      "Companion models: Guo_2026_colistin_planktonic,",
      "Guo_2026_colistin_biofilm, Guo_2026_imipenem_planktonic."
    )
  )

  ini({
    # --- In vitro imipenem PK: first-order degradation (Suppl. Eq. S3, Table S3) ---
    lkel <- fixed(log(0.198)); label("First-order in vitro imipenem degradation rate constant, k; literature average (1/h)") # Table S3, Imipenem: k = 0.198 h^-1 (mean of Swanson 1986 and White 1996)

    # --- Biofilm natural growth kinetics (Eq. 1, Table 1, pooled control fit) ---
    kgrow_susceptible <- 0.572; label("Maximal growth rate constant of susceptible biofilm bacteria, kgs (1/h)") # Table 1, Biofilm (pooled controls, footnote a): kgs = 0.572 h^-1 (RSE 8%)
    kgrow_resistant <- fixed(0); label("Maximal growth rate constant of resistant biofilm bacteria, kgr (1/h)") # Table 1, Biofilm Imipenem (footnote c): converged to 0 and fixed as 0
    log10_cfu0 <- 5.9; label("Baseline biofilm bacterial count, B0 (log10 CFU/mL)") # Table 1, Biofilm (pooled controls, footnote a): B0 = 5.9 log10 CFU/mL (RSE 2%)
    log10_cfumax <- 9.24; label("Stationary-phase biofilm bacterial count, Bmax (log10 CFU/mL)") # Table 1, Biofilm (pooled controls, footnote a): Bmax = 9.24 log10 CFU/mL (RSE 2%)

    # --- Biofilm diffusion-retardation transit delay (Eqs. 5-6, Table 1, N = 4) ---
    lktr <- log(1.57); label("Biofilm diffusion-retardation transit rate constant, ktr (1/h)") # Table 1, Biofilm Imipenem: ktr = 1.57 h^-1 (RSE 9%), N = 4 transit compartments

    # --- Imipenem PD on biofilm bacteria (Eqs. 2, 4, 7, 8, Table 1) ---
    neglog10ksr <- 2.3; label("Negative log10 susceptible-to-resistant transfer rate constant, -log10(ksr) (unitless)") # Table 1, Biofilm Imipenem: ksr = 2.3 (-log10 h^-1, RSE 7%); Discussion confirms 10^-2.3 h^-1
    emax_s <- 54.6; label("Maximal kill rate constant in susceptible biofilm bacteria, EmaxS (1/h)") # Table 1, Biofilm Imipenem: EmaxS = 54.6 h^-1 (RSE 16%)
    ec50_s <- 170; label("Imipenem concentration giving 50% of EmaxS in susceptible biofilm bacteria, EC50S (mg/L)") # Table 1, Biofilm Imipenem: EC50S = 170 mg/L (RSE 12%)
    slope_r <- 0.0021; label("Linear drug-effect coefficient in resistant biofilm bacteria, SlopeR (L/(mg*h))") # Table 1, Biofilm Imipenem: SlopeR = 0.0021 L/(mg*h) (RSE 14%)

    # --- Residual error (Table 1; verified against Fig. 2B 10th-90th VPC width as SD) ---
    addSd <- 0.977; label("Additive residual SD on log10 bacterial count, RES (log10 CFU/mL)") # Table 1, Biofilm Imipenem: RES = 0.977 (RSE 6%); Fig. 2B 10th-90th VPC ribbon confirms SD = 0.977
  })

  model({
    kel <- exp(lkel)
    ktr <- exp(lktr)
    bmax <- 10^log10_cfumax

    # In vitro imipenem degradation (Suppl. Eq. S3): dose nominal C0 (mg/L)
    # into cdrug at t = 0.
    d/dt(cdrug) <- -kel * cdrug

    # Biofilm diffusion-retardation transit chain (Eq. 5, n = 4)
    d/dt(effect1) <- ktr * cdrug - ktr * effect1
    d/dt(effect2) <- ktr * effect1 - ktr * effect2
    d/dt(effect3) <- ktr * effect2 - ktr * effect3
    d/dt(effect4) <- ktr * effect3 - ktr * effect4

    # Emax killing on S and linear killing on R driven by effect4; drug-induced
    # S-to-R transfer active only when antibiotic is present (Eqs. 2, 4, 7, 8).
    c_eff <- max(effect4, 0)
    edrug_s <- emax_s * c_eff / (ec50_s + c_eff)
    edrug_r <- slope_r * c_eff
    if (cdrug > 0) {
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
    effect1(0) <- 0
    effect2(0) <- 0
    effect3(0) <- 0
    effect4(0) <- 0

    # Observation: log10 total viable count (CFU/mL), floored to stay finite
    log_cfu <- log10(max(S + R, 1e-30))
    log_cfu ~ add(addSd)
  })
}
