Gueorguieva_2026_donanemab_amyloid <- function() {
  description <- paste(
    "Indirect-response PK/PD model for brain amyloid plaque (florbetapir /",
    "florbetaben PET, Centiloids) in participants with early symptomatic",
    "Alzheimer's disease receiving intravenous donanemab or placebo,",
    "including TRAILBLAZER-ALZ 6 and up to 130 weeks of off-treatment data",
    "from the TRAILBLAZER-ALZ 2 long-term extension. Plaque turns over with",
    "a reaccumulation (degradation) half-life of 14.2 years from an",
    "individual baseline (Box-Cox transformed IIV; a separate typical",
    "baseline for TRAILBLAZER-ALZ 6); placebo plaque stays at baseline.",
    "Donanemab stimulates the degradation rate constant through an Emax",
    "function of serum concentration (Emax 139, EC50 38.2 ug/mL). A",
    "normally distributed individual scaler (mean 0 CL, SD 17.1 CL) lets",
    "each trajectory decline to its own maximum extent of clearance,",
    "including below 0 CL. Correlated IIV on half-life, baseline and",
    "scaler; combined additive and proportional residual error. The serum",
    "donanemab driver is the companion population PK model",
    "Gueorguieva_2026_donanemab, held fixed here (the paper used its post",
    "hoc individual PK parameters).",
    sep = " "
  )
  reference <- paste(
    "Gueorguieva I, Chow K, Chua L, Elhefnawy M, Shcherbinin S, Zimmer JA,",
    "Evans CD, Wang H, Nery ESM, Brooks DA, Sims JR. Donanemab",
    "exposure-response including TRAILBLAZER-ALZ 6 and long-term",
    "off-treatment data from TRAILBLAZER-ALZ 2. Alzheimers Dement.",
    "2026;22(12):e72066. doi:10.1002/alz.72066.",
    "PK driver: modellib('Gueorguieva_2026_donanemab') (same paper).",
    sep = " "
  )
  vignette <- "Gueorguieva_2026_donanemab"

  # Amyloid plaque turnover state in Centiloids (same state name as
  # Gueorguieva_2025_donanemab_amyloid and vanMaanen_2025_amyloid).
  paper_specific_compartments <- c("plaque")
  paper_specific_parameters <- c("scaler_plaque")

  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    central = list(analyte = "donanemab", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "donanemab", units = "mg", specimen = "tissue", verified = TRUE),
    plaque = list(
      analyte = "amyloid-beta plaque (florbetapir or florbetaben PET, Centiloid scale)",
      units = "Centiloid",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight at baseline",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "PK driver only: allometric scaling normalised to 72 kg with fixed",
        "exponents 0.8 (CL, Q) and 1 (V1, V2) (Supplementary Table 1).",
        "Identified on the plaque model in the covariate search but not",
        "retained (Results 'Exposure-amyloid plaque reduction analysis').",
        sep = " "
      ),
      source_name = "WT"
    ),
    ADA_TITER = list(
      description = paste(
        "Time-varying antidrug-antibody titer as a reciprocal dilution.",
        "Reciprocal-dilution zero-encoding: ADA-negative records carry",
        "ADA_TITER = 1 (log(1) = 0); values below 1, including 0, are",
        "treated as 1 by the model.",
        sep = " "
      ),
      units = "(reciprocal dilution)",
      type = "continuous",
      negative_value = 1,
      reference_category = NULL,
      notes = paste(
        "PK driver only: CL multiplied by (1 + 0.0406 * ln(titer(t)))",
        "(Supplementary Table 1 footnote f). ADA titer was tested on the",
        "plaque half-life and baseline but not retained (Methods; Table 3).",
        sep = " "
      ),
      source_name = "titer"
    ),
    STUDY_TBALZ6 = list(
      description = paste(
        "1 = participant enrolled in TRAILBLAZER-ALZ 6 (NCT05738486);",
        "0 = any other donanemab study in the analysis (phase 1b,",
        "TRAILBLAZER-ALZ, TRAILBLAZER-EXT, TRAILBLAZER-ALZ 2). Time-fixed.",
        sep = " "
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (other donanemab studies)",
      notes = paste(
        "Selects the typical baseline amyloid plaque: 83.6 CL for",
        "TRAILBLAZER-ALZ 6 and 94.4 CL otherwise (Table 3, 'Covariate",
        "effect on baseline: TRAILBLAZER-ALZ 6 amyloid baseline').",
        sep = " "
      ),
      source_name = "STUDY"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = paste(
        "Identified in the stepwise covariate search on plaque half-life or",
        "baseline, but not retained because it reduced the between-subject",
        "variance by < 10% (Results 'Exposure-amyloid plaque reduction",
        "analysis').",
        sep = " "
      )
    ),
    APOE4_CARRIER = list(
      description = "APOE-epsilon4 carrier status",
      units = "(binary)",
      type = "binary",
      notes = "Identified in the stepwise covariate search but not retained (< 10% variance reduction; Results)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 3912L,
    n_studies = 5L,
    age_range = "54-90 years",
    age_mean = "73.7 years",
    weight_range = "31.8-157 kg",
    weight_mean = "73.8 kg",
    sex_female_pct = 56.0,
    race_ethnicity = c(
      White = 91.0,
      Black = 3.4,
      Asian = 5.0,
      `American Indian or Alaska Native` = 0.2,
      Other = 0.4,
      `Hispanic origin` = 5.9
    ),
    disease_state = "Early symptomatic Alzheimer's disease with elevated brain amyloid",
    dose_range = paste(
      "Placebo (n = 1001) or donanemab IV (n = 2911): phase 1b single and",
      "multiple 10-40 mg/kg doses; standard regimen 700 mg Q4W for three",
      "doses then 1400 mg Q4W; modified titration 350, 700, 1050 mg then",
      "1400 mg Q4W (TRAILBLAZER-ALZ 6); switch to placebo when plaque was",
      "< 11 CL on one scan or 11-25 CL on two consecutive scans",
      sep = " "
    ),
    regions = "Multinational (per-region breakdown not reported)",
    apoe4_carrier_pct = 67.1,
    notes = paste(
      "Amyloid PET column of Gueorguieva 2026 Table 1. TRAILBLAZER-ALZ 2",
      "long-term extension gives up to 130 weeks of off-treatment plaque",
      "data (Results). NONMEM 7.5.1, SAEM; 95% CI from 200 bootstrap",
      "replicates (Methods; Table 3).",
      sep = " "
    )
  )

  ini({
    # Donanemab PK driver -- fixed at the Gueorguieva_2026_donanemab
    # estimates (Supplementary Table 1); the plaque analysis used individual
    # post hoc PK parameters (Methods 'Exposure-response (amyloid plaque) model').
    lcl <- fixed(log(0.028)); label("Clearance for a 72-kg participant without antidrug antibodies (L/h)") # Supplementary Table 1: Clearance = 0.028 L/hr
    lvc <- fixed(log(3.46)); label("Central volume of distribution V1 for a 72-kg participant (L)") # Supplementary Table 1: V1 = 3.46 L
    lvp <- fixed(log(5.61)); label("Peripheral volume of distribution V2 for a 72-kg participant (L)") # Supplementary Table 1: V2 = 5.61 L
    lq <- fixed(log(0.0233)); label("Intercompartmental clearance Q for a 72-kg participant (L/h)") # Supplementary Table 1: Q = 0.0233 L/hr
    cov_wt_cl_q <- fixed(0.8); label("Allometric exponent on (WT/72) for CL and Q (unitless)") # Supplementary Table 1 footnotes b and e
    cov_wt_vc_vp <- fixed(1); label("Allometric exponent on (WT/72) for V1 and V2 (unitless)") # Supplementary Table 1 footnotes c and d
    cov_ada_titer_cl <- fixed(0.0406); label("Fractional increase in CL per unit natural log of the ADA titer (unitless)") # Supplementary Table 1: 'Effect of titer' = 0.0406

    # Amyloid plaque indirect-response model (Table 3; Supplementary Figure 9A)
    lrbase <- log(94.4); label("Typical baseline amyloid plaque outside TRAILBLAZER-ALZ 6, Centiloid scale (unitless)") # Table 3: 'Baseline amyloid plaque (Centiloid units)' = 94.4 (95% CI 92.9, 95.7)
    lrbase_tbalz6 <- log(83.6); label("Typical baseline amyloid plaque in TRAILBLAZER-ALZ 6, Centiloid scale (unitless)") # Table 3: 'TRAILBLAZER-ALZ 6 amyloid baseline' = 83.6 (95% CI 81.6, 85.8)
    boxcox_lrbase <- -0.81; label("Box-Cox shape of the baseline-plaque random effect (unitless)") # Table 3: 'Baseline amyloid plaque box-cox transformation shape parameter' = -0.81 (95% CI -0.94, -0.71)
    lthalf <- log(14.2); label("Plaque reaccumulation (degradation) half-life (year)") # Table 3: 'Plaque reaccumulation half-life (years)' = 14.2 (95% CI 13.25, 16.2)
    lemax <- log(139); label("Maximum stimulation of the plaque degradation rate constant, Emax (unitless)") # Table 3: Emax = 139 (95% CI 111.6, 217.1)
    lec50 <- log(38.2); label("Serum donanemab concentration giving half-maximal stimulation, EC50 (ug/mL)") # Table 3: 'EC50 (ug/mL)' = 38.2 (95% CI 24.2, 78.4)
    hill <- fixed(1); label("Hill coefficient GAM of the Emax function (unitless)") # Supplementary Figure 9A writes CP^GAM; GAM is not in Table 3, so held at 1 (see vignette)
    scaler_plaque <- fixed(0); label("Typical plaque scaler, Centiloid scale; centred on 0 (unitless)") # Methods: 'normally distributed scaling parameter (scaler) centered around 0 CL'

    # PK IIV, fixed at the Gueorguieva_2026_donanemab estimates; omega^2 =
    # log(1 + CV^2) (Supplementary Table 1 footnote g).
    etalcl ~ fixed(0.0923248) # Supplementary Table 1: BPV Clearance 31.1%
    etalvc ~ fixed(0.0315384) # Supplementary Table 1: BPV V1 17.9%
    etalvp ~ fixed(0.46459) # Supplementary Table 1: BPV V2 76.9%

    # Plaque IIV (Table 3), one block in the printed order half-life,
    # baseline, scaler. Log-normal CV% converted with omega^2 = log(1 + CV^2)
    # (the paper's footnote g convention); scaler variance = SD^2; the
    # covariances are printed on the omega scale.
    etalthalf + etalrbase + etascaler_plaque ~ c(
      0.39221,
      0.0791, 0.142264,
      -1.23, -1.22, 292.41
    ) # Table 3: BPV half-life 69.3%, baseline 39.1%, scaler SD 17.1 CL; covariances T1/2-base 0.0791, T1/2-scaler -1.23, base-scaler -1.22

    addSd <- 4.91; label("Additive residual error on amyloid plaque, Centiloid scale (unitless)") # Table 3: Additive (Centiloid) 4.91 (95% CI 4.71, 5.13)
    propSd <- 0.154; label("Proportional residual error on amyloid plaque (fraction)") # Table 3: Proportional 15.4% (95% CI 14.6, 16.1)
  })

  model({
    hrs_per_year <- 8766 # 365.25 days x 24 h; the half-life is printed in years

    # Donanemab PK driver (Supplementary Table 1 footnotes b-f)
    ada_titer_use <- max(ADA_TITER, 1)
    ada_cl <- 1 + cov_ada_titer_cl * log(ada_titer_use)
    cl <- exp(lcl + etalcl) * (WT / 72)^cov_wt_cl_q * ada_cl
    vc <- exp(lvc + etalvc) * (WT / 72)^cov_wt_vc_vp
    vp <- exp(lvp + etalvp) * (WT / 72)^cov_wt_vc_vp
    q <- exp(lq) * (WT / 72)^cov_wt_cl_q

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc

    # Individual plaque parameters. Typical baseline by study (Table 3);
    # baseline IIV Box-Cox transformed in the Petersson (2009) form.
    lrbase_typ <- lrbase * (1 - STUDY_TBALZ6) + lrbase_tbalz6 * STUDY_TBALZ6
    phi_lrbase <- (exp(etalrbase)^boxcox_lrbase - 1) / boxcox_lrbase
    rbase <- exp(lrbase_typ + phi_lrbase)
    thalf <- exp(lthalf + etalthalf) * hrs_per_year
    kout <- log(2) / thalf
    emax <- exp(lemax)
    ec50 <- exp(lec50)
    scaler <- scaler_plaque + etascaler_plaque

    # Supplementary Figure 9A: TRT = 1 + EMAX * CP^GAM / (CP^GAM + EC50^GAM)
    cp_pos <- max(Cc, 0)
    trt <- 1 + emax * cp_pos^hill / (cp_pos^hill + ec50^hill)

    # Supplementary Figure 9A, with the paper's state A3 = plaque + SCALER:
    #   dA3/dt = kout * (BASE + SCALER) - kout * TRT * A3,
    #   A3(0) = BASE + SCALER, PET = A3 - SCALER.
    # Written here directly for the observed PET value (plaque = A3 - SCALER).
    d/dt(plaque) <- kout * (rbase + scaler) - kout * trt * (plaque + scaler)
    plaque(0) <- rbase

    plaque ~ add(addSd) + prop(propSd)
  })
}
