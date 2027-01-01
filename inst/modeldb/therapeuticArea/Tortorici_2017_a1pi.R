Tortorici_2017_a1pi <- function() {
  description <- "Empirical disease-progression model of intravenous alpha-1 proteinase inhibitor (A1-PI) augmentation therapy in alpha-1 antitrypsin deficiency (Tortorici 2017; companion ASCPT 2016 poster Rogers 2016). Combines a sequential dose-exposure regression that predicts the per-subject median trough serum A1-PI from average dose rate (mg/day, supplied as DOSE covariate), baseline body weight, and baseline endogenous A1-PI, with a piecewise-linear-in-time exposure-response model that predicts CT lung density at total lung capacity from the dose-derived A1-PI exposure and baseline FEV1, with a slope transition at 720 days separating the RAPID-RCT and RAPID-OLE study phases. Uses the unrounded four-decimal parameter estimates printed in Rogers 2016 (Tables 2 and 3; notably theta2 = 0.0152 vs. 0.02 rounded to two decimal places in Tortorici 2017 Table 2) together with the full piecewise-linear structural specification, 720-day knot, and 1.6 L FEV1 reference from Tortorici 2017."

  reference <- paste(
    "Tortorici MA, Rogers JA, Vit O, Bexon M, Sandhaus RA, Burdon J,",
    "Chorostowska-Wynimko J, Thompson P, Stocks J, McElvaney NG, Chapman KR,",
    "Edelman JM. Quantitative disease progression model of alpha-1 proteinase",
    "inhibitor therapy on computed tomography lung density in patients with",
    "alpha-1 antitrypsin deficiency. Br J Clin Pharmacol 2017;83(11):2386-2397.",
    "doi:10.1111/bcp.13358.",
    "Companion ASCPT 2016 poster (unrounded 4-decimal parameter tables):",
    "Rogers JA, Tortorici MA, Vit O, Bexon M, Sandhaus RA, Burdon J,",
    "Piitulainen E, Seersholm N, Stocks J, McElvaney NG, Chapman KR,",
    "Edelman JM. Dose-Response and Exposure-Response Modeling of Alpha-1",
    "Proteinase Inhibitor (A1-PI) in Patients with A1-PI Deficiency Based on",
    "RAPID and RAPID Extension Trials. ASCPT Annual Meeting, March 8-12, 2016,",
    "San Diego, CA, Poster PI-132.",
    "https://metrumrg.com/wp-content/uploads/2017/06/Rogers_CSLBehring_ASCPT_03.2016.pdf",
    sep = " "
  )
  vignette <- "Tortorici_2017_a1pi"
  units <- list(
    time = "day",
    dosing = "mg/day (per-subject average dose rate, supplied as the DOSE covariate column; the model is an empirical regression and does not consume rxode2 dose events)",
    concentration = "umol/L (serum A1-PI, observation Cc); g/L (CT lung density at total lung capacity, observation lungDens)"
  )

  covariateData <- list(
    DOSE = list(
      description = "Per-subject time-fixed average A1-PI dose rate during the modelled study phase (mg/day; not weight-normalised). Computed from the prescribed weekly weight-based regimen as DOSE = (mg_per_kg_per_week * WT) / 7. The reference 60 mg/kg/wk regimen for a 77 kg subject corresponds to DOSE ~ 660 mg/day; the placebo arm has DOSE = 0.",
      units = "mg/day",
      type = "continuous",
      reference_category = NULL,
      notes = "Tortorici 2017 / Rogers 2016 dose-exposure model (DOSE in Tortorici 2017 Equation 6 and Rogers 2016 Methods is the average daily mg dose, denoted Dij). Time-fixed within a study phase; the user can switch DOSE between simulation phases by stratifying the dataset, but the algebraic dose-exposure relationship has no PK lag, so transitions appear as instantaneous step changes in Cc. Use case (a) of the canonical DOSE entry: per-subject assigned dose level used as a regressor in a PD / dose-exposure model that does not instantiate a PK ODE.",
      source_name = "Dij"
    ),
    WT = list(
      description = "Body weight at baseline.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Tortorici 2017 / Rogers 2016 used baseline weight; mean (SD) reported in Tortorici 2017 Table 1 was 75.9 (16.2) kg in the A1-PI arm and 79.5 (13.9) kg in placebo. Power-form effect on the dose-exposure slope: (WT/77)^theta3 with theta3 = -0.8507 (Rogers 2016 Table 2; rounded to -0.85 in Tortorici 2017 Table 2) and reference 77 kg (the median-weight reference individual used for covariate predictions).",
      source_name = "WT"
    ),
    A1PI = list(
      description = "Baseline (pre-treatment) endogenous serum alpha-1 proteinase inhibitor concentration. Each subject's screening A1-PI value, used as the Cbase covariate in Tortorici 2017 Equation 6 and Rogers 2016 Methods.",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Two power-form effects: (A1PI/5.5)^theta7 with theta7 = 0.7293 (Rogers 2016 Table 2; renumbered theta5 = 0.73 in Tortorici 2017 Table 2) on the placebo-arm post-treatment exposure intercept, and (A1PI/5.5)^theta4 with theta4 = -0.1186 (Rogers 2016 Table 2; rounded to -0.12 in Tortorici 2017 Table 2) on the dose-rate slope. The reference 5.5 umol/L corresponds approximately to the median pre-treatment A1-PI in the RAPID-RCT placebo arm (Tortorici 2017 Methods, dose-exposure section). RAPID enrolment criteria restricted A1PI to <= 11 umol/L (severe deficiency).",
      source_name = "Cbase"
    ),
    FEV1 = list(
      description = "Baseline forced expiratory volume in 1 second; absolute volume in litres.",
      units = "L",
      type = "continuous",
      reference_category = NULL,
      notes = "Linear-deviation effect on the lung-density decline rate: cov_fev1_dpr * (FEV1 - 1.6), where 1.6 L is the cohort reference from Tortorici 2017 (Table 1 shows mean (SD) of 1.6 (0.5) L in both arms of RAPID-RCT; Rogers 2016 Table 4 uses 1.5 L for its reference row). Estimate = +0.5600 (g/L/year per L FEV1; Rogers 2016 Table 3 theta4 = 0.5600, Tortorici 2017 Table 3 theta5 = 0.56); patients with lower FEV1 have steeper natural decline rates independent of A1-PI exposure. The covariate effect modifies the natural disease-progression rate, not the exposure response itself.",
      source_name = "FEV1"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 134L,
    n_studies = 2L,
    age_range = "approximately 30-65 years",
    age_median = "53 years",
    weight_range = "approximately 50-150 kg",
    weight_median = "77 kg",
    sex_female_pct = NA_real_,
    race_ethnicity = NA_character_,
    disease_state = "Adults with severe alpha-1 antitrypsin deficiency and clinical emphysema (RAPID enrolment criteria: PI*ZZ or rare deficient genotype, A1-PI level <= 11 umol/L, FEV1 35-70% predicted, post-bronchodilator FEV1/FVC < 70%).",
    dose_range = "60 mg/kg weekly intravenous infusion (single dose level studied in RAPID-RCT and RAPID-OLE). Bootstrap dose-exposure simulations in the paper and poster extrapolated to 90 and 120 mg/kg/week.",
    regions = "International multi-center: Australia, Canada, multiple European countries, USA in RAPID-RCT (n=180); RAPID-OLE continued non-USA enrolment (n=140) because A1-PI augmentation therapy was already approved in the USA.",
    fev1_median = "1.6 L (Tortorici 2017 Table 1 mean; Rogers 2016 Table 4 Ref row = 1.5 L)",
    a1pi_bl_median = "approximately 6 umol/L (Tortorici 2017 Table 1: 6.38 (4.62) umol/L active arm; 5.94 (2.42) umol/L placebo arm; Rogers 2016 Table 4 Ref row = 5.34 umol/L)",
    notes = "Population is the combined RAPID and RAPID Extension exposure-response analysis set: 164 subjects in RAPID (78 placebo, 86 active) and 134 subjects in RAPID & RAPID Extension (61 placebo, 73 active; Rogers 2016 Table 1) who had at least one post-baseline CT lung-density measurement. The dose-exposure analysis set comprised 170 subjects in RAPID (81 placebo, 89 active) and 138 in RAPID & RAPID Extension (64 placebo, 74 active; 308 subject-phases total). Trial NCT identifiers: NCT00261833 (RAPID-RCT), NCT00670007 (RAPID-OLE). Baseline demographics are from Tortorici 2017 Table 1 (RAPID-RCT ITT n=180) and Rogers 2016 Table 1."
  )

  paper_specific_parameters <- c("lc_pbo", "lcslope", "dpr_pbo", "dpr_phase2")

  ini({
    # ============================================================
    # Dose-exposure layer (Tortorici 2017 Equation 6; Rogers 2016 Methods
    # and Table 2 for unrounded 4-decimal parameter values).
    # The published equation is
    #   Cij = ( theta1 * exp(eta1) * (Cbase/5.5)^theta7
    #         + theta2 * (WT/77)^theta3 * (Cbase/5.5)^theta4 * Dij )
    #         * exp(epsilon_ij)
    # (theta7 in Rogers 2016 is renumbered theta5 in Tortorici 2017).
    # theta1 is reported as 5.4180 (rounded to 5.42 in Tortorici 2017) with
    # units '(uM)' / '(umol l-1)' while the row description reads
    # 'Log A1-PI exposure for placebo'; reading 5.4180 as a back-transformed
    # (linear) value is the only interpretation consistent with the equation,
    # with the placebo-arm baseline (~5.4-6 umol/L), and with Figure 1/2
    # predictions (~15.5 umol/L typical post-treatment A1-PI at 60 mg/kg/wk
    # for a 77 kg subject). Notably, Tortorici 2017 Table 2 rounded theta2
    # from 0.0152 to 0.02 (+31.6%), which inflated predicted 60 mg/kg/wk
    # exposure from 15.45 to 18.62 umol/L; Rogers 2016 Table 2 supplies the
    # unrounded 4-decimal estimates for all parameters.
    # ============================================================

    # Linear-scale typical placebo-arm post-treatment A1-PI exposure
    lc_pbo    <- log(5.4180)       ; label("Typical placebo-arm A1-PI exposure (umol/L)")  # Rogers 2016 Table 2 theta1 = 5.4180 (95% CI 5.2273-5.6153); Tortorici 2017 Table 2 theta1 = 5.42
    # Linear-scale slope of A1-PI exposure with respect to average dose rate
    lcslope   <- log(0.0152)       ; label("A1-PI exposure slope vs dose rate ((umol/L)/(mg/day))")  # Rogers 2016 Table 2 theta2 = 0.0152 (95% CI 0.0146-0.0158); rounded to 0.02 in Tortorici 2017 Table 2
    # Allometric weight exponent on the dose-rate slope; -0.8507 is consistent
    # with Kleiber's law (weight-based clearance) per both sources
    cov_wt_cslope    <- -0.8507      ; label("WT power exponent on dose-rate slope (unitless)")  # Rogers 2016 Table 2 theta3 = -0.8507 (95% CI -1.0198 to -0.6817); Tortorici 2017 Table 2 theta3 = -0.85
    # Power exponent on baseline endogenous A1-PI for the dose-rate slope
    cov_a1pi_cslope  <- -0.1186      ; label("Baseline A1PI power exponent on dose-rate slope (unitless)")  # Rogers 2016 Table 2 theta4 = -0.1186 (95% CI -0.2745 to -0.0372 [poster UB sign typo for +0.0372]); Tortorici 2017 Table 2 theta4 = -0.12
    # Power exponent on baseline endogenous A1-PI for the placebo intercept
    cov_a1pi_cpbo    <-  0.7293      ; label("Baseline A1PI power exponent on placebo intercept (unitless)")  # Rogers 2016 Table 2 theta7 = 0.7293 (95% CI 0.6195-0.8391); Tortorici 2017 Table 2 theta5 = 0.73

    # IIV on placebo-arm typical exposure (log-scale SD = 0.0662; variance 0.00438244)
    etalc_pbo ~ 0.00438244         # Rogers 2016 Table 2 omega1 = 0.0662 (log-scale SD; 0.0662^2 = 0.00438244); Tortorici 2017 Table 2 omega1 = 0.07

    # Residual: exp(epsilon_ij) multiplying the dose-exposure expression (Eq. 1
    # and the Rogers 2016 poster), i.e. additive on the log scale (lognormal).
    expSd <- 0.1480               ; label("Residual SD on the log scale, Cc (unitless)")  # Rogers 2016 Table 2 sigma = 0.1480 (95% CI 0.1308-0.1675); Tortorici 2017 Table 2 sigma = 0.15

    # ============================================================
    # Exposure-response layer (Tortorici 2017 Equations 7-10; Rogers 2016
    # Methods and Table 3 for unrounded 4-decimal parameter values).
    # The published structure is
    #   Y_ijk = Int_i + DP_i1 * min(720_days, t_ijk)
    #                  + DP_i2 * max(0, t_ijk - 720_days) + epsilon_ijk
    # with intercept and slopes:
    #   Int_i  = theta1 + eta1_i
    #   DP_i1  = (theta2 + eta2_i) + (theta3 + eta3_i) * Ci_centered
    #            + theta4 * (FEV1_i - FEV1_median)
    #   DP_i2  = DP_i1 + (theta5 + eta5_i)
    # (Rogers 2016 labels the FEV1 slope theta4 and the Extension-phase shift
    # theta5/omega5; Tortorici 2017 swaps those two indices to theta5 and
    # theta4/omega4). Time t in equations 7-10 is days since RAPID-RCT
    # randomisation; disease-progression slopes are reported in g/L/year, so
    # a /365.25 conversion is applied inside model() (see 't_yr' below).
    # ============================================================

    # Pre-treatment lung density intercept (g/L)
    rbase_lung_density          <-  46.8898       ; label("Pre-treatment lung density at TLC (g/L)")  # Rogers 2016 Table 3 theta1 = 46.8898 (95% CI 44.5295-49.2501); Tortorici 2017 Table 3 theta1 = 46.89
    # Placebo-arm lung-density decline rate (g/L/year); negative = density loss
    dpr_pbo      <-  -2.1789       ; label("Placebo-arm lung-density decline rate (g/L/year)")  # Rogers 2016 Table 3 theta2 = -2.1789 (95% CI -2.6142 to -1.7436); Tortorici 2017 Table 3 theta2 = -2.18
    # Slope of decline rate vs A1-PI exposure (centered at typical placebo level)
    cov_cc_dpr     <-  0.0625        ; label("A1-PI exposure effect on decline rate ((g/L/year)/(umol/L))")  # Rogers 2016 Table 3 theta3 = 0.0625 (95% CI 0.0147-0.1103); Tortorici 2017 Table 3 theta3 = 0.06
    # Phase-2 (RAPID-OLE) increment on decline rate (g/L/year)
    dpr_phase2   <-  0.2025        ; label("RAPID-OLE phase increment on decline rate (g/L/year)")  # Rogers 2016 Table 3 theta5 = 0.2025 (95% CI -0.970 to 0.7020); Tortorici 2017 Table 3 theta4 = 0.20
    # Baseline FEV1 effect on decline rate ((g/L/year)/L deviation from median)
    cov_fev1_dpr   <-  0.5600        ; label("Baseline FEV1 effect on decline rate ((g/L/year)/L)")  # Rogers 2016 Table 3 theta4 = 0.5600 (95% CI 0.1249-0.9952); Tortorici 2017 Table 3 theta5 = 0.56

    # 3x3 correlated IIV block on (intercept, decline-rate, exposure-effect):
    # variances and covariances reconstructed from Rogers 2016 Table 3 SDs
    # and correlations (Tortorici 2017 Table 3 reports the 2-decimal rounded
    # counterparts).
    # SDs:   omega1 = 15.2815 (Int), omega2 = 1.3176 (DPR), omega3 = 0.0903 (Cc effect)
    # Corrs: omega12 = -0.2695, omega13 = 0.2629, omega23 = -0.7546
    # Lower-triangle (row-wise):
    #   var1                            = 15.2815^2              = 233.524242
    #   cov12 = -0.2695*15.2815*1.3176  = -5.426357
    #   var2                            = 1.3176^2               = 1.736070
    #   cov13 =  0.2629*15.2815*0.0903  =  0.362781
    #   cov23 = -0.7546*1.3176*0.0903   = -0.089782
    #   var3                            = 0.0903^2               = 0.008154
    etarbase_lung_density + etadpr_pbo + etacov_cc_dpr ~ c(
      233.524242,
      -5.426357, 1.736070,
      0.362781, -0.089782, 0.008154
    )                              # Rogers 2016 Table 3 omega1..3 SDs and corr matrix (Tortorici 2017 Table 3 rounded)

    # Phase-2 IIV (poorly estimated; SD = 0.2322 with very wide CI 0-6644.5198,
    # retained on conservative-prediction grounds per Tortorici 2017 Model
    # validity and limitations section).
    etadpr_phase2 ~ 0.053917       # Rogers 2016 Table 3 omega5 = 0.2322 (SD; 0.2322^2 = 0.053917); Tortorici 2017 Table 3 omega4 = 0.23

    # Additive residual error on lung density (g/L)
    addSd_lungDens <- 2.5985       ; label("Additive residual SD on lung density (g/L)")  # Rogers 2016 Table 3 sigma = 2.5985 (95% CI 2.4519-2.7539); Tortorici 2017 Table 3 sigma = 2.60
  })

  model({
    # ----- Reference values used inside derived quantities -----
    # Reference body weight for the dose-exposure allometric term: median 77 kg
    # (Tortorici 2017 Methods, dose-exposure section: "a reference individual
    # with a weight of 77.0 kg"; Rogers 2016 Methods equation uses WT_i / 77).
    # Reference baseline A1-PI for the power-form effects: median 5.5 umol/L
    # (Tortorici 2017 Methods; Rogers 2016 Methods equation uses C_i^base / 5.5).
    # Reference FEV1 for the decline-rate covariate effect: 1.6 L from
    # Tortorici 2017 Table 1 (mean 1.6 L in both arms).
    ref_wt_kg    <- 77
    ref_a1pi     <- 5.5
    ref_fev1_l   <- 1.6
    knot_days    <- 720
    days_per_yr  <- 365.25

    # ----- Dose-exposure layer (Tortorici 2017 Eq 6 / Rogers 2016 Methods) -----
    # Subject-specific placebo-arm exposure: theta1 * exp(eta1) * (Cbase/5.5)^theta7
    cc_pbo   <- exp(lc_pbo + etalc_pbo) * (A1PI / ref_a1pi)^cov_a1pi_cpbo
    # Subject-specific dose-rate slope: theta2 * (WT/77)^theta3 * (Cbase/5.5)^theta4
    cc_slope <- exp(lcslope) * (WT / ref_wt_kg)^cov_wt_cslope * (A1PI / ref_a1pi)^cov_a1pi_cslope
    # Predicted A1-PI exposure (Cc) given subject-specific dose rate (DOSE)
    Cc <- cc_pbo + cc_slope * DOSE

    # ----- Exposure-response layer (Tortorici 2017 Eqs 7-10 / Rogers 2016 Methods) -----
    # Convert time to years to match the g/L/year units of the decline-rate
    # parameters in Table 3. Tortorici 2017 equation 7 writes t in days while
    # the decline rates DP are in g/L/year, so t/days_per_yr is the consistent
    # dimensional choice.
    t_yr      <- t / days_per_yr
    knot_yr   <- knot_days / days_per_yr  # ~1.971 years

    # Center A1-PI exposure at the typical placebo-arm level (~ theta1 = 5.4180).
    # The paper centers Ci* at the median placebo level observed in RAPID-RCT
    # so that theta2 + eta2 represents the decline rate that would be seen at
    # placebo-equivalent exposure ("the natural rate of lung density decline").
    Cc_centered <- Cc - exp(lc_pbo)

    # Subject-specific intercept and slopes (each eta placed on its own
    # mu-referenced line for rxode2 / nlmixr2 mu-reference parsing).
    Int_i      <- rbase_lung_density + etarbase_lung_density
    dpr_pbo_i  <- dpr_pbo + etadpr_pbo
    ecc_dpr_i  <- cov_cc_dpr + etacov_cc_dpr
    dpr_p2_i   <- dpr_phase2 + etadpr_phase2

    DP1_i <- dpr_pbo_i + ecc_dpr_i * Cc_centered + cov_fev1_dpr * (FEV1 - ref_fev1_l)
    DP2_i <- DP1_i + dpr_p2_i

    # Piecewise-linear lung density (g/L) over time
    seg1 <- min(knot_yr, t_yr)
    seg2 <- max(0, t_yr - knot_yr)
    lungDens <- Int_i + DP1_i * seg1 + DP2_i * seg2

    # ----- Residual error -----
    Cc       ~ lnorm(expSd)
    lungDens ~ add(addSd_lungDens)
  })
}
