FDA_2003_omalizumab <- function() {
  description <- paste(
    "Mechanism-based binding population PK/PD model for subcutaneous omalizumab",
    "and free / total IgE in 2375 children (6 to under 12 years), adolescents and",
    "adults with allergic asthma and healthy atopic adults, fitted by the sponsor",
    "(Genentech/Novartis) to six pooled studies (IA05, 010, 008, 009, 011, 2204)",
    "and tabulated in the FDA Clinical Pharmacology review of the pediatric",
    "efficacy supplement BLA 103976/S-5149. Free omalizumab, free IgE and the",
    "omalizumab-IgE complex each have their own apparent clearance and volume",
    "(free omalizumab and free IgE share one volume) and are coupled by",
    "instantaneous-equilibrium binding with a dissociation constant that depends",
    "on baseline IgE and on the total-omalizumab to total-IgE molar ratio. Body",
    "weight scales every clearance, both volumes and the IgE production rate",
    "(power covariates centred at 70 kg); baseline IgE scales free-IgE clearance,",
    "IgE production and Kd (centred at 365 ng/mL). First-order SC absorption;",
    "all disposition parameters are apparent (divided by F). Outputs: total",
    "omalizumab (ug/mL), total IgE and free IgE (ng/mL)."
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research. BLA 103976 (Xolair, omalizumab; Genentech/Novartis), Clinical",
    "Pharmacology Review of the pediatric efficacy supplement S-5149 (allergic",
    "asthma, 6 to under 12 years; submitted December 2008; reviewer Sang M.",
    "Chung, acting team leader Partha Roy): Figure 2 model equations (review",
    "p. 10), Table 6 'Estimated parameters for the population omalizumab-IgE",
    "model' (p. 12), Tables 1-2 study and demographic summaries (pp. 5-6).",
    "Listed on Drugs@FDA under BLA 103976 (original approval 2003-06-20).",
    "URL:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/103976s5149_Omalizumab_ClinPharm_PREA.pdf.",
    "Structural model from Hayashi N, Tsukamoto Y, Sallas WM, Lowe PJ. Br J Clin",
    "Pharmacol. 2007;63(5):548-561. doi:10.1111/j.1365-2125.2006.02803.x."
  )
  vignette <- "FDA_2003_omalizumab"
  units <- list(
    time = "day",
    dosing = "mg",
    concentration = "ug/mL (total omalizumab); ng/mL (total IgE, free IgE)"
  )

  compartmentData <- list(
    depot = list(analyte = "omalizumab", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "omalizumab", units = "nmol", specimen = "serum", verified = TRUE),
    target_total = list(analyte = "IgE", units = "nmol", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Baseline body weight; power covariate on CL_X/F, CL_E/F, CL_C/F,",
        "V_X/F (= V_E/F), V_C/F and R_E/F, all centred at 70 kg (Table 6",
        "footnotes * and **)."
      ),
      source_name = "Bodyweight"
    ),
    IMMUNOGLOBULIN_E = list(
      description = "Baseline serum total IgE concentration (pretreatment)",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power covariate on CL_E/F, R_E/F and Kd, centred at 365 ng/mL (Table 6",
        "footnote **; the Kd row carries no footnote and the same 365 ng/mL is",
        "assumed). Also initialises the total-IgE state:",
        "target_total(0) = IMMUNOGLOBULIN_E / MW_IgE * V_E. The review's dosing",
        "tables use IU/mL; 1 IU/mL = 2.42 ng/mL (Hayashi 2007)."
      ),
      source_name = "Baseline IgE"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 2375L,
    n_studies = 6L,
    n_observations = 15242L,
    n_pediatric = 887L,
    n_adolescent_adult = 1488L,
    age_range = "5-76 years (children 5-12 years in studies 010 and IA05; adolescents and adults 12-76 years in 008, 009, 011; healthy adults 18-64 years in 2204)",
    weight_range = "19-150 kg (children mean 34-39 kg; adolescents/adults mean 71-80 kg)",
    weight_median = "Reference 70 kg (Table 6 footnote)",
    sex_female_pct = NA_real_,
    disease_state = "Moderate-to-severe or severe allergic (IgE-mediated) asthma (children 6 to under 12 years, adolescents and adults); healthy atopic adults (single-dose bioequivalence study 2204)",
    dose_range = "SC 75-375 mg every 2 or 4 weeks per the pediatric (Table 4) or adult/adolescent (Table 5) dosing table indexed on body weight and baseline IgE; single SC dose in study 2204",
    regions = "Multinational",
    baseline_ige_range = "46-3327 ng/mL by study (Table 2); reference 365 ng/mL",
    notes = paste(
      "Pooled pediatric studies IA05 (pivotal, 554 used: 373 active, 181",
      "placebo) and 010 (333 used), adolescent/adult studies 008 (525), 009",
      "(537) and 011 (274), and single-dose bioequivalence study 2204 (152",
      "healthy atopic adults); 15242 samples of total omalizumab, total IgE and",
      "free IgE. Review Tables 1 and 2 (pp. 5-6). Placebo-arm subjects",
      "contribute IgE data; study 010 placebo subjects received drug in part II."
    )
  )

  ini({
    # Structural parameters (Table 6, review p. 12). Apparent values (divided by
    # SC bioavailability F); time in days. Reference 70 kg and 365 ng/mL
    # baseline IgE (Table 6 footnotes * and **).
    lka <- log(0.632); label("SC absorption rate constant (1/day)") # Table 6 'ka [d-1]' 0.632 +/- 0.151
    lcl <- log(0.196); label("Apparent clearance of free omalizumab at 70 kg (L/day)") # Table 6 'CLX/F' 0.196 +/- 0.00284
    lcl_ige <- log(2.68); label("Apparent clearance of free IgE at 70 kg and 365 ng/mL baseline IgE (L/day)") # Table 6 'CLE/F' 2.68 +/- 0.387
    lcl_complex <- log(0.613); label("Apparent clearance of the omalizumab-IgE complex at 70 kg (L/day)") # Table 6 'CLC/F' 0.613 +/- 0.0857
    lvc <- log(8.07); label("Apparent volume of free omalizumab and free IgE (VX/F = VE/F) at 70 kg (L)") # Table 6 'VX/F & VE/F' 8.07 +/- 0.192
    lvc_complex <- log(2.13); label("Apparent volume of the omalizumab-IgE complex at 70 kg (L)") # Table 6 'VC/F' 2.13 +/- 0.42
    lkprod_ige <- log(857 / 190); label("Apparent IgE production rate at 70 kg and 365 ng/mL baseline IgE; 857 ug/day over MW 190 kDa (nmol/day)") # Table 6 'RE/F' 857 +/- 122 ug/day; MW_IgE 190 kDa from Hayashi 2007
    lkd_omalizumab_ige_ref <- log(1.84); label("Dissociation constant at equal total omalizumab and total IgE, 365 ng/mL baseline IgE (nmol/L)") # Table 6 'Kd [nM]' 1.84 +/- 0.0707
    pow_kd_omalizumab_ige_ratio <- 0.0921; label("Exponent of the total-omalizumab to total-IgE molar ratio on Kd (unitless)") # Table 6 'alpha' 0.0921 +/- 0.00814

    # Covariate exponents (Table 6 'Covariates (allometric exponents)').
    cov_wt_cl <- 0.851; label("Power exponent of body weight on CLX/F (unitless)") # Table 6 'Bodyweight on CLX/F' 0.851 +/- 0.0243
    cov_wt_cl_ige <- 1.51; label("Power exponent of body weight on CLE/F (unitless)") # Table 6 'Bodyweight on CLE/F' 1.51 +/- 0.29
    cov_wt_cl_complex <- 1.53; label("Power exponent of body weight on CLC/F (unitless)") # Table 6 'Bodyweight on CLC/F' 1.53 +/- 0.289
    cov_wt_vc <- 1.04; label("Power exponent of body weight on VX/F = VE/F (unitless)") # Table 6 'Bodyweight on VX/F' 1.04 +/- 0.0404
    cov_wt_vc_complex <- 1.25; label("Power exponent of body weight on VC/F (unitless)") # Table 6 'Bodyweight on VC/F' 1.25 +/- 0.223
    cov_wt_kprod_ige <- 1.59; label("Power exponent of body weight on RE/F (unitless)") # Table 6 'Bodyweight on RE/F' 1.59 +/- 0.296
    cov_immunoglobulin_e_cl_ige <- 0.345; label("Power exponent of baseline IgE on CLE/F (unitless)") # Table 6 'Baseline IgE on CLE/F' 0.345 +/- 0.0137
    cov_immunoglobulin_e_kprod_ige <- 0.637; label("Power exponent of baseline IgE on RE/F (unitless)") # Table 6 'Baseline IgE on RE/F' 0.637 +/- 0.0146
    cov_immunoglobulin_e_kd_omalizumab_ige_ref <- 0.122; label("Power exponent of baseline IgE on Kd (unitless)") # Table 6 'Baseline IgE on Kd' 0.122 +/- 0.0108

    # IIV: Table 6 prints the NONMEM omega^2 variances with %CV = 100*sqrt(omega^2).
    etalka ~ 1.14 # Table 6 ka variance 1.14 +/- 0.421 (107%)
    etalcl + etalvc ~ c(
      0.0858,
      0.0448, 0.0383
    ) # Table 6 CLX/F 0.0858 (29%), VX/F 0.0383 (20%), covariance 0.0448 +/- 0.00416
    etalcl_ige ~ 0.0298 # Table 6 CLE/F variance 0.0298 +/- 0.0188 (17%)
    etalcl_complex + etalkprod_ige ~ c(
      0.0295,
      -0.0198, 0.065
    ) # Table 6 CLC/F 0.0295 (17%), RE/F 0.065 (25%), covariance -0.0198 +/- 0.0156
    etalvc_complex ~ 1.54 # Table 6 VC/F variance 1.54 +/- 0.473 (124%)
    etalkd_omalizumab_ige_ref ~ 0.055 # Table 6 Kd variance 0.055 +/- 0.00617 (23%)

    # Residual error: Table 6 prints variances with %CV = 100*sqrt(sigma^2);
    # encoded as log-scale (exponential) error, the form of the parent
    # analysis (Lowe 2009), so each SD is sqrt(variance).
    expSd <- sqrt(0.0601); label("Residual SD on the log scale, total omalizumab (unitless)") # Table 6 omalizumab 0.0601 +/- 0.00422 (25%)
    expSd_IgE_total <- sqrt(0.0822); label("Residual SD on the log scale, total IgE (unitless)") # Table 6 total IgE 0.0822 +/- 0.00459 (29%)
    expSd_IgE_unbound <- sqrt(0.0892); label("Residual SD on the log scale, free IgE (unitless)") # Table 6 free IgE 0.0892 +/- 0.00492 (30%)
  })

  model({
    # Molecular weights in kDa (= ng/nmol). Omalizumab 149 kDa as printed in
    # the review (p. 3); IgE 190 kDa from Hayashi 2007, the structural model
    # the review cites for Figure 2. 1 mg = 1000 / MW nmol.
    MWX <- 149
    MWE <- 190

    # Individual parameters: power covariates on WT (70 kg) and baseline IgE
    # (365 ng/mL), Table 6.
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl
    cl_ige <- exp(lcl_ige + etalcl_ige) * (WT / 70)^cov_wt_cl_ige * (IMMUNOGLOBULIN_E / 365)^cov_immunoglobulin_e_cl_ige
    cl_complex <- exp(lcl_complex + etalcl_complex) * (WT / 70)^cov_wt_cl_complex
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    v_ige <- vc # VX/F = VE/F, one Table 6 row
    vc_complex <- exp(lvc_complex + etalvc_complex) * (WT / 70)^cov_wt_vc_complex
    kprod_ige <- exp(lkprod_ige + etalkprod_ige) * (WT / 70)^cov_wt_kprod_ige * (IMMUNOGLOBULIN_E / 365)^cov_immunoglobulin_e_kprod_ige
    kd_omalizumab_ige_ref <- exp(lkd_omalizumab_ige_ref + etalkd_omalizumab_ige_ref) * (IMMUNOGLOBULIN_E / 365)^cov_immunoglobulin_e_kd_omalizumab_ige_ref

    # Kd = Kd0 * (XT / ET)^alpha (Figure 2). Before the first dose XT = 0 and
    # Kd = 0, which forms no complex because XT = 0. max(., 0) guards the
    # non-integer power against integrator undershoot of central.
    ratio_pos <- max(central / target_total, 0)
    kd <- kd_omalizumab_ige_ref * ratio_pos^pow_kd_omalizumab_ige_ratio

    # Complex amount C from the quasi-equilibrium quadratic (Figure 2):
    # C = [(Kd*VX*VE/VC + XT + ET) - sqrt((Kd*VX*VE/VC + XT + ET)^2 - 4*XT*ET)] / 2
    S <- central + target_total + kd * vc * v_ige / vc_complex
    X_C <- 0.5 * (S - sqrt(S * S - 4 * central * target_total))

    # Free and complex concentrations (nmol/L).
    C_fX <- (central - X_C) / vc
    C_fE <- (target_total - X_C) / v_ige
    C_C <- X_C / vc_complex

    # Figure 2: dS/dt = -ka*S; dXT/dt = ka*S - CLX*X/VX - CLC*C/VC;
    # dET/dt = RE - CLE*E/VE - CLC*C/VC. States in nmol except depot (mg).
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot * (1000 / MWX) - cl * C_fX - cl_complex * C_C
    d/dt(target_total) <- kprod_ige - cl_ige * C_fE - cl_complex * C_C

    # Pretreatment total IgE (no drug): baseline IgE (ng/mL) / MW (kDa) * VE (L).
    target_total(0) <- (IMMUNOGLOBULIN_E / MWE) * v_ige

    # Outputs: total omalizumab in ug/mL, total and free IgE in ng/mL.
    Cc <- (C_fX + C_C) * MWX / 1000
    IgE_total <- (C_fE + C_C) * MWE
    IgE_unbound <- C_fE * MWE

    Cc ~ lnorm(expSd)
    IgE_total ~ lnorm(expSd_IgE_total)
    IgE_unbound ~ lnorm(expSd_IgE_unbound)
  })
}
