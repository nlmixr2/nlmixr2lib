Gueorguieva_2025_donanemab_amyloid <- function() {
  description <- paste(
    "Indirect-response PK/PD model for brain amyloid plaque (florbetapir /",
    "florbetaben PET, Centiloids) in participants with early symptomatic",
    "Alzheimer's disease receiving intravenous donanemab or placebo.",
    "Plaque turns over with a degradation half-life of about 17.2 years",
    "and starts at an individual baseline (Box-Cox transformed IIV);",
    "placebo plaque stays at baseline. Donanemab multiplies the",
    "degradation rate constant by (1 + 90.3) whenever the serum",
    "concentration is at or above a threshold of 15.2 ug/mL. A normally",
    "distributed individual floor (mean 0 CL, SD 23.0 CL) lets each",
    "trajectory decline to its own maximum extent of clearance, including",
    "below 0 CL. Combined additive and proportional residual error. The",
    "serum donanemab driver is the companion population PK model",
    "Gueorguieva_2025_donanemab, held fixed here (the paper used its post",
    "hoc individual PK parameters).",
    sep = " "
  )
  reference <- paste(
    "Gueorguieva I, Chow K, Chua L, Shcherbinin S, Zimmer JA, Evans CD,",
    "Wang H, Nery ESM, Brooks DA, Sims JR. Donanemab exposure-response in",
    "early symptomatic Alzheimer's disease. Alzheimers Dement.",
    "2025;21(7):e70491. doi:10.1002/alz.70491.",
    "PK driver: modellib('Gueorguieva_2025_donanemab') (same paper).",
    "Model structure as described in Shcherbinin S, et al. JAMA Neurol.",
    "2022;79:1015-1024 (eMethods, eFigure S.2). doi:10.1001/jamaneurol.2022.2793.",
    sep = " "
  )
  vignette <- "Gueorguieva_2025_donanemab"

  # Amyloid plaque turnover state in Centiloids (same state name as
  # vanMaanen_2025_amyloid).
  paper_specific_compartments <- c("plaque")
  paper_specific_parameters <- c("rmin_plaque")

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
        "Tested on baseline plaque but not retained (Supplementary Table 3).",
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
        "PK driver only: CL multiplied by (1 + 0.0487 * ln(titer(t)))",
        "(Supplementary Table 1 footnote e). The paper found no further",
        "influence of titer on the plaque response (Results",
        "'Exposure-amyloid plaque reduction analysis').",
        sep = " "
      ),
      source_name = "titer"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = paste(
        "Screened on baseline plaque and plaque-removal half-life together",
        "with baseline tau PET SUVR and body weight. Age and tau on baseline",
        "survived backward deletion on objective function (Supplementary",
        "Table 3) but were not kept, because none reduced the variance of",
        "the parameter by >= 10% (Results; Supplementary Figure 3).",
        sep = " "
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 2023L,
    n_studies = 4L,
    age_range = "54-90 years",
    age_mean = "73.2 years",
    weight_range = "36-126.8 kg",
    weight_mean = "71.9 kg",
    sex_female_pct = 56.5,
    race_ethnicity = c(
      White = 91.1,
      Black = 2.5,
      Asian = 6.1,
      `American Indian or Alaska Native` = 0.2,
      Other = 0.1,
      Unknown = 0.0,
      `Hispanic origin` = 4.0
    ),
    disease_state = "Early symptomatic Alzheimer's disease with elevated brain amyloid",
    dose_range = paste(
      "Placebo (n = 1001) or donanemab IV (n = 1022): phase 1b single and",
      "multiple 10-40 mg/kg doses; 700 mg Q4W for three doses then 1400 mg",
      "Q4W to 72 weeks with blinded switch to placebo when plaque was",
      "< 11 CL on one scan or 11-25 CL on two consecutive scans (weeks 24",
      "and 52)",
      sep = " "
    ),
    regions = "Multinational (per-region breakdown not reported)",
    apoe4_carrier_pct = 70.9,
    notes = paste(
      "Amyloid PET column of Gueorguieva 2025 Table 1: phase 1b n = 46,",
      "TRAILBLAZER-ALZ n = 123, TRAILBLAZER-EXT Part C n = 15,",
      "TRAILBLAZER-ALZ 2 (placebo-controlled portion and safety addendum)",
      "n = 1854. Longitudinal on- and off-treatment plaque data: 256",
      "TRAILBLAZER-ALZ 2 participants with a mean of 8 months off",
      "treatment and 15 TRAILBLAZER-EXT participants with a mean of 22",
      "months off treatment.",
      sep = " "
    )
  )

  ini({
    # Donanemab PK driver -- fixed at the Gueorguieva_2025_donanemab
    # estimates (Supplementary Table 1); the plaque analysis used individual
    # post hoc PK parameters (Methods 'Exposure-response (amyloid plaque) model').
    lcl <- fixed(log(0.0255)); label("Clearance for a 72-kg participant without antidrug antibodies (L/h)") # Supplementary Table 1: CL = 0.0255 L/h
    lvc <- fixed(log(3.36)); label("Central volume of distribution V1 for a 72-kg participant (L)") # Supplementary Table 1: V1 = 3.36 L
    lvp <- fixed(log(4.83)); label("Peripheral volume of distribution V2 for a 72-kg participant (L)") # Supplementary Table 1: V2 = 4.83 L
    lq <- fixed(log(0.0200)); label("Intercompartmental clearance Q for a 72-kg participant (L/h)") # Supplementary Table 1: Q = 0.0200 L/h
    cov_wt_cl_q <- fixed(0.8); label("Allometric exponent on (WT/72) for CL and Q (unitless)") # Supplementary Table 1 footnotes a and d
    cov_wt_vc_vp <- fixed(1); label("Allometric exponent on (WT/72) for V1 and V2 (unitless)") # Supplementary Table 1 footnotes b and c
    cov_ada_titer_cl <- fixed(0.0487); label("Fractional increase in CL per unit natural log of the ADA titer (unitless)") # Supplementary Table 1: 'Effect of titer' = 0.0487

    # Amyloid plaque indirect-response model (Supplementary Table 2)
    lrbase <- log(101); label("Typical baseline amyloid plaque, Centiloid scale (unitless)") # Supplementary Table 2: 'Baseline amyloid plaque (Centiloids)' = 101 (95% CI 99.4, 103)
    boxcox_lrbase <- -0.576; label("Box-Cox shape of the baseline-plaque random effect (unitless)") # Supplementary Table 2: 'Baseline amyloid plaque box-cox transformation shape parameter' = -0.576 (95% CI -0.737, -0.425)
    lkout <- log(log(2) / 151000); label("Plaque degradation rate constant, ln(2) / 151,000 h half-life (1/h)") # Supplementary Table 2: 'Plaque removal half-life (hours)' = 151,000 (95% CI 93,100; 184,000); 17.2 years (Results)
    lemax <- log(90.3); label("Treatment effect: increment in the plaque degradation rate constant above the threshold concentration (unitless)") # Supplementary Table 2: 'Treatment effect' = 90.3 (95% CI 45.0, 112)
    lcthres <- log(15.2); label("Serum donanemab threshold concentration for the treatment effect (ug/mL)") # Supplementary Table 2: 'Threshold concentration associated with treatment effect (ug/mL)' = 15.2 (95% CI 8.54, 18.0)
    rmin_plaque <- fixed(0); label("Typical individual plaque floor, Centiloid scale; the scaler is centred on 0 (unitless)") # Methods: 'normally distributed scaling parameter (scaler) centered around 0 Centiloid'

    # PK IIV, fixed at the Gueorguieva_2025_donanemab estimates; omega^2 =
    # log(1 + CV^2) (Supplementary Table 1 footnote g).
    etalcl ~ fixed(0.060155) # Supplementary Table 1: BPV CL 24.9%
    etalvc ~ fixed(0.034371) # Supplementary Table 1: BPV V1 18.7%
    etalvp ~ fixed(0.632187) # Supplementary Table 1: BPV V2 93.9%

    # Plaque IIV. Log-normal CV% converted with omega^2 = log(1 + CV^2), the
    # convention printed for the PK table. The paper puts the IIV on the
    # half-life; on kout = ln(2) / half-life the same variance applies with
    # the sign of eta reversed, which leaves the distribution unchanged.
    etalrbase ~ 0.099238 # Supplementary Table 2: BPV 'Baseline amyloid plaque' 32.3% -> log(1 + 0.323^2)
    etalkout ~ 0.44245 # Supplementary Table 2: BPV 'Plaque removal half-life' 74.6% -> log(1 + 0.746^2)
    etarmin_plaque ~ 529 # Supplementary Table 2: 'Plaque scaler (SD in Centiloid)' = 23.0 -> 23.0^2

    addSd <- 2.82; label("Additive residual error on amyloid plaque, Centiloid scale (unitless)") # Supplementary Table 2: Additive 2.82 Centiloid (95% CI 2.33, 3.21)
    propSd <- 0.138; label("Proportional residual error on amyloid plaque (fraction)") # Supplementary Table 2: Proportional 13.8% (95% CI 13.1, 14.4)
  })

  model({
    # Donanemab PK driver (Supplementary Table 1 footnotes a-e)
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

    # Individual plaque parameters. Baseline IIV is Box-Cox transformed in
    # the Petersson (2009) form.
    phi_lrbase <- (exp(etalrbase)^boxcox_lrbase - 1) / boxcox_lrbase
    rbase <- exp(lrbase + phi_lrbase)
    kout <- exp(lkout + etalkout)
    emax <- exp(lemax)
    cthres <- exp(lcthres)
    rmin <- rmin_plaque + etarmin_plaque

    # Threshold model: donanemab stimulates plaque degradation only while the
    # serum concentration is at or above the threshold.
    stim <- 0
    if (Cc >= cthres) stim <- emax

    # Indirect response with production kout * (rbase - rmin), so placebo
    # plaque stays at rbase, plaque(0) = rbase, and degradation acts on the
    # plaque above the individual floor rmin (the scaler).
    d/dt(plaque) <- kout * (rbase - rmin) - kout * (1 + stim) * (plaque - rmin)
    plaque(0) <- rbase

    plaque ~ add(addSd) + prop(propSd)
  })
}
