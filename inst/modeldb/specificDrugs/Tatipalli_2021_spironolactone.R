Tatipalli_2021_spironolactone <- function() {
  description <- paste(
    "Parent-metabolite population PK model for oral spironolactone",
    "(CaroSpir oral suspension) and its active metabolite canrenone in",
    "healthy adult men (Tatipalli 2021), bridged to children 2 to <17",
    "years by fixed allometric weight scaling (exponent 0.75 on every",
    "clearance, 1 on every volume, reference 70 kg). Spironolactone:",
    "first-order absorption with a lag time into a two-compartment",
    "disposition; the central compartment loses drug by CL x (1 - Fm) to",
    "other routes and by CLM1 x Fm to canrenone formation (Fm fixed at",
    "0.7). Canrenone: two-compartment disposition with first-order",
    "elimination. Apparent (CL/F, V/F) parameters; proportional residual",
    "error on each analyte. Optional what-if multipliers from the paper's",
    "dose-selection simulations (not estimated): a high-fat meal",
    "(bioavailability x2, ka x0.065, Fm x0.6 and, without cirrhosis, the",
    "spironolactone elimination rate constant set to the fed ka) and liver",
    "cirrhosis (spironolactone CL, canrenone formation CL and canrenone CL",
    "reduced by 84.44, 37.76 and 71.55 percent)."
  )
  reference <- paste(
    "Tatipalli M, Siripuram VK, Long T, Shuster D, Bernstein G, Martineau P,",
    "Cook KA, Cristofoletti R, Schmidt S, Vozmediano V (2021).",
    "Model-Informed Optimization of a Pediatric Clinical Pharmacokinetic",
    "Trial of a New Spironolactone Liquid Formulation.",
    "Pharmaceutics 13(6):849. doi:10.3390/pharmaceutics13060849."
  )
  vignette <- "Tatipalli_2021_spironolactone"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives the paper's pediatric bridge (Eq. 1): every clearance is",
        "multiplied by (WT/70)^0.75 and every volume by (WT/70)^1. The adult",
        "fit itself carried no weight effect (the 64.1 +/- 6.4 kg adult cohort",
        "was too narrow to detect one), so WT = 70 reproduces the Table 3",
        "adult typical values exactly. The paper scaled to the CDC",
        "50th-percentile weights of 2-, 6-, 12- and 17-year-old boys and girls."
      ),
      source_name = "WT"
    ),
    FED_HIGHFAT = list(
      description = "High-fat, high-calorie meal at dosing (1 = fed, 0 = fasted)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (fasted; all model-building data were fasted)",
      notes = paste(
        "Not an estimated covariate. Study 084-15 gave a high-fat, high-calorie",
        "meal (about 1000 kcal, 57 percent from fat); the paper derived the fed",
        "changes by a sensitivity analysis against those fed data (Table 5,",
        "Tables S3-S4) and used them only in the what-if simulations. Apply it",
        "to the dose record."
      ),
      source_name = "fed state (Table 5)"
    ),
    DIS_CIRRHOSIS = list(
      description = "Liver cirrhosis (1 = cirrhotic, 0 = not)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no cirrhosis; all model-building subjects were healthy)",
      notes = paste(
        "Not an estimated covariate. The clearance reductions were set from",
        "literature half-lives in adults with cirrhotic ascites (Sungaila 1992)",
        "against healthy volunteers (Gardiner 1989), Table 5 and Table S1. The",
        "compensation status is not stated; Sungaila 1992 studied cirrhotic",
        "patients with ascites."
      ),
      source_name = "cirrhotic (Table 5)"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened graphically against the individual random effects (Figure S9); no trend, not retained."
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = "Screened graphically against the individual random effects (Figure S9); no trend, not retained."
    ),
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      notes = "Screened graphically against the individual random effects (Figure S9); no trend, not retained."
    ),
    BUN = list(
      description = "Serum urea",
      units = "mg/dL",
      type = "continuous",
      notes = "Screened graphically (Figure S9); no trend, not retained. The paper does not state the unit."
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "mg/dL",
      type = "continuous",
      notes = "Screened graphically (Figure S9); no trend, not retained. The paper does not state the unit."
    ),
    SOD = list(
      description = "Serum sodium",
      units = "mmol/L",
      type = "continuous",
      notes = "Screened graphically (Figure S9); no trend, not retained."
    ),
    POT = list(
      description = "Serum potassium",
      units = "mmol/L",
      type = "continuous",
      notes = "Screened graphically (Figure S9); no trend, not retained."
    ),
    TPRO = list(
      description = "Total serum protein",
      units = "g/L",
      type = "continuous",
      notes = "Screened graphically (Figure S9); no trend, not retained. The paper does not state the unit."
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      notes = "Screened graphically (Figure S9); no trend, not retained. The paper does not state the unit."
    )
  )

  compartmentData <- list(
    depot = list(analyte = "spironolactone", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "spironolactone", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "spironolactone", units = "mg", specimen = "plasma", verified = TRUE),
    central_canrenone = list(
      analyte = "canrenone",
      units = "mg (spironolactone dose units; the model applies no molecular-weight conversion, so the apparent canrenone volumes absorb it)",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1_canrenone = list(
      analyte = "canrenone",
      units = "mg (spironolactone dose units; see central_canrenone)",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 92L,
    n_studies = 3L,
    age_range = "19-44 years",
    age_median = "29 years",
    weight_range = "53.1-83.1 kg",
    weight_median = "63.1 kg",
    sex_female_pct = 0,
    race_ethnicity = c(`South Asian (Indian)` = 100),
    disease_state = "Healthy adult volunteers",
    dose_range = "Single oral dose of 25 mg or 100 mg spironolactone oral suspension (CaroSpir), fasted",
    regions = "India",
    notes = paste(
      "Studies 063-15 (pilot, 25 mg, N = 14), 064-15 (pivotal, 100 mg,",
      "N = 56) and 084-15 (food effect, 100 mg, N = 23 analysed; only the",
      "fasted suspension data entered the fit), Tables 1-2. One 063-15",
      "subject was excluded for a protocol deviation. 3159 spironolactone",
      "and 3159 canrenone observations. The Table 2 demographics cover the",
      "94 subjects enrolled. The pediatric bridge targets children 2 to <17",
      "years by allometric scaling only; no pediatric data were fitted."
    )
  )

  ini({
    # Spironolactone (Table 3, final model; apparent CL/F and V/F values)
    ltlag <- log(0.156); label("Absorption lag time ALAG1 (h)") # Table 3 ALAG1 = 0.156
    lka <- log(5.22); label("Absorption rate constant ka (1/h)") # Table 3 ka = 5.22
    lcl <- log(629); label("Spironolactone apparent clearance from the central compartment CL (L/h)") # Table 3 CL = 629
    lvc <- log(517); label("Spironolactone apparent central volume V2 (L)") # Table 3 V2 = 517
    lq <- log(89.9); label("Spironolactone apparent intercompartmental clearance Q (L/h)") # Table 3 Q = 89.9
    lvp <- log(777); label("Spironolactone apparent peripheral volume V3 (L)") # Table 3 V3 = 777
    fm <- fixed(0.7); label("Fraction metabolised to canrenone Fm (unitless)") # Table 3 Fm = 0.7 FIX; Figure 1

    # Canrenone (Table 3)
    lcl_form_canrenone <- log(217); label("Apparent spironolactone-to-canrenone formation clearance CLM1 (L/h)") # Table 3 CLM1 = 217
    lcl_canrenone <- log(17); label("Canrenone apparent clearance from the central compartment CLM (L/h)") # Table 3 CLM = 17
    lvc_canrenone <- log(189); label("Canrenone apparent central volume V4 (L)") # Table 3 V4 = 189
    lq_canrenone <- log(60); label("Canrenone apparent intercompartmental clearance Q1 (L/h)") # Table 3 Q1 = 60
    lvp_canrenone <- log(448); label("Canrenone apparent peripheral volume V5 (L)") # Table 3 V5 = 448

    # Pediatric allometric bridge (Section 2.3, Eq. 1; reference weight 70 kg)
    cov_wt_cl_q <- fixed(0.75); label("Allometric exponent of WT on every clearance, parent and canrenone (unitless)") # Section 2.3: b = 0.75 for elimination and intercompartmental clearance
    cov_wt_vc_vp <- fixed(1); label("Allometric exponent of WT on every volume, parent and canrenone (unitless)") # Section 2.3: b = 1 for volumes of distribution

    # What-if scenario multipliers (Table 5, Tables S1, S3, S4); set by the
    # authors from fed data and literature, not estimated.
    cov_fed_highfat_fdepot <- fixed(1); label("Fractional change in relative bioavailability with a high-fat meal (unitless)") # Table 5 'f' up 100; Table S3 f = 2
    cov_fed_highfat_ka <- fixed(-0.935); label("Fractional change in ka with a high-fat meal (unitless)") # Table 5 'ka' down 93.5; Table S3 ka = 0.065 x 5.22
    cov_fed_highfat_fm <- fixed(-0.4); label("Fractional change in Fm with a high-fat meal (unitless)") # Table S3 Fm = 0.42 (0.6 x 0.7); Section S2.1.2 'from 0.7 to 0.42'
    cov_dis_cirrhosis_cl <- fixed(-0.8444); label("Fractional change in spironolactone CL with cirrhosis (unitless)") # Table 5 'CL' down 84.44; Table S1 629 -> 97.9
    cov_dis_cirrhosis_cl_form_canrenone <- fixed(-0.3776); label("Fractional change in CLM1 with cirrhosis (unitless)") # Table 5 'CLM1' down 37.76; Table S1 217 -> 135
    cov_dis_cirrhosis_cl_canrenone <- fixed(-0.7155); label("Fractional change in canrenone CL with cirrhosis (unitless)") # Table 5 'CLM' down 71.55; Table S1 17 -> 4.8

    # Between-subject variability: Table 3 values are variances (Table S5
    # reports their square roots: CL 40.7, V2 34.4, CL-V2 correlation 0.80).
    etalka ~ 0.9 # Table 3 BSV ka = 0.9
    etalcl + etalvc ~ c(0.166, 0.112, 0.118) # Table 3 BSV CL = 0.166, CL-V2 covariance = 0.112, V2 = 0.118
    etalq ~ 0.08 # Table 3 BSV Q = 0.08
    etalcl_form_canrenone ~ 0.18 # Table 3 BSV CLM1 = 0.18
    etalcl_canrenone ~ 0.08 # Table 3 BSV CLM = 0.08
    etalvc_canrenone ~ 0.03 # Table 3 BSV V4 = 0.03
    etalq_canrenone ~ 0.07 # Table 3 BSV Q1 = 0.07
    etalvp_canrenone ~ 0.09 # Table 3 BSV V5 = 0.09

    # Residual error: Table 3 EPS values are proportional variances
    propSd <- sqrt(0.08); label("Spironolactone proportional residual SD (fraction)") # Table 3 EPS1 = 0.08 (variance); Table S5 29.1
    propSd_canrenone <- sqrt(0.017); label("Canrenone proportional residual SD (fraction)") # Table 3 EPS2 = 0.017 (variance); Table S5 13.3
  })

  model({
    # Allometric bridge (Eq. 1). WT = 70 gives the Table 3 adult values.
    wt_cl <- (WT / 70)^cov_wt_cl_q
    wt_v <- (WT / 70)^cov_wt_vc_vp

    # Typical values with the what-if scenario multipliers (Table 5)
    tvka <- exp(lka) * (1 + cov_fed_highfat_ka * FED_HIGHFAT)
    tvvc <- exp(lvc) * wt_v
    tvcl_fasted <- exp(lcl) * wt_cl * (1 + cov_dis_cirrhosis_cl * DIS_CIRRHOSIS)
    # Fed without cirrhosis: the spironolactone elimination rate constant
    # k = CL/V2 is set to the fed ka (Table 5 'k changed to new ka'; Table S3
    # k = 0.34). Table 5 lists no k change for fed cirrhotic subjects.
    fed_noncirrhotic <- FED_HIGHFAT * (1 - DIS_CIRRHOSIS)
    tvcl <- tvcl_fasted * (1 - fed_noncirrhotic) + tvka * tvvc * fed_noncirrhotic

    ka <- tvka * exp(etalka)
    cl <- tvcl * exp(etalcl)
    vc <- tvvc * exp(etalvc)
    q <- exp(lq + etalq) * wt_cl
    vp <- exp(lvp) * wt_v
    fmeff <- fm * (1 + cov_fed_highfat_fm * FED_HIGHFAT)

    cl_form_canrenone <- exp(lcl_form_canrenone + etalcl_form_canrenone) * wt_cl *
      (1 + cov_dis_cirrhosis_cl_form_canrenone * DIS_CIRRHOSIS)
    cl_canrenone <- exp(lcl_canrenone + etalcl_canrenone) * wt_cl *
      (1 + cov_dis_cirrhosis_cl_canrenone * DIS_CIRRHOSIS)
    vc_canrenone <- exp(lvc_canrenone + etalvc_canrenone) * wt_v
    q_canrenone <- exp(lq_canrenone + etalq_canrenone) * wt_cl
    vp_canrenone <- exp(lvp_canrenone + etalvp_canrenone) * wt_v

    # Figure 1: central spironolactone leaves by CL x (1 - Fm) to other
    # routes and by CLM1 x Fm to canrenone.
    kel <- cl * (1 - fmeff) / vc
    kmet <- cl_form_canrenone * fmeff / vc
    k12 <- q / vc
    k21 <- q / vp
    kel_canrenone <- cl_canrenone / vc_canrenone
    k12_canrenone <- q_canrenone / vc_canrenone
    k21_canrenone <- q_canrenone / vp_canrenone

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (kel + kmet + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(central_canrenone) <- kmet * central -
      (kel_canrenone + k12_canrenone) * central_canrenone +
      k21_canrenone * peripheral1_canrenone
    d/dt(peripheral1_canrenone) <- k12_canrenone * central_canrenone -
      k21_canrenone * peripheral1_canrenone

    alag(depot) <- exp(ltlag)
    f(depot) <- 1 + cov_fed_highfat_fdepot * FED_HIGHFAT

    # mg / L x 1000 = ng/mL
    Cc <- 1000 * central / vc
    Cc_canrenone <- 1000 * central_canrenone / vc_canrenone

    Cc ~ prop(propSd)
    Cc_canrenone ~ prop(propSd_canrenone)
  })
}
