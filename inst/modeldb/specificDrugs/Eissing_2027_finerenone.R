Eissing_2027_finerenone <- function() {
  description <- paste(
    "Two-compartment population PK model with a 4-transit-compartment delayed",
    "first-order absorption for finerenone in adults with heart failure and",
    "mildly reduced or preserved ejection fraction (HFmrEF/HFpEF; FINEARTS-HF",
    "final population PK model, Eissing 2027). Apparent clearance 23.3 L/h and",
    "apparent central volume 96.4 L; terminal half-life 2-3 h. Covariates:",
    "body weight on Vc/F and on CL/F, eGFR-EPI on CL/F (and inversely on",
    "relative bioavailability), alanine aminotransferase on CL/F, total",
    "bilirubin on CL/F, NYHA class III/IV on Vc/F, and American Indian or",
    "Alaska Native race on CL/F. Proportional residual error."
  )
  reference <- paste(
    "Eissing T, Mc Causland FR, Vaduganathan M, Goulooze SC, Marostica E,",
    "Berkhout J, van den Berg P, Snelder N, Claggett BL, McMurray JJV,",
    "Solomon SD, Garmann D, Lippert J, Brinker M. Dose-Exposure-Response",
    "Analysis of Finerenone on Serum Potassium and Cardiovascular Outcomes",
    "Among Patients With Heart Failure: Insights From FINEARTS-HF. Diabetes",
    "Obes Metab. 2027. doi:10.1111/dom.71493.",
    "Parameter values are Supplementary Table S1 (final population PK model)",
    "and the FINEARTS-HF popPK NONMEM control stream in the Supporting",
    "Information.",
    sep = " "
  )
  vignette <- "Eissing_2027_finerenone"
  units <- list(time = "h", dosing = "mg", concentration = "ug/L")

  compartmentData <- list(
    depot = list(analyte = "finerenone", units = "mg", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "finerenone", units = "mg", specimen = "administration site", verified = TRUE),
    transit2 = list(analyte = "finerenone", units = "mg", specimen = "administration site", verified = TRUE),
    transit3 = list(analyte = "finerenone", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "finerenone", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "finerenone", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power scaling on Vc/F (exponent 0.745) and on CL/F and inversely F1 (exponent 0.175), both referenced to 80.5 kg (FINEARTS-HF median; NONMEM code WGHT0).",
      source_name = "WGHT0"
    ),
    CRCL = list(
      description = "CKD-EPI estimated glomerular filtration rate (eGFR-EPI)",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying in the fit; power scaling on CL/F and inversely F1 (exponent 0.150) referenced to 61.7 mL/min/1.73 m^2 (FINEARTS-HF median; NONMEM code EGFREPI). A record with missing eGFR takes the covariate factor 1.",
      source_name = "EGFREPI"
    ),
    ALT = list(
      description = "Serum alanine aminotransferase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Power scaling on CL/F only (exponent -0.0254) referenced to 17 U/L (FINEARTS-HF median; NONMEM code ALT0). Does not enter F1.",
      source_name = "ALT0"
    ),
    TBILI = list(
      description = "Serum total bilirubin",
      units = "mg/dL",
      type = "continuous",
      reference_category = NULL,
      notes = "Power scaling on CL/F only (exponent -0.0479) referenced to 0.5 mg/dL (FINEARTS-HF median; NONMEM code BILI0). Does not enter F1.",
      source_name = "BILI0"
    ),
    DIS_CHF_NYHA3 = list(
      description = "NYHA class III or IV heart-failure indicator (classes III and IV lumped)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (NYHA class II or missing)",
      notes = "1 = NYHA class III or IV. The source lumps classes III and IV into a single indicator (NONMEM code SNYHA1 = 1 when NYHA = 3 or 4). Multiplies Vc/F by 1.06.",
      source_name = "(NYHA %in% c(3, 4))"
    ),
    RACE_AMIND = list(
      description = "American Indian or Alaska Native race indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (any other race)",
      notes = "1 = American Indian or Alaska Native (NONMEM code RACEASIA = 4). Multiplies CL/F by 0.857 (and F1 inversely).",
      source_name = "(RACEASIA == 4)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 6001L,
    n_studies = 1L,
    n_observations = 6658L,
    age_range = "40 years or older (eligibility); FINEARTS-HF",
    weight_range = "5th-95th percentile 53.9-117.5 kg (body-weight reference subgroup, Figure 1D)",
    sex_female_pct = NA_real_,
    race_ethnicity = NA_character_,
    disease_state = "Symptomatic heart failure with mildly reduced or preserved ejection fraction (HFmrEF/HFpEF; left ventricular ejection fraction >= 40%), structural heart disease and elevated natriuretic peptides. Mean eGFR 62 +/- 20 mL/min/1.73 m^2; eligibility required eGFR >= 25 mL/min/1.73 m^2 and serum potassium <= 5.0 mmol/L.",
    dose_range = "Oral finerenone once daily, eGFR-guided start/target: 10 mg start (target 20 mg) if screening eGFR 25 to <= 60 mL/min/1.73 m^2, 20 mg start (target 40 mg) if eGFR > 60; up/down titration from Month 1 by serum potassium and eGFR. Mean prescribed dose 26 +/- 11 mg/day.",
    regions = "Global multinational phase 3 trial (FINEARTS-HF).",
    notes = "6001 participants were randomized 1:1 to finerenone or placebo; 3168 had screening eGFR > 60 mL/min/1.73 m^2 (started 20 mg) and 2833 had eGFR <= 60 (started 10 mg). The population PK model used 6658 finerenone plasma concentration measurements (sparse sampling in all participating patients). This model file extracts the final population PK model; the serum-potassium and NT-proBNP PK/PD models (Eissing_2027_finerenone_potassium, Eissing_2027_finerenone_ntprobnp) use individual post hoc CL/F and F1 from this PK fit as fixed inputs."
  )

  ini({
    # Reference participant (FINEARTS-HF medians; NONMEM code header):
    #   WGHT0 = 80.5 kg, EGFREPI = 61.7 mL/min/1.73 m^2, ALT0 = 17 U/L,
    #   BILI0 = 0.5 mg/dL.
    # Final estimates: Supplementary Table S1 / FINEARTS-HF popPK $THETA.

    lka <- log(30.8); label("Transit-compartment absorption / chain rate constant Ka (1/h)") # Table S1 'Ka (1/h)' = 30.8; $THETA TH2 = 30.7767 (K14 = K45 = K56 = K62, four sequential steps)
    lcl <- log(23.3); label("Apparent clearance CL/F, reference participant (L/h)") # Table S1 'CL/F (L/h)' = 23.3; $THETA TH3 = 23.3351
    lvc <- log(96.4); label("Apparent central volume Vc/F, reference participant (L)") # Table S1 'Vc/F (L)' = 96.4; $THETA TH4 = 96.4087
    lq <- log(0.283); label("Apparent inter-compartmental clearance Q/F (L/h)") # Table S1 'Q/F (L/h)' = 0.283; $THETA TH5 = 0.283026

    ltlag <- fixed(log(0.150)); label("Absorption lag time (h)") # Table S1 'Absorption lagtime (h)' = 0.150; $THETA TH7 = 0.149916
    lfdepot <- fixed(log(1)); label("Relative bioavailability anchor (fraction)") # Table S1 'Relative bioavailability (fixed)' = 1.00; $THETA TH8 FIX. Vp/F:Vc/F ratio fixed to 1 ($THETA TH6 FIX); encoded as vp <- vc inline.

    cov_wt_vc <- 0.745; label("Power exponent of body weight on Vc/F (unitless)") # Table S1 'effect of WGHT0 on V/F' = 0.745; $THETA TH9
    cov_crcl_cl <- 0.150; label("Power exponent of eGFR-EPI on CL/F and inverse on F1 (unitless)") # Table S1 'Effect of EGFREPI on CL/F and F1' = 0.150; $THETA TH10
    cov_alt_cl <- -0.0254; label("Power exponent of alanine aminotransferase on CL/F only (unitless)") # Table S1 'Effect of ALT0 on CL/F and F1' = -0.0254; $THETA TH11 (code CV3 multiplies CL only; F1 divides by the eGFR/WT/race factors, not ALT/BILI)
    cov_bili_cl <- -0.0479; label("Power exponent of total bilirubin on CL/F only (unitless)") # Table S1 'Effect of BILI0 on CL/F and F1' = -0.0479; $THETA TH12
    cov_wt_cl <- 0.175; label("Power exponent of body weight on CL/F and inverse on F1 (unitless)") # Table S1 'Effect of WGHT0 on CL/F and F1' = 0.175; $THETA TH15
    cov_nyha_vc <- 1.06; label("Multiplicative factor on Vc/F for NYHA class III/IV (unitless)") # Table S1 'Effect of NYHA (CLASS III or IV) on V/F' = 1.06; $THETA TH13 (code ENYHA = TH13^SNYHA1)
    cov_amind_cl <- 0.857; label("Multiplicative factor on CL/F for American Indian or Alaska Native (unitless)") # Table S1 'Effect of race ... American indian and Alaska native' = 0.857; $THETA TH14 (code ERACEASIA1 = TH14^SRACEASIA11)

    # IIV: separate diagonal omegas on CL/F and on Vc/F (Vp/F shares the Vc/F
    # eta via vp <- vc). $OMEGA is NOT a block in this model.
    etalcl ~ 0.134; label("IIV variance on log CL/F") # Table S1 'CL/F' variability = 0.134 (CV 37.9%); $OMEGA OM1
    etalvc ~ 0.0998; label("IIV variance on log Vc/F (and Vp/F)") # Table S1 'Vc/F and Vp/F' variability = 0.0998 (CV 32.4%); $OMEGA OM2

    # Residual: NONMEM W = SQRT(THETA(1)) * IPRED with $SIGMA 1 FIX, i.e.
    # proportional with SD = sqrt(0.312).
    propSd <- sqrt(0.312); label("Proportional residual error (fraction)") # Table S1 'residual error' = 0.312 (stDev 0.559); $THETA TH1 = 0.312244
  })
  model({
    ref_wt <- 80.5
    ref_crcl <- 61.7
    ref_alt <- 17
    ref_bili <- 0.5

    # eGFR is time-varying; a record with a non-positive eGFR takes factor 1
    # (NONMEM code: CV2 = 1 unless EGFREPI >= 0).
    cov_crcl <- (CRCL / ref_crcl)^cov_crcl_cl
    if (CRCL <= 0) cov_crcl <- 1

    # Factor shared by CL/F (multiplies) and F1 (divides): eGFR, body weight,
    # and American Indian/Alaska Native race.
    covfac_cl_f <- cov_crcl *
      (WT / ref_wt)^cov_wt_cl *
      cov_amind_cl^RACE_AMIND

    # Factor on CL/F only (does not enter F1): ALT and total bilirubin.
    covfac_cl_only <- (ALT / ref_alt)^cov_alt_cl *
      (TBILI / ref_bili)^cov_bili_cl

    cl <- exp(lcl + etalcl) * covfac_cl_f * covfac_cl_only
    vc <- exp(lvc + etalvc) * (WT / ref_wt)^cov_wt_vc * cov_nyha_vc^DIS_CHF_NYHA3
    vp <- vc # $THETA TH6 = 1 FIX: V3 = TH6 * V2
    q <- exp(lq)
    ka <- exp(lka)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Four sequential transit steps share rate Ka (code K14 = K45 = K56 = K62):
    #   depot -> transit1 -> transit2 -> transit3 -> central.
    d/dt(depot) <- -ka * depot
    d/dt(transit1) <- ka * depot - ka * transit1
    d/dt(transit2) <- ka * transit1 - ka * transit2
    d/dt(transit3) <- ka * transit2 - ka * transit3
    d/dt(central) <- ka * transit3 - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- exp(lfdepot) / covfac_cl_f
    alag(depot) <- exp(ltlag)

    # central in mg, vc in L -> mg/L; x 1000 -> ug/L (= ng/mL).
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
