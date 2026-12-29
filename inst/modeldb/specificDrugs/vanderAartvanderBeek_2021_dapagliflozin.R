vanderAartvanderBeek_2021_dapagliflozin <- function() {
  description <- paste(
    "Two-compartment population PK model for oral dapagliflozin in adults",
    "with non-diabetic chronic kidney disease (van der Aart-van der Beek 2021,",
    "DIAMOND trial): Savic transit-compartment absorption with a continuous",
    "number of transit compartments and the absorption rate set equal to the",
    "transit rate, first-order elimination, allometric body-weight scaling",
    "(reference 70 kg) and a power effect of iohexol-measured GFR on CL/F."
  )
  reference <- paste(
    "van der Aart-van der Beek AB, Koomen JV, Dekkers CCJ, Barbour SJ,",
    "Boulton DW, Gansevoort RT, Greasley PJ, Abdul Gafor AH, Laverman GD,",
    "Li Q, Lim SK, Stevens J, Vervloet MG, Singh S, Cattran DC, Reich HN,",
    "Cherney DZI, Heerspink HJL. Evaluation of the Pharmacokinetics and",
    "Exposure-Response Relationship of Dapagliflozin in Patients without",
    "Diabetes and with Chronic Kidney Disease. Clin Pharmacokinet.",
    "2021;60(4):517-525. doi:10.1007/s40262-020-00956-1."
  )
  vignette <- "vanderAartvanderBeek_2021_dapagliflozin"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Baseline body weight. Allometric scaling normalised to 70 kg with",
        "fixed exponents (Results: 'allometric scaling with fixed power",
        "coefficients'; Methods: 'normalised by 70 kg'). The exponents are",
        "not printed: 0.75 on CL/F is confirmed by the Results AUC values",
        "at 50 and 150 kg (ratio 2.278 = 3^0.75); 0.75 on Q/F and 1 on",
        "V2/F and V3/F are the conventional values and cannot be checked",
        "against the paper."
      ),
      source_name = "body weight"
    ),
    CRCL = list(
      description = "Measured glomerular filtration rate (plasma clearance of non-radioactive iohexol), BSA-normalised",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Tracer-measured GFR (iohexol plasma clearance), not a",
        "creatinine-based estimate; the authors tested eGFR as well and",
        "retained mGFR (dMOFV 8.8). Power effect (CRCL / 50)^0.6 on CL/F.",
        "The paper says the covariate was 'median normalised' without",
        "printing the median; 50 mL/min/1.73 m^2 reproduces the Results",
        "AUC values at 50 kg and 150 kg (mGFR 50) to within 0.1% and is the",
        "normalisation value of Figure 2."
      ),
      source_name = "mGFR"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "dapagliflozin", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "dapagliflozin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "dapagliflozin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 48L,
    n_studies = 1L,
    n_observations = 430L,
    age_mean_sd = "50.8 (13.8) years",
    weight_mean_sd = "81.0 (20.2) kg",
    sex_female_pct = 31.2,
    race_ethnicity = c(Caucasian = 56.3, Asian = 29.2, `Hispanic or Latino` = 4.2, Other = 10.4),
    disease_state = paste(
      "Adults with chronic kidney disease without diabetes: 24-h urinary",
      "protein excretion > 500 and <= 3500 mg/day, eGFR >= 25 mL/min/1.73 m^2,",
      "on a stable ACE inhibitor or angiotensin II receptor blocker."
    ),
    renal_function = "mGFR 53.2 (SD 22.0) and eGFR 57.9 (SD 28.2) mL/min/1.73 m^2; no subject had mGFR <= 20 mL/min/1.73 m^2.",
    dose_range = "Dapagliflozin 10 mg once daily for 6 weeks (cross-over against placebo).",
    regions = "Canada, Malaysia, the Netherlands (author affiliations of the DIAMOND trial sites).",
    notes = paste(
      "DIAMOND trial (NCT03190694), randomised, placebo-controlled,",
      "double-blind cross-over; 53 enrolled, 48 in the PK analysis. Plasma",
      "sampled pre-dose and every 30 min for 4 h after the dose at the end",
      "of the 6-week dapagliflozin period. Demographics from Table 1.",
      "NONMEM 7.3.0, FOCE-I."
    )
  )

  ini({
    # Table 2 'Population pharmacokinetic parameter estimates'; typical
    # values for a 70 kg subject with mGFR 50 mL/min/1.73 m^2.
    lcl <- log(11.7); label("Apparent clearance CL/F (L/h)") # Table 2: CL/F = 11.7 L/h (RSE 4.3%)
    lvc <- log(44.9); label("Apparent central volume V2/F (L)") # Table 2: V2/F = 44.9 L (RSE 6.8%)
    lq <- log(18.0); label("Apparent intercompartmental clearance Q/F (L/h)") # Table 2: Q/F = 18.0 L/h (RSE 8.7%)
    lvp <- log(102.2); label("Apparent peripheral volume V3/F (L)") # Table 2: V3/F = 102.2 L (RSE 8.2%)
    lmtt <- log(0.6); label("Mean transit time MTT (h)") # Table 2: MTT = 0.6 (RSE 9.5%); unit printed as 'h-1', a mean time is in h
    lntr <- log(6.6); label("Number of transit compartments NN, continuous (unitless)") # Table 2: NN = 6.6 (RSE 23.6%)

    # Allometric exponents: fixed (Results 'fixed power coefficients'),
    # values not printed. 0.75 on CL/F is pinned by the Results AUC at 50 kg
    # versus 150 kg; the others are the conventional values.
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of WT/70 on CL/F (unitless)") # Results: fixed allometric scaling; 0.75 back-solved from AUC 1100.3 (50 kg) vs 483.0 (150 kg)
    cov_wt_q <- fixed(0.75); label("Allometric exponent of WT/70 on Q/F (unitless)") # Results: fixed allometric scaling; conventional 0.75 (not printed)
    cov_wt_vc <- fixed(1); label("Allometric exponent of WT/70 on V2/F (unitless)") # Results: fixed allometric scaling; conventional 1 (not printed)
    cov_wt_vp <- fixed(1); label("Allometric exponent of WT/70 on V3/F (unitless)") # Results: fixed allometric scaling; conventional 1 (not printed)

    cov_crcl_cl <- 0.6; label("Power exponent of measured GFR/50 on CL/F (unitless)") # Table 2 covariate effects: mGFR = 0.6 (RSE 9.8%)

    # IIV: Table 2 'IIV (CV%)'; the CV definition is not stated, so the
    # log-normal relation omega^2 = log(1 + CV^2) is used. V3/F has no IIV
    # ('N/E').
    etalcl ~ log(1 + 0.241^2) # Table 2: IIV CL/F = 24.1% CV
    etalvc ~ log(1 + 0.411^2) # Table 2: IIV V2/F = 41.1% CV
    etalq ~ log(1 + 0.392^2) # Table 2: IIV Q/F = 39.2% CV
    etalmtt ~ log(1 + 0.688^2) # Table 2: IIV MTT = 68.8% CV
    etalntr ~ log(1 + 1.421^2) # Table 2: IIV NN = 142.1% CV

    propSd <- 0.125; label("Proportional residual error (fraction)") # Table 2 residual error: proportional = 12.5% (RSE 15.0%)
  })

  model({
    wt_ratio <- WT / 70
    cl <- exp(lcl + etalcl) * wt_ratio^cov_wt_cl * (CRCL / 50)^cov_crcl_cl
    vc <- exp(lvc + etalvc) * wt_ratio^cov_wt_vc
    q <- exp(lq + etalq) * wt_ratio^cov_wt_q
    vp <- exp(lvp) * wt_ratio^cov_wt_vp
    mtt <- exp(lmtt + etalmtt)
    ntr <- exp(lntr + etalntr)

    # The paper estimates MTT and NN only, with no separate absorption rate,
    # so the absorption compartment empties at the transit rate constant;
    # rxode2's transit() uses ktr = (n + 1) / MTT.
    ka <- (ntr + 1) / mtt

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # transit() returns the Savic 2007 closed-form input rate of the most
    # recent dose into depot; f(depot) <- 0 stops the dose also arriving as
    # a bolus.
    d/dt(depot) <- transit(ntr, mtt) - ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    f(depot) <- 0

    # mg / L to ng/mL
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
