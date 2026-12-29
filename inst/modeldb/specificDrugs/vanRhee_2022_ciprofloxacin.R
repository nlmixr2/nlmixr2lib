vanRhee_2022_ciprofloxacin <- function() {
  description <- paste(
    "Two-compartment population PK model for oral and intravenous",
    "ciprofloxacin in adults with haematological malignancies receiving",
    "500 mg twice-daily oral Gram-negative prophylaxis after high-dose",
    "chemotherapy, fitted jointly with a control group of healthy and",
    "(morbidly) obese volunteers (van Rhee 2022). Oral absorption is a Savic",
    "transit chain (10.9 compartments, mean transit time 0.317 h in the",
    "control group) feeding a first-order absorption compartment",
    "(ka 1.35 1/h); haematological patients have a 2.07-fold longer mean",
    "transit time (0.656 h). Bioavailability (0.603), clearance (33.2 L/h)",
    "and distribution did not differ between the groups and no covariate,",
    "including the mucositis markers (Daily Gut Score, citrulline, albumin),",
    "was retained. Log-normal IIV on clearance, central volume and mean",
    "transit time; proportional residual error."
  )
  reference <- paste(
    "van Rhee KP, de Vroom SL, van Hest RM, van der Linden PD, Tonino SH,",
    "Molendijk E, Mathot RAA, Blijlevens NMA, Knibbe CAJ, Bruggemann RJM,",
    "Geerlings SE (2022). Impact of mucositis on oral bioavailability and",
    "systemic exposure of ciprofloxacin Gram-negative infection prophylaxis",
    "in patients with haematological malignancies. J Antimicrob Chemother",
    "77(11):3069-3076. doi:10.1093/jac/dkac283"
  )
  vignette <- "vanRhee_2022_ciprofloxacin"
  dosing <- c("depot", "central")
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    DIS_HEME_MALIG = list(
      description = "Haematological-malignancy patient indicator (1 = patient with a haematological malignancy after high-dose chemotherapy; 0 = control group)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Selects the haematological-patient typical mean transit time:",
        "MTT = 0.317 h * 2.07^DIS_HEME_MALIG (Table 2 'Relative MTT",
        "Haematological patients' and footnote a, 0.317 * 2.07 = 0.656 h).",
        "The reference group 0 is the control cohort of the earlier",
        "van Rhee 2022 Clin Pharmacokinet study (NTR6058): 8 non-obese",
        "healthy volunteers and 20 (morbidly) obese individuals undergoing",
        "bariatric surgery, none with mucositis (Methods, Data; Table 1).",
        "Group 1 pools Cohorts 1-3 (remission-induction chemotherapy,",
        "autologous SCT, allogeneic HSCT and CAR-T, Table 1). The paper",
        "estimated every parameter relative to the control group (Eq. 2) and",
        "kept a correction factor only for MTT."
      ),
      source_name = "haematological patient vs control group (Eq. 2)"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested on CL, F and volume of distribution; not retained (Results, Pharmacokinetic analysis)."
    ),
    CRCL = list(
      description = "Renal function (CKD-EPI and MDRD eGFR; de-indexed forms were also tested)",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested as covariates; renal function did not significantly improve the fit (Results, Pharmacokinetic analysis)."
    ),
    CITRULLINE = list(
      description = "Plasma citrulline, biomarker of small-intestinal mucositis",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested as a time-varying covariate on MTT, F and CL; not retained (Results, Pharmacokinetic analysis)."
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested as a time-varying mucositis marker; not retained (Results, Pharmacokinetic analysis)."
    ),
    DGS = list(
      description = "Daily Gut Score (clinical gastrointestinal mucositis score, 0-18)",
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested as a time-varying mucositis marker; not retained (Results, Pharmacokinetic analysis)."
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "ciprofloxacin",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "ciprofloxacin",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "ciprofloxacin",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 75L,
    n_studies = 4L,
    age_range = "Haematological patients median 53 (IQR 47-64) years; control group median 40 (IQR 27-52) years",
    age_median = "53 years (haematological patients); 40 years (control group)",
    weight_range = "Haematological patients median 78 (IQR 69-90) kg; control group median 123 (IQR 84-149) kg",
    weight_median = "78 kg (haematological patients); 123 kg (control group)",
    sex_female_pct = 56,
    race_ethnicity = "Not reported",
    disease_state = paste(
      "47 adults with haematological malignancies (acute leukaemia 17,",
      "lymphoma 13, multiple myeloma 9, chronic leukaemia 3, other 5) 0-30",
      "days after the start of high-dose chemotherapy (remission induction 19,",
      "autologous SCT 16, allogeneic HSCT 10, other 2), with mostly mild",
      "gastrointestinal mucositis (Daily Gut Score median 1; citrulline nadir",
      "median 16 umol/L, <= 10 umol/L in 9 patients). Control group: 28",
      "healthy non-obese and (morbidly) obese volunteers without mucositis."
    ),
    dose_range = paste(
      "Haematological patients: ciprofloxacin 500 mg orally twice daily.",
      "Control group: single 500 mg oral (n = 10), single 400 mg IV (n = 10),",
      "or 500 mg oral followed 3 h later by 400 mg IV (n = 8)."
    ),
    regions = "Netherlands (Amsterdam UMC; Radboud university medical center; St Antonius hospital)",
    notes = paste(
      "Cohort 1 prospective observational (NTR7520, n = 41, 157 samples);",
      "Cohorts 2 and 3 from the MATADOR micafungin (NCT02172768, n = 2,",
      "51 samples) and PIRANA posaconazole (NCT02805946, n = 4, 42 samples)",
      "dense-sampling studies; control group AMIGO (NTR6058, n = 28,",
      "391 samples: 213 oral, 178 IV). 250 samples in the haematological",
      "patients, 82 of them within 2 h of the oral dose. Demographics in",
      "Table 1; sampling in Tables S1-S2. Total plasma ciprofloxacin by",
      "LC-MS/MS (validated range 0.020-5.0 mg/L)."
    )
  )

  ini({
    # Final estimates from van Rhee 2022 Table 2 (NONMEM 7.4 FOCE-I, SIR
    # uncertainty). No parameter was fixed. Table 2 has no weight or other
    # covariate scaling: clearance, F and volumes are single typical values
    # for both groups.
    lcl <- log(33.2)
    label("Clearance from the central compartment (L/h)") # Table 2 CL 33.2 L/h (RSE 6.9%)
    lvc <- log(69.0)
    label("Central volume of distribution (L)") # Table 2 Vc 69.0 L (RSE 19.1%)
    lvp <- log(140)
    label("Peripheral volume of distribution (L)") # Table 2 Vp 140 L (RSE 10.6%)
    lq <- log(71.4)
    label("Intercompartmental clearance (L/h)") # Table 2 Q 71.4 L/h (RSE 13.4%)
    lfdepot <- log(0.603)
    label("Oral bioavailability (fraction)") # Table 2 F 0.603 (RSE 8.5%)
    lka <- log(1.35)
    label("First-order rate constant from the absorption compartment to central (1/h)") # Table 2 Ka 1.35 1/h (RSE 14.5%)
    lmtt <- log(0.317)
    label("Mean transit time through the absorption transit chain, control group (h)") # Table 2 MTT Control group 0.317 h (RSE 13.1%)
    lntr <- log(10.9)
    label("Number of absorption transit compartments in the Savic chain (unitless)") # Table 2 NN 10.9 (RSE 40.2%)

    # Haematological-patient correction factor on MTT (Methods Eq. 2,
    # theta_haem = theta_control * theta_correction).
    cov_heme_malig_mtt <- 2.07
    label("Multiplicative factor on mean transit time for haematological patients (unitless)") # Table 2 Relative MTT Haematological patients 2.07 (RSE 14.8%); footnote a 0.317 * 2.07 = 0.656 h

    # IIV. Table 2 reports CV% = sqrt(exp(omega^2) - 1) (footnote b), so
    # omega^2 = log(1 + CV^2).
    etalcl ~ 0.07600 # Table 2 IIV CL 28.1%: log(1 + 0.281^2)
    etalvc ~ 0.56058 # Table 2 IIV Vc 86.7%: log(1 + 0.867^2)
    etalmtt ~ 0.52012 # Table 2 IIV MTT 82.6%: log(1 + 0.826^2)

    # Residual error. Footnote b applies the same sqrt(exp(sigma^2) - 1)
    # conversion to the proportional error, so the SD on the proportional
    # scale is sqrt(log(1 + 0.214^2)) = 0.2116.
    propSd <- 0.2116
    label("Proportional residual error (fraction)") # Table 2 sigma prop 21.4%: sqrt(log(1 + 0.214^2))
  })

  model({
    # Individual parameters
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    vp <- exp(lvp)
    q <- exp(lq)
    ka <- exp(lka)
    fdepot <- exp(lfdepot)
    ntr <- exp(lntr)
    # MTT is 2.07-fold longer in haematological patients (Table 2 footnote a).
    mtt <- exp(lmtt + etalmtt) * cov_heme_malig_mtt^DIS_HEME_MALIG

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Oral dose -> Savic (2007) transit chain A1..An -> absorption
    # compartment 'Abs' (Figure S1) -> central with ka. The earlier
    # van Rhee 2022 Clin Pharmacokinet model that this one was built from
    # cites Savic 2007 for the transit model, i.e. the gamma-density input
    # with ktr = (NN + 1) / MTT, which is rxode2's analytical transit(); F
    # enters as its bioavailability argument. The oral dose is given into
    # `depot`, and f(depot) <- 0 stops it also arriving there as a bolus.
    # IV doses (control group) go into `central` and do not pass F.
    d/dt(depot) <- transit(ntr, mtt, fdepot) - ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- 0

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
