Rockwood_2016_rifampicin <- function() {
  description <- paste(
    "One-compartment population PK model for oral rifampicin at steady state",
    "in South African adult outpatients with pulmonary tuberculosis, 65%",
    "HIV-1 coinfected (Rockwood 2016). First-order absorption after a lag",
    "time and first-order elimination. CL/F and V/F are allometrically",
    "scaled by fat-free mass (exponents 0.75 and 1, reference 45 kg). CL/F",
    "is 21% lower in HIV-1-infected patients and a further 46% lower in",
    "those on double-dose lopinavir/ritonavir. Between-subject variability",
    "on CL/F; between-occasion variability on bioavailability, lag time and",
    "ka across two occasions (the predose sample and the observed-dose",
    "profile). Residual error is additive plus proportional."
  )
  reference <- paste(
    "Rockwood N, Meintjes G, Chirehwa M, Wiesner L, McIlleron H,",
    "Wilkinson RJ, Denti P. HIV-1 Coinfection Does Not",
    "Reduce Exposure to Rifampin, Isoniazid, and Pyrazinamide in South",
    "African Tuberculosis Outpatients. Antimicrob Agents Chemother.",
    "2016;60(10):6050-6059. doi:10.1128/AAC.00480-16.",
    "Parameter estimates from Table 2. Fat-free mass follows Janmahasatian",
    "et al. (2005) Clin Pharmacokinet 44(10):1051-1065",
    "doi:10.2165/00003088-200544100-00004.",
    sep = " "
  )
  vignette <- "Rockwood_2016_tuberculosis"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(
      analyte = "rifampicin",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "rifampicin",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    FFM = list(
      description = "Fat-free mass by the Janmahasatian (2005) formula",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric scaling of CL/F (exponent 0.75) and V/F (exponent 1)",
        "'as suggested by Anderson and Holford', normalised to the cohort",
        "median FFM of 45 kg (Table 2 footnote c; Table 1). FFM =",
        "WHSmax * HT^2 * WT / (WHS50 * HT^2 + WT), HT in m and WT in kg,",
        "with WHSmax = 42.92 and WHS50 = 30.93 for men and 37.99 and 35.98",
        "for women (Methods, Pharmacokinetics). The article prints the",
        "denominator as 'ht2 x WHS50 x wt', which reduces to a constant; the",
        "sum is the cited Janmahasatian form and reproduces the article's own",
        "example (a 1.7-m, 51-kg man has FFM 45 kg). Cohort median (IQR)",
        "45 (38-49) kg."
      ),
      source_name = "FFM"
    ),
    HIV_POS = list(
      description = "1 = HIV-1 coinfected, 0 = HIV-1 uninfected",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (HIV-1 uninfected)",
      notes = paste(
        "Table 2 reports CL/F 25.1 L/h for HIV-1-uninfected and 19.9 L/h for",
        "HIV-1-infected patients not on lopinavir/ritonavir, the '21% decrease'",
        "of the Results. 65 of 100 patients were HIV-1 infected; HIV status was",
        "retained in preference to the collinear ART status."
      ),
      source_name = "HIV-1 serostatus"
    ),
    CONMED_LOPINAVIR = list(
      description = "1 = on lopinavir/ritonavir-based antiretroviral therapy at the PK visit, 0 = not",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no lopinavir/ritonavir)",
      notes = paste(
        "Double-standard-dose lopinavir/ritonavir (800 mg/200 mg twice daily",
        "in all 5 patients) lowered CL/F a further 46% on top of the HIV-1",
        "effect: Table 2 CL/F 10.8 L/h versus 19.9 L/h. Only HIV-1-infected",
        "patients received it, so CONMED_LOPINAVIR = 1 implies HIV_POS = 1."
      ),
      source_name = "LPV/r"
    ),
    OCC = list(
      description = "Pharmacokinetic occasion: 1 = the observed dose and its intensive profile, 2 = the preceding dose (the predose sample)",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "The predose concentration was treated as a separate PK occasion",
        "(Methods, Pharmacokinetics), giving two occasions per patient. The",
        "article does not number them; here OCC = 1 is the observed-dose",
        "occasion and OCC = 2 the earlier dosing that the predose sample",
        "reflects. For a steady-state profile like the article's Simulx",
        "simulations, set OCC = 1 on every record."
      ),
      source_name = "OCC"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Input to FFM and to the WHO weight-band dose (3, 4 or 5 fixed-dose-combination tablets at 38-55, >55-70 and >70 kg). Allometric scaling by total body weight fitted worse than by FFM (FFM improved the OFV by 20 points)."
    ),
    HT = list(
      description = "Body height",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = "Input to FFM only (in metres in the Janmahasatian formula)."
    ),
    SEXF = list(
      description = "1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Selects the sex-specific Janmahasatian FFM constants; tested as a covariate and not retained. 57% male."
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested and not retained. Median (IQR) 33 (29-40) years."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 100L,
    n_studies = 1L,
    age_range = "median 33 years (IQR 29-40)",
    ffm_range = "median 45 kg (IQR 38-49)",
    bmi_range = "median 21.5 kg/m^2 (IQR 20-23) at the PK visit",
    sex_female_pct = 43,
    race_ethnicity = "Xhosa 98%",
    disease_state = paste(
      "Ambulatory adults with GeneXpert-confirmed rifampicin-susceptible",
      "pulmonary tuberculosis; 65% HIV-1 coinfected (median CD4 233",
      "cells/mm^3), 50 of 65 on antiretroviral therapy at the PK visit (45",
      "NNRTI-based, 5 lopinavir/ritonavir-based)."
    ),
    dose_range = paste(
      "Daily fixed-dose combination (rifampicin 150 mg, isoniazid 75 mg,",
      "pyrazinamide 400 mg, ethambutol 275 mg per tablet) by WHO weight band:",
      "3, 4 or 5 tablets at 38-55, >55-70 and >70 kg; rifampicin median 10",
      "(range 7-11.5) mg/kg."
    ),
    regions = "South Africa (Khayelitsha, Cape Town)",
    notes = paste(
      "Intensive sampling after 7 to 8 weeks of daily treatment, fasted:",
      "predose and 1, 2, 3, 4, 6 and 8 h. BLQ data (LLOQ 0.117 mg/L)",
      "handled with M3. Fit in Monolix 4.3.3 (SAEM). Demographics in Table 1."
    )
  )

  ini({
    # Table 2. Clearance and volume are typical values at FFM 45 kg.
    ltlag <- log(0.691)
    label("Absorption lag time (h)") # Table 2 'Absorption lag time (h)' = 0.691
    lka <- log(1.21)
    label("Absorption rate constant ka (1/h)") # Table 2 'Absorption constant (h-1)' = 1.21
    lcl <- log(25.1)
    label("CL/F in HIV-1-uninfected patients at FFM 45 kg (L/h)") # Table 2 CL/F 'HIV-1-uninfected patients' = 25.1
    lvc <- log(56.4)
    label("V/F at FFM 45 kg (L)") # Table 2 'Vol of distribution (liters)' = 56.4
    lfdepot <- fixed(log(1))
    label("Oral bioavailability F, the reference (fraction)") # Table 2 'Bioavailability (F)' = 1 (fixed)

    # Allometric exponents (Methods: 'as suggested by Anderson and Holford').
    cov_ffm_cl <- fixed(0.75)
    label("Allometric exponent of FFM on CL/F (unitless)") # Anderson and Holford, Methods ref. 29
    cov_ffm_vc <- fixed(1)
    label("Allometric exponent of FFM on V/F (unitless)") # Anderson and Holford, Methods ref. 29

    # Covariate effects, expressed as fractional changes that reproduce the
    # three Table 2 typical CL/F values: 19.9 / 25.1 - 1 and 10.8 / 19.9 - 1.
    cov_hiv_pos_cl <- -0.2071713
    label("Fractional change in CL/F in HIV-1-infected patients (unitless)") # Table 2 CL/F 19.9 vs 25.1 L/h ('21% decrease')
    cov_lopinavir_cl <- -0.4572864
    label("Further fractional change in CL/F on lopinavir/ritonavir (unitless)") # Table 2 CL/F 10.8 vs 19.9 L/h ('further 46%')

    # Monolix reports omega, the SD of the log-normal eta; Table 2 prints it
    # x 100 as 'approximate % CV' with CIs symmetric on that scale.
    etalcl ~ 0.117649 # Table 2 IIV CL/F 34.3 (28.8-39.8); 0.343^2

    # Between-occasion variability, two occasions sharing one variance.
    etaiov_fdepot_1 ~ 0.084681 # Table 2 IOV F 29.1 (24.2-34.0); 0.291^2
    etaiov_fdepot_2 ~ fixed(0.084681)
    etaiov_tlag_1 ~ 0.580644 # Table 2 IOV lag time 76.2 (62.0-89.9); 0.762^2
    etaiov_tlag_2 ~ fixed(0.580644)
    etaiov_ka_1 ~ 0.399424 # Table 2 IOV ka 63.2 (49.0-77.5); 0.632^2
    etaiov_ka_2 ~ fixed(0.399424)

    addSd <- 0.196
    label("Additive residual error (mg/L)") # Table 2 'Additive error (mg/liter)' = 0.196
    propSd <- 0.150
    label("Proportional residual error (fraction)") # Table 2 'Proportional error (%)' = 15.0
  })
  model({
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    iov_fdepot <- oc1 * etaiov_fdepot_1 + oc2 * etaiov_fdepot_2
    iov_tlag <- oc1 * etaiov_tlag_1 + oc2 * etaiov_tlag_2
    iov_ka <- oc1 * etaiov_ka_1 + oc2 * etaiov_ka_2

    tlag <- exp(ltlag + iov_tlag)
    ka <- exp(lka + iov_ka)
    fdepot <- exp(lfdepot + iov_fdepot)
    cl <- exp(lcl + etalcl) * (FFM / 45)^cov_ffm_cl *
      (1 + cov_hiv_pos_cl * HIV_POS) * (1 + cov_lopinavir_cl * CONMED_LOPINAVIR)
    vc <- exp(lvc) * (FFM / 45)^cov_ffm_vc

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    alag(depot) <- tlag
    f(depot) <- fdepot

    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd) + combined1()
  })
}
