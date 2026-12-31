Rockwood_2016_isoniazid <- function() {
  description <- paste(
    "Two-compartment population PK model for oral isoniazid at steady state",
    "in South African adult outpatients with pulmonary tuberculosis, 65%",
    "HIV-1 coinfected (Rockwood 2016). Absorption through a Savic transit",
    "chain (mean transit time 0.32 h, 2.04 compartments) and first-order",
    "absorption, first-order elimination. Clearances and volumes are",
    "allometrically scaled by fat-free mass (exponents 0.75 and 1, reference",
    "45 kg). CL/F is 23% lower in HIV-1-infected patients. Between-subject",
    "variability on CL/F; between-occasion variability on bioavailability,",
    "mean transit time and ka across two occasions (the predose sample and",
    "the observed-dose profile). Residual error is additive plus",
    "proportional."
  )
  reference <- paste(
    "Rockwood N, Meintjes G, Chirehwa M, Wiesner L, McIlleron H,",
    "Wilkinson RJ, Denti P. HIV-1 Coinfection Does Not",
    "Reduce Exposure to Rifampin, Isoniazid, and Pyrazinamide in South",
    "African Tuberculosis Outpatients. Antimicrob Agents Chemother.",
    "2016;60(10):6050-6059. doi:10.1128/AAC.00480-16.",
    "Parameter estimates from Table 3. Fat-free mass follows Janmahasatian",
    "et al. (2005) Clin Pharmacokinet 44(10):1051-1065",
    "doi:10.2165/00003088-200544100-00004.",
    sep = " "
  )
  vignette <- "Rockwood_2016_tuberculosis"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(
      analyte = "isoniazid",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "isoniazid",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "isoniazid",
      units = "mg",
      specimen = "tissue",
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
        "Allometric scaling of CL/F and Q/F (exponent 0.75) and of both",
        "volumes (exponent 1) 'as suggested by Anderson and Holford',",
        "normalised to the cohort median FFM of 45 kg (Table 3 footnote b;",
        "Table 1). FFM =",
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
        "Table 3 reports CL/F 26.0 L/h for HIV-1-uninfected and 20.02 L/h for",
        "HIV-1-infected patients, the '23% decrease' of the Results. 65 of",
        "100 patients were HIV-1 infected; HIV status was retained in",
        "preference to the collinear ART status. No antiretroviral-regimen",
        "effect was retained for isoniazid."
      ),
      source_name = "HIV-1 serostatus"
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
      notes = "Input to FFM and to the WHO weight-band dose (3, 4 or 5 fixed-dose-combination tablets at 38-55, >55-70 and >70 kg). Allometric scaling by total body weight fitted worse than by FFM (FFM improved the OFV by 34 points)."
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
      "3, 4 or 5 tablets at 38-55, >55-70 and >70 kg; isoniazid median 5",
      "(range 3.5-6) mg/kg."
    ),
    regions = "South Africa (Khayelitsha, Cape Town)",
    notes = paste(
      "Intensive sampling after 7 to 8 weeks of daily treatment, fasted:",
      "predose and 1, 2, 3, 4, 6 and 8 h. BLQ data (LLOQ 0.0977 mg/L)",
      "handled with M3. Fit in Monolix 4.3.3 (SAEM). Demographics in Table 1.",
      "A NAT2 mixture model on CL/F improved the fit during development but",
      "could not be combined with between-occasion variability in Monolix",
      "4.3.3, so the final model has no acetylator mixture."
    )
  )

  ini({
    # Table 3. Clearances and volumes are typical values at FFM 45 kg.
    lmtt <- log(0.32)
    label("Mean transit time of the absorption chain (h)") # Table 3 'Mean transit time (h)' = 0.32
    lntr <- log(2.04)
    label("Number of absorption transit compartments (unitless)") # Table 3 'No. of absorption transit compartments' = 2.04
    lka <- log(1.20)
    label("Absorption rate constant ka (1/h)") # Table 3 'Absorption constant (h-1)' = 1.20
    lcl <- log(26.0)
    label("CL/F in HIV-1-uninfected patients at FFM 45 kg (L/h)") # Table 3 CL/F 'HIV-1-uninfected patients' = 26.0
    lvc <- log(31.9)
    label("Central V/F at FFM 45 kg (L)") # Table 3 'Vol of distribution of central compartment (liters)' = 31.9
    lq <- log(12.6)
    label("Intercompartmental clearance Q/F at FFM 45 kg (L/h)") # Table 3 'Intercompartmental CL/F (liters/h)' = 12.6
    lvp <- log(21.4)
    label("Peripheral V/F at FFM 45 kg (L)") # Table 3 'Vol of distribution of peripheral compartment (liters)' = 21.4
    lfdepot <- fixed(log(1))
    label("Oral bioavailability F, the reference (fraction)") # Table 3 'Bioavailability (F)' = 1 (fixed)

    # Allometric exponents (Methods: 'as suggested by Anderson and Holford').
    cov_ffm_cl <- fixed(0.75)
    label("Allometric exponent of FFM on CL/F and Q/F (unitless)") # Anderson and Holford, Methods ref. 29
    cov_ffm_vc <- fixed(1)
    label("Allometric exponent of FFM on both volumes (unitless)") # Anderson and Holford, Methods ref. 29

    # Fractional change reproducing the Table 3 typical CL/F values:
    # 20.02 / 26.0 - 1 = -0.23.
    cov_hiv_pos_cl <- -0.23
    label("Fractional change in CL/F in HIV-1-infected patients (unitless)") # Table 3 CL/F 20.02 vs 26.0 L/h ('23% decrease')

    # Monolix reports omega, the SD of the log-normal eta; Table 3 prints it
    # x 100 as 'approximate % CV' with CIs symmetric on that scale.
    etalcl ~ 0.300304 # Table 3 IIV CL/F 54.8 (46.9-62.6); 0.548^2

    # Between-occasion variability, two occasions sharing one variance.
    etaiov_fdepot_1 ~ 0.104329 # Table 3 IOV F 32.3 (27.2-37.4); 0.323^2
    etaiov_fdepot_2 ~ fixed(0.104329)
    etaiov_mtt_1 ~ 0.859329 # Table 3 IOV mean transit time 92.7 (65.3-120); 0.927^2
    etaiov_mtt_2 ~ fixed(0.859329)
    etaiov_ka_1 ~ 0.031329 # Table 3 IOV ka 17.7 (11.8-23.6); 0.177^2
    etaiov_ka_2 ~ fixed(0.031329)

    addSd <- 0.0146
    label("Additive residual error (mg/L)") # Table 3 'Additive error (mg/liter)' = 0.0146
    propSd <- 0.131
    label("Proportional residual error (fraction)") # Table 3 'Proportional error (%)' = 13.1
  })
  model({
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    iov_fdepot <- oc1 * etaiov_fdepot_1 + oc2 * etaiov_fdepot_2
    iov_mtt <- oc1 * etaiov_mtt_1 + oc2 * etaiov_mtt_2
    iov_ka <- oc1 * etaiov_ka_1 + oc2 * etaiov_ka_2

    mtt <- exp(lmtt + iov_mtt)
    ntr <- exp(lntr)
    ka <- exp(lka + iov_ka)
    fdepot <- exp(lfdepot + iov_fdepot)
    cl <- exp(lcl + etalcl) * (FFM / 45)^cov_ffm_cl * (1 + cov_hiv_pos_cl * HIV_POS)
    q <- exp(lq) * (FFM / 45)^cov_ffm_cl
    vc <- exp(lvc) * (FFM / 45)^cov_ffm_vc
    vp <- exp(lvp) * (FFM / 45)^cov_ffm_vc

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Savic transit chain: rxode2's transit(n, mtt, bio) is the gamma-density
    # input with ktr = (n + 1) / mtt, the Monolix Mtt/Ktr definition. The dose
    # reaches depot only through it, so the bolus itself is switched off.
    d/dt(depot) <- transit(ntr, mtt, fdepot) - ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- 0

    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd) + combined1()
  })
}
