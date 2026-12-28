Abdelgawad_2022_pyrazinamide <- function() {
  description <- paste(
    "One-compartment population PK model for oral pyrazinamide on the third",
    "day of standard first-line tuberculosis treatment (rifampicin /",
    "isoniazid / pyrazinamide / ethambutol fixed-dose combination tablets,",
    "weight-banded) in South African adults hospitalized with HIV-associated",
    "tuberculosis and in tuberculosis outpatients with or without HIV",
    "(Abdelgawad 2022). Absorption passes through a chain of 4 compartments",
    "(the dosing compartment plus 3 transit compartments at ktr = 4 / MTT,",
    "mean transit time 0.379 h) and leaves the last one at first-order ka",
    "1.92 1/h; bioavailability is fixed to 1. Apparent clearance (2.61 L/h)",
    "and volume (36.0 L) are allometrically scaled on fat-free mass with",
    "fixed 0.75 / 1 exponents referenced to 43.5 kg. Typical parameters do",
    "not differ between patient groups, but the between-subject variability",
    "of clearance (19.9% in outpatients) is 1.70-fold larger in hospitalized",
    "patients who survived and 3.56-fold larger in those who died within 12",
    "weeks. Between-occasion variability is on bioavailability (10.5%), ka",
    "(75.3%) and MTT (102%); all variabilities are log-scale omega standard",
    "deviations. Residual error is combined proportional (11.4%) plus",
    "additive (2.52 mg/L)."
  )
  reference <- paste(
    "Abdelgawad N, Chirehwa M, Schutz C, Barr D, Ward A, Janssen S,",
    "Burton R, Wilkinson RJ, Shey M, Wiesner L, McIlleron H, Maartens G,",
    "Meintjes G, Denti P. Pharmacokinetics of antitubercular drugs in",
    "patients hospitalized with HIV-associated tuberculosis: a population",
    "modeling analysis. Wellcome Open Res. 2022;7:72 (version 3, published",
    "1 March 2024). doi:10.12688/wellcomeopenres.17660.3.",
    "Parameter estimates from Table 3; structure from the final NONMEM",
    "control stream PZA.mod deposited by the authors at",
    "https://github.com/noha-abdelgawad/PMX-TB-Models",
    "(Project.KDHTB.Hospitalized).",
    "Fat-free mass follows Janmahasatian et al. (2005)",
    "Clin Pharmacokinet 44(10):1051-1065 doi:10.2165/00003088-200544100-00004.",
    sep = " "
  )
  vignette <- "Abdelgawad_2022_antitubercular_hospitalized"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(analyte = "pyrazinamide", units = "mg", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "pyrazinamide", units = "mg", specimen = "administration site", verified = TRUE),
    transit2 = list(analyte = "pyrazinamide", units = "mg", specimen = "administration site", verified = TRUE),
    transit3 = list(analyte = "pyrazinamide", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "pyrazinamide", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    OCC = list(
      description = "Occasion: 1 = doses before the PK day and the predose sample; 2 = the observed PK-day dose and its samples",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Selects the between-occasion etas on bioavailability, ka and MTT.",
        "Methods: 'There were two occasions per patient.'"
      ),
      source_name = "OCC"
    ),
    FFM = list(
      description = "Fat-free mass (Janmahasatian et al. 2005), from body weight, height and sex",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric scaling of CL (exponent 0.75) and V (exponent 1), both",
        "fixed, referenced to 43.5 kg (control stream TVFFM = 43.5). FFM was",
        "preferred over total body weight (dOFV -32.6 versus -28.3)."
      ),
      source_name = "FFM"
    ),
    OUTPATIENT = list(
      description = "1 = tuberculosis outpatient; 0 = hospitalized HIV-associated tuberculosis patient",
      units = "(binary)",
      type = "binary",
      reference_category = 1,
      notes = paste(
        "Outpatients are the reference group for the between-subject",
        "variability of CL. Together with DEATH_WITHIN_12WK this rebuilds the",
        "control stream PATIENT column: OUTPATIENT = as.integer(PATIENT == 0)."
      ),
      source_name = "PATIENT (HOSPITALIZED = 1 - OUTPATIENT)"
    ),
    DEATH_WITHIN_12WK = list(
      description = "1 = hospitalized patient died within 12 weeks of starting tuberculosis treatment; 0 = survived 12 weeks",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Only read for hospitalized patients (OUTPATIENT = 0); set to 0 for",
        "outpatients. DEATH_WITHIN_12WK = as.integer(PATIENT == 2)."
      ),
      source_name = "DIED (PATIENT == 2)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 108,
    n_studies = 1,
    age_range = "19-77 years (median 37)",
    weight_range = "35-88 kg (median 56)",
    ffm_median = "43 kg (IQR 38-49)",
    sex_female_pct = 40,
    race_ethnicity = "Not reported; South African cohort",
    disease_state = paste(
      "Pulmonary or extrapulmonary tuberculosis. 60 adults hospitalized with",
      "HIV-associated tuberculosis at Khayelitsha Hospital (49 survived and",
      "11 died within 12 weeks) and 48 tuberculosis outpatients (29",
      "HIV-positive) from the same catchment area."
    ),
    dose_range = paste(
      "Weight-banded fixed-dose combination tablets (150 / 75 / 400 / 275 mg",
      "rifampicin / isoniazid / pyrazinamide / ethambutol): 2 tablets for",
      "30-37 kg, 3 for 38-54 kg, 4 for 55-70 kg and 5 above 70 kg, once",
      "daily (1200-2000 mg pyrazinamide)."
    ),
    regions = "South Africa (Cape Town)",
    notes = paste(
      "Plasma sampled on the third day of treatment, predose and 1, 2.5, 4,",
      "6 and 8 h post-dose, after an overnight fast; 632 pyrazinamide",
      "concentrations, 0.2% below the LLOQ of 0.203 mg/L. Baseline",
      "characteristics in Table 2."
    )
  )

  ini({
    # Point estimates are Table 3 (95% CI from a 500-sample bootstrap); the
    # deposited control stream PZA.mod carries the same values to more
    # significant figures.
    lcl <- log(2.61)
    label("Apparent clearance CL/F at 43.5 kg fat-free mass (L/h)") # Table 3 pyrazinamide CL = 2.61 L/h (2.48-2.75); control stream $THETA 2.61378 ; 1 CL
    lvc <- log(36.0)
    label("Apparent volume of distribution V/F at 43.5 kg fat-free mass (L)") # Table 3 pyrazinamide V = 36.0 L (34.4-37.9); control stream $THETA 35.9666 ; 2 V
    lka <- log(1.92)
    label("Absorption rate constant ka (1/h)") # Table 3 pyrazinamide ka = 1.92 1/h (1.53-2.59); control stream $THETA 1.91548 ; 4 KA
    lmtt <- log(0.379)
    label("Mean transit time MTT, defined by ktr = 4 / MTT (h)") # Table 3 pyrazinamide MTT = 0.379 h (0.220-0.566); control stream $THETA 0.378744 ; 5 MTT
    lfdepot <- fixed(log(1))
    label("Oral bioavailability F (fraction)") # Table 3 'Bioavailability, F (%)' = 100 fixed; control stream $THETA 1 FIX ; 3 BIO

    cov_ffm_cl <- fixed(0.75)
    label("Allometric exponent of fat-free mass on CL (unitless)") # control stream ALLMCLFFM = (FFM/TVFFM)**0.75
    cov_ffm_vc <- fixed(1)
    label("Allometric exponent of fat-free mass on V (unitless)") # control stream ALLMVFFM = FFM/TVFFM

    # Fold change of the CL eta (control stream BSVCL = ETA(1) * PATETACL),
    # so the SD of log CL is 19.9% x factor (Table 3 footnote f: 33.8% and
    # 70.8%).
    cov_hosp_surv_etalcl <- 1.70
    label("Fold change in the between-subject SD of log CL in hospitalized patients who survived (unitless)") # Table 3 'Fold change in BSVCL for hospitalized survivors' = 1.70 (1.26-2.65); control stream $THETA 1.69826 ; 9 SURVIV_PATETACL
    cov_hosp_death_etalcl <- 3.56
    label("Fold change in the between-subject SD of log CL in hospitalized patients who died within 12 weeks (unitless)") # Table 3 'Fold change in BSVCL for hospitalized deaths' = 3.56 (1.64-6.53); control stream $THETA 3.56122 ; 10 DIED_PATETACL

    # Random effects. Table 3 percentages are log-scale omega SDs:
    # sqrt(0.0395359) = 0.199, sqrt(0.011176) = 0.106, sqrt(0.568935) =
    # 0.754, sqrt(1.0298) = 1.015. Between-subject variability on V,
    # bioavailability, ka and MTT is $OMEGA 0 FIX and is omitted.
    etalcl ~ 0.0395359 # Table 3 BSV CL = 19.9% (13.2-25.0) in outpatients; control stream $OMEGA 0.0395359 ; 1 BSV CL

    etaiov_fdepot_1 ~ 0.011176 # Table 3 BOV bioavailability = 10.5% (4.13-15.1); control stream $OMEGA BLOCK(1) 0.011176 ; 6,7 BOVBIO
    etaiov_fdepot_2 ~ fix(0.011176) # control stream $OMEGA BLOCK(1) SAME
    etaiov_ka_1 ~ 0.568935 # Table 3 BOV ka = 75.3% (40.3-95.3); control stream $OMEGA BLOCK(1) 0.568935 ; 8,9 BOVKA
    etaiov_ka_2 ~ fix(0.568935) # control stream $OMEGA BLOCK(1) SAME
    etaiov_mtt_1 ~ 1.0298 # Table 3 BOV MTT = 102% (61.9-145); control stream $OMEGA BLOCK(1) 1.0298 ; 10,11 BOVMTT
    etaiov_mtt_2 ~ fix(1.0298) # control stream $OMEGA BLOCK(1) SAME

    propSd <- 0.114
    label("Proportional residual error (fraction)") # Table 3 pyrazinamide proportional error = 11.4% (7.59-13.9); control stream $THETA 0.113882 ; 6 PROP
    # The control stream codes ADD = 0.2*LLOQ + THETA(7) with LLOQ = 0.203
    # mg/L, and its comment notes that the reported THETA is the part above
    # 20% of the LLOQ. Table 3 reports THETA(7), so the additive SD is
    # 0.2 * 0.203 + 2.48 = 2.52 mg/L.
    addSd <- 2.5206
    label("Additive residual error (mg/L)") # Table 3 pyrazinamide additive error = 2.48 mg/L (1.47-3.44) = THETA(7); control stream $THETA 2.4809 ; 7 ADD, ADD = 0.2*LLOQ + THETA(7)
  })
  model({
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    iov_fdepot <- oc1 * etaiov_fdepot_1 + oc2 * etaiov_fdepot_2
    iov_ka <- oc1 * etaiov_ka_1 + oc2 * etaiov_ka_2
    iov_mtt <- oc1 * etaiov_mtt_1 + oc2 * etaiov_mtt_2

    # Patient-group scale on the CL eta (control stream PATETACL: 1 for
    # outpatients, THETA(9) for hospitalized survivors, THETA(10) for
    # hospitalized deaths).
    hosp_surv <- (1 - OUTPATIENT) * (1 - DEATH_WITHIN_12WK)
    hosp_death <- (1 - OUTPATIENT) * DEATH_WITHIN_12WK
    patetacl <- OUTPATIENT + hosp_surv * cov_hosp_surv_etalcl + hosp_death * cov_hosp_death_etalcl

    allm_cl <- (FFM / 43.5)^cov_ffm_cl
    allm_v <- (FFM / 43.5)^cov_ffm_vc

    cl <- exp(lcl + etalcl * patetacl) * allm_cl
    vc <- exp(lvc) * allm_v
    ka <- exp(lka + iov_ka)
    mtt <- exp(lmtt + iov_mtt)
    fdepot <- exp(lfdepot + iov_fdepot)

    # Control stream KTR = (NN+1)/MTT with NN = 3 FIX: 3 transfers at ktr,
    # then the 4th compartment (the control stream's ABS) empties into
    # central at ka. Table 3 reports the chain as '4 fixed'.
    ktr <- (3 + 1) / mtt
    kel <- cl / vc

    d/dt(depot) <- -ktr * depot
    d/dt(transit1) <- ktr * depot - ktr * transit1
    d/dt(transit2) <- ktr * transit1 - ktr * transit2
    d/dt(transit3) <- ktr * transit2 - ka * transit3
    d/dt(central) <- ka * transit3 - kel * central

    f(depot) <- fdepot

    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd) + combined2()
  })
}
