Stott_2024_fluconazole <- function() {
  description <- paste(
    "Four-compartment population PK model for oral fluconazole in adults with",
    "HIV-associated cryptococcal meningitis (Stott 2024, AMBITION-cm Malawi",
    "sub-study): a gut absorption compartment feeding a central compartment",
    "that exchanges with a CSF/CNS compartment and with a peripheral",
    "compartment through asymmetric first-order transfer rate constants, with",
    "first-order elimination from central. Non-parametric (Pmetrics NPAG)",
    "population estimates; no covariate was retained in the final model. New",
    "fit to the Malawi cohort, same structure as the earlier Vietnam/Uganda",
    "model (Stott 2018).",
    sep = " "
  )
  reference <- paste(
    "Stott KE, Mohabir JT, Bowers K, Tenor JL, Toffaletti DL, Unsworth J,",
    "Jimenez-Valverde A, Ahmadu A, Moyo M, Gondwe E, Chimang'anga W,",
    "Chasweka M, Lawrence DS, Jarvis JN, Harrison T, Hope W, Lalloo DG,",
    "Mwandumba HC, Perfect JR, Cuomo CA. Integration of genomic and",
    "pharmacokinetic data to predict clinical outcomes in HIV-associated",
    "cryptococcal meningitis. mBio. 2024;15(10):e01592-24.",
    "doi:10.1128/mbio.01592-24.",
    sep = " "
  )
  vignette <- "Stott_2024_cryptococcal_meningitis"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # Stott 2024 fits fluconazole "according to the same structure as we have
  # previously published using different data sets (27, 28)". The earlier
  # fluconazole paper (Stott 2018, reference 28) screened patient weight, BMI,
  # sex, ethnicity and baseline eGFR and retained none; this new fit to the
  # Malawi cohort likewise retains no covariate (Table 1 lists no covariate
  # term for fluconazole). The cohort demographics that would be screened are
  # documented here but never referenced in model().
  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = paste(
        "Not retained (no covariate in the final fluconazole model, Stott 2024",
        "Table 1). Cohort median 50 kg (IQR 47-56 kg). Weight sets the",
        "companion amphotericin B dose but does not scale any fluconazole",
        "parameter.",
        sep = " "
      ),
      source_name = "weight"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Not retained. Cohort median 36 years (IQR 33-41 years).",
      source_name = "age"
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 = male",
      notes = paste(
        "Not retained. The source reports 37% of the cohort as female, so",
        "SEXF is the natural canonical encoding.",
        sep = " "
      ),
      source_name = "sex"
    ),
    CRCL = list(
      description = "Baseline creatinine clearance (Cockcroft-Gault)",
      units = "mL/min",
      type = "continuous",
      notes = paste(
        "Not retained. Raw Cockcroft-Gault CrCl in mL/min at enrolment, median",
        "105.15 mL/min (IQR 80.63-123.05 mL/min).",
        sep = " "
      ),
      source_name = "creatinine clearance"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "fluconazole", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "fluconazole", units = "mg", specimen = "plasma", verified = TRUE),
    csf = list(analyte = "fluconazole", units = "mg", specimen = "CSF", verified = TRUE),
    peripheral1 = list(analyte = "fluconazole", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 64,
    n_studies = 1,
    age_median = "36 years (IQR 33-41 years)",
    weight_median = "50 kg (IQR 47-56 kg)",
    sex_female_pct = 37,
    disease_state = "HIV-associated cryptococcal meningitis with advanced immunosuppression (median CD4 39 cells/mm^3, IQR 21-83, n = 57)",
    dose_range = paste(
      "Fluconazole 1,200 mg/day orally or by nasogastric tube. In the",
      "single-dose liposomal amphotericin B arm (n = 33) fluconazole 1,200",
      "mg/day was given on days 1-14; in the amphotericin B deoxycholate",
      "control arm (n = 31) fluconazole 1,200 mg/day was given on days 8-14",
      "after 7 days of amphotericin B deoxycholate 1 mg/kg/day. All patients",
      "also received flucytosine 100 mg/kg/day.",
      sep = " "
    ),
    renal_function = "Cockcroft-Gault CrCl at enrolment median 105.15 mL/min (IQR 80.63-123.05 mL/min)",
    regions = "Malawi (Queen Elizabeth Central Hospital, Blantyre)",
    notes = paste(
      "PK sub-study of the Phase III AMBIsome Therapy Induction OptimisatioN",
      "(AMBITION-cm) trial (ISRCTN72509687); 64 patients recruited November",
      "2018 to October 2019, 31 in the amphotericin B deoxycholate control arm",
      "and 33 in the single-high-dose liposomal amphotericin B intervention",
      "arm. The data set included 577 plasma and 207 CSF samples for PK",
      "analysis across all drugs; blood for PK was drawn on days 1 and 7 at 0,",
      "2, 4, 7, 12 and 23 h after drug administration, and CSF on days 1, 7 and",
      "14. Of note, fluconazole was detectable at baseline in the plasma of 37",
      "of 64 patients (58%), attributed to fluconazole taken for primary",
      "prophylaxis or at diagnosis before trial enrolment. For fluconazole a",
      "new population PK model was fit to this Malawi data set using the same",
      "four-compartment structure as the earlier Vietnam/Uganda model (Stott",
      "2018), with the non-parametric adaptive grid algorithm of Pmetrics",
      "2.0.2 under R 4.2.0.",
      "",
      "Companion models from the same AMBITION-cm sub-study and cohort:",
      "modellib('Stott_2024_amphotericinB_deoxycholate'),",
      "modellib('Stott_2023_flucytosine') (flucytosine, reused here) and",
      "modellib('Stott_2022_amphotericinB_liposomal') (liposomal amphotericin",
      "B, reused here). Earlier Vietnam/Uganda fluconazole model with the same",
      "structure: modellib('Stott_2018_fluconazole').",
      sep = " "
    )
  )

  ini({
    # Structural parameters -- Stott 2024 Table 1, fluconazole "Mean" column.
    # Pmetrics NPAG reports Mean, SD and Median per parameter; across this
    # group's publications the means are the estimates carried forward into the
    # Bayesian posterior exposure step, so the mean set is used here. All
    # volumes and the clearance are APPARENT (CL/F, V/F, Vcns/F) because
    # fluconazole was given orally / by nasogastric tube with no bioavailability
    # term estimated. The paper's state numbering is 1 = gut, 2 = central,
    # 3 = CSF, 4 = peripheral, so K23/K32 are the central <-> CSF pair and
    # K24/K42 are the central <-> peripheral pair.
    lka            <- log(0.63);  label("Absorption rate constant Ka, gut to central (1/h)")                 # Stott 2024 Table 1: Ka mean 0.63 /h (SD 0.61, median 0.41)
    lcl            <- log(0.65);  label("Apparent clearance CL/F from central (L/h)")                        # Stott 2024 Table 1: CL mean 0.65 L/h (SD 0.42, median 0.57)
    lvc            <- log(10.44); label("Apparent central volume V/F (L)")                                   # Stott 2024 Table 1: V mean 10.44 L (SD 6.14, median 10.85)
    lk_central_csf <- log(32.73); label("Transfer rate constant central to CSF, paper's K23 (1/h)")         # Stott 2024 Table 1: K23 mean 32.73 /h (SD 32.29, median 11.67)
    lk_csf_central <- log(9.54);  label("Transfer rate constant CSF to central, paper's K32 (1/h)")         # Stott 2024 Table 1: K32 mean 9.54 /h (SD 5.37, median 9.47)
    lk12           <- log(9.92);  label("Transfer rate constant central to peripheral1, paper's K24 (1/h)") # Stott 2024 Table 1: K24 mean 9.92 /h (SD 5.27, median 9.61)
    lk21           <- log(7.79);  label("Transfer rate constant peripheral1 to central, paper's K42 (1/h)") # Stott 2024 Table 1: K42 mean 7.79 /h (SD 6.20, median 6.99)
    lv_csf          <- log(21.05); label("Apparent CSF/CNS compartment volume Vcns/F (L)")                   # Stott 2024 Table 1: Vcns mean 21.05 L (SD 8.48, median 19.98)

    # IIV. The source is a non-parametric (NPAG) fit, so it publishes a
    # support-point distribution rather than an OMEGA matrix; Table 1 reports
    # only a per-parameter Mean and SD. Each variance below is the log-normal
    # moment match to that pair, omega^2 = log(1 + (SD/Mean)^2), the same
    # encoding the companion Stott_2023_flucytosine and Stott_2018_fluconazole
    # extractions use. The matrix is DIAGONAL because the source publishes no
    # covariances between support-point parameters; the true NPAG joint density
    # is discrete and correlated and a diagonal log-normal cannot reproduce it
    # exactly. See the vignette for what this approximation does and does not
    # preserve.
    etalka            ~ 0.661407  # Stott 2024 Table 1: Ka   SD 0.61  / mean 0.63  -> CV 0.96825 -> log(1 + CV^2)
    etalcl            ~ 0.348905  # Stott 2024 Table 1: CL   SD 0.42  / mean 0.65  -> CV 0.64615 -> log(1 + CV^2)
    etalvc            ~ 0.297054  # Stott 2024 Table 1: V    SD 6.14  / mean 10.44 -> CV 0.58812 -> log(1 + CV^2)
    etalk_central_csf ~ 0.679704  # Stott 2024 Table 1: K23  SD 32.29 / mean 32.73 -> CV 0.98656 -> log(1 + CV^2)
    etalk_csf_central ~ 0.275241  # Stott 2024 Table 1: K32  SD 5.37  / mean 9.54  -> CV 0.56289 -> log(1 + CV^2)
    etalk12           ~ 0.248598  # Stott 2024 Table 1: K24  SD 5.27  / mean 9.92  -> CV 0.53125 -> log(1 + CV^2)
    etalk21           ~ 0.490691  # Stott 2024 Table 1: K42  SD 6.20  / mean 7.79  -> CV 0.79589 -> log(1 + CV^2)
    etalv_csf          ~ 0.150391  # Stott 2024 Table 1: Vcns SD 8.48  / mean 21.05 -> CV 0.40285 -> log(1 + CV^2)

    # Residual error. Stott 2024 reports the Pmetrics structural estimates in
    # Table 1 but publishes no residual-error coefficient (Pmetrics weights
    # observations by the inverse of the estimated assay variance and the error
    # polynomial is not tabulated). Both an additive and a proportional term
    # are carried for each output so the structure is available, and both are
    # fixed to zero rather than invented. The supplement reports the LC-MS-MS
    # assay calibration range (fluconazole 0.1-100 mg/L) but no precision CV.
    propSd      <- fixed(0); label("Proportional residual SD on plasma Cc; 0 -- not reported in the source (fraction)")  # Stott 2024: Pmetrics NPAG, residual-error coefficient not published
    addSd       <- fixed(0); label("Additive residual SD on plasma Cc; 0 -- not reported in the source (mg/L)")          # Stott 2024: Pmetrics NPAG, residual-error coefficient not published
    propSd_Ccsf <- fixed(0); label("Proportional residual SD on CSF Ccsf; 0 -- not reported in the source (fraction)")   # Stott 2024: Pmetrics NPAG, residual-error coefficient not published
    addSd_Ccsf  <- fixed(0); label("Additive residual SD on CSF Ccsf; 0 -- not reported in the source (mg/L)")           # Stott 2024: Pmetrics NPAG, residual-error coefficient not published
  })

  model({
    # Individual parameters. No covariate enters any of them: the final model
    # is the base model (Stott 2024 Table 1 lists no covariate term for
    # fluconazole).
    ka            <- exp(lka + etalka)
    cl            <- exp(lcl + etalcl)
    vc            <- exp(lvc + etalvc)
    v_csf          <- exp(lv_csf + etalv_csf)
    k_central_csf <- exp(lk_central_csf + etalk_central_csf)
    k_csf_central <- exp(lk_csf_central + etalk_csf_central)
    k12           <- exp(lk12 + etalk12)
    k21           <- exp(lk21 + etalk21)
    kel           <- cl / vc

    # Four-compartment disposition with states 1 = gut, 2 = central (c),
    # 3 = CSF (s), 4 = peripheral (p). Both exchanges are parameterised by an
    # asymmetric pair of first-order rate constants rather than by a single
    # inter-compartmental clearance, matching the structure published for this
    # drug class by the same group (Stott 2018, Stott 2023).
    d/dt(depot)       <- -ka * depot
    d/dt(central)     <- ka * depot - (k12 + k_central_csf + kel) * central +
      k_csf_central * csf + k21 * peripheral1
    d/dt(csf)         <- k_central_csf * central - k_csf_central * csf
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc   <- central / vc
    Ccsf <- csf / v_csf

    Cc ~ add(addSd) + prop(propSd)
    Ccsf ~ add(addSd_Ccsf) + prop(propSd_Ccsf)
  })
}
