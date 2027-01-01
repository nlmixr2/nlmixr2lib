Hempel_1998_moxonidine <- function() {
  description <- paste(
    "Coupled population pharmacokinetic-pharmacodynamic model of oral",
    "moxonidine (a centrally acting I1-imidazoline receptor agonist) on",
    "24-hour ambulatory diastolic blood pressure in patients with",
    "hypertension (Hempel 1998). Moxonidine pharmacokinetics follow a",
    "one-compartment oral model with first-order absorption and",
    "elimination; apparent clearance falls linearly with creatinine",
    "clearance. An effect compartment links plasma to the effect site, and",
    "a fractional inhibitory Emax term multiplies a circadian baseline to",
    "give the diastolic blood pressure. The baseline is a two-cosine",
    "(24-h and 12-h period) rhythm about a rhythm-adjusted 24-hour mean,",
    "with interindividual variability on the mean, the shared cosine",
    "amplitude and clock time, and interoccasion variability on the mean",
    "and clock time."
  )
  reference <- paste(
    "Hempel G, Karlsson MO, de Alwis DP, Toublanc N, McNay J, Schaefer HG.",
    "Population pharmacokinetic-pharmacodynamic modeling of moxonidine using",
    "24-hour ambulatory blood pressure measurements.",
    "Clin Pharmacol Ther. 1998;64(6):622-635.",
    "doi:10.1016/S0009-9236(98)90053-4"
  )
  vignette <- "Hempel_1998_moxonidine"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ug/L",
    outcome = "diastolic blood pressure (mmHg)"
  )
  dosing <- "depot"

  covariateData <- list(
    CRCL = list(
      description = paste(
        "Creatinine clearance (Cockcroft-Gault-style, raw mL/min, not",
        "BSA-normalized); significant covariate on apparent moxonidine",
        "clearance because the drug is primarily renally excreted."
      ),
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters CL/F linearly, centred on 90 mL/min (Hempel 1998 Eq. 6):",
        "CL/F = CLbar * (1 + 0.00671 * (CRCL - 90)). The slope 0.00671 per",
        "mL/min is the per-1-mL/min form of the Table II entry 'Change in",
        "apparent clearance per 10 mL/min change in CLcr = 6.71%'. The",
        "cohort mean CLcr was ~98 mL/min (Table I). Carried in raw mL/min,",
        "the Cockcroft-Gault convention registered as the CRCL source alias",
        "CGCL (cf. Friedrich 2014 evacetrapib)."
      ),
      source_name = "CLcr (creatinine clearance, mL/min)"
    ),
    TCLOCK = list(
      description = "Wall-clock time of day at each record, in decimal hours (0-24)",
      units = "h",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying per record. Drives the two-cosine circadian baseline",
        "(Hempel 1998 Eq. 3): the cosine argument is i*pi*(t + ...)/12 for",
        "harmonic i, where t is clock time, so harmonic 1 has a 24-h period",
        "and harmonic 2 a 12-h period. Supply the local clock hour of each",
        "blood-pressure record. If a model time axis anchored at the dose is",
        "used, set TCLOCK = (dose clock hour + time after dose) modulo 24."
      ),
      source_name = "t (clock time, Eq. 1-3)"
    ),
    OCC = list(
      description = paste(
        "Integer occasion index (1..4) identifying the 24-hour ABPM profile",
        "(study day) to which each record belongs; carries the interoccasion",
        "variability on the baseline mean and on clock time."
      ),
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Consumed by the ini() nesting syntax 'etaiov_rbase ~ ... | OCC' and",
        "'etaiov_tclock ~ ... | OCC'. Data set 3 had 2 to 4 profiles per",
        "patient (Table I). rxode2 draws an occasion effect per subject and",
        "occasion only when at least one subject has two or more OCC levels;",
        "for a single-occasion simulation add one record giving one subject a",
        "second OCC level, or simulate multiple occasions per subject."
      ),
      source_name = "occasion / study day (kappa terms, Eq. 3)"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "moxonidine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "moxonidine", units = "ug/L", specimen = "plasma", verified = TRUE),
    effect = list(
      analyte = "moxonidine effect-site concentration",
      units = "ug/L",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 30L,
    n_studies = 1L,
    age_range = "mean 59.4 years (SD 11.6)",
    weight_range = "mean 83.4 kg (SD 14.2)",
    sex_female_pct = 33.3,
    disease_state = paste(
      "Adults with hypertension in early phase II development (study A, data",
      "set 3: 21 moxonidine-treated and 9 placebo patients who completed the",
      "study, 2 to 4 24-hour ABPM profiles each). Moxonidine 0.3 mg once",
      "daily for 1 week then 0.6 mg once daily for up to 11 weeks."
    ),
    dose_range = "Moxonidine 0.3 mg then 0.6 mg once daily, oral.",
    regions = "Multicentre (Eli Lilly phase II study A).",
    notes = paste(
      "Mean creatinine clearance ~98 mL/min (Table I). 53 moxonidine plasma",
      "concentrations from 13 patients informed the PK (Table I, Table II);",
      "7050 diastolic blood-pressure measurements informed the baseline and",
      "PD. The baseline and PK-PD parameters are the data-set-3 column of",
      "Table IV; the standalone baseline estimates (Table III) are similar."
    )
  )

  paper_specific_etas <- c(
    "eta_rbase_circ_famp",
    "eta_tclock",
    "etaiov_rbase",
    "etaiov_tclock"
  )

  ini({
    # ====================================================================
    # Pharmacokinetics -- one-compartment oral, Hempel 1998 Table II.
    # Estimates are for a subject with a creatinine clearance of 90 mL/min.
    # ====================================================================
    lcl <- log(35.0)
    label("Apparent clearance CL/F at CLcr = 90 mL/min (L/h)") # Table II: apparent clearance 35.0 L/h (RSE 5.71%); Eq. 6 reference CLcr 90 mL/min
    cov_crcl_cl <- 0.00671
    label("Linear slope of apparent clearance on creatinine clearance, centred at 90 mL/min (1/(mL/min))") # Table II: 'change per 10 mL/min = 6.71%' -> 0.00671 per mL/min; Eq. 6 CL/F = CLbar*(1 + 0.00671*(CLcr - 90))
    lvc <- log(132)
    label("Apparent volume of distribution V/F (L)") # Table II: apparent volume of distribution 132 L (RSE 4.33%)
    lka <- log(2.30)
    label("First-order absorption rate constant ka (1/h)") # Table II: absorption rate constant 2.30, printed '(L/h)' -- a publisher unit typo for 1/h (RSE 17.9%); see vignette Errata

    # Interindividual variability. The paper reports CV% for a 'proportional
    # variance model' on clearance; encoded here as log-normal with
    # omega^2 = log(1 + CV^2) (library convention), which also keeps the
    # high-CV ka strictly positive. V/F IIV could not be precisely
    # estimated (Results) and is not carried.
    etalcl ~ log(1 + 0.135^2) # Table II: IIV in apparent clearance 13.5% CV (RSE 42.9%)
    etalka ~ log(1 + 0.99^2) # Table II: IIV in absorption rate constant 99% CV (RSE 36.5%)

    # Residual PK error (Table II). The additive SD is printed as a bare
    # '1.12' with no unit; read as ng/L (pg/mL, the moxonidine GC-MS assay
    # unit) and converted to the model's ug/L, i.e. 1.12 / 1000 = 0.00112
    # ug/L. A literal 1.12 ug/L contradicts Figure 1 (where the 8-24 h
    # observations lie below ~0.7 ug/L) and Table II's own SE structure
    # (12.1% on the proportional term vs 55.4% on the additive); Table II
    # carries two other demonstrated unit misprints (ka '(L/h)'; assay LLOQ
    # '0.05 mg/L' for ug/L). See vignette Errata; an author query is logged.
    propSd <- 0.122
    label("Proportional residual error on plasma moxonidine Cc (fraction)") # Table II: proportional residual %CV 12.2% (RSE 12.1%)
    addSd <- 1.12 / 1000
    label("Additive residual error on plasma moxonidine Cc (ug/L)") # Table II: additive residual SD 1.12 (unit absent; read as ng/L -> ug/L); see Errata
    # ====================================================================
    # Circadian baseline for diastolic blood pressure -- Hempel 1998 Eq. 3,
    # Table IV (full PK-PD model, data set 3). Two cosine terms (24-h and
    # 12-h periods) about the rhythm-adjusted 24-hour mean.
    # ====================================================================
    lrbase <- log(92.8)
    label("Rhythm-adjusted 24-hour mean diastolic blood pressure, mesor (mmHg)") # Table IV: theta_1 = 92.8 mmHg (RSE 1.7%)
    rbase_circ_famp1 <- -0.0797
    label("Fractional amplitude of the 24-hour cosine on the baseline (fraction)") # Table IV: theta_2 = -0.0797 (RSE 12.3%)
    rbase_circ_famp2 <- -0.0274
    label("Fractional amplitude of the 12-hour cosine on the baseline (fraction)") # Table IV: theta_4 = -0.0274 (RSE 13.8%)
    tacro2 <- 0.517 * 12 / (2 * pi)
    label("Acrophase of the 12-hour cosine on the baseline; clock hour (h)") # Table IV: theta_5 = 0.517 rad; 0.517 * 12 / (2*pi) = 0.987 h (theta_3 'Not included' -> first-harmonic phase 0)

    # IIV and IOV on the baseline. The mean carries log-normal IIV; the
    # two cosine amplitudes share one additive-fractional IIV (enters as
    # 1 + eta); clock time carries additive IIV and IOV in hours; the mean
    # carries additive IOV in mmHg. The | OCC variances are written as
    # numeric literals because rxode2 drops the outer call in a nested
    # variance (see the extraction notes).
    etalrbase ~ log(1 + 0.0756^2) # Table IV: IIV in mean blood pressure 7.56% CV (RSE 17.6%); exp(eta) form (Eq. 3)
    eta_rbase_circ_famp ~ 0.198916 # Table IV: IIV on amplitude of first and second cosine term 44.6% CV (RSE 24.0%); 0.446^2; shared (1 + eta) on both amplitudes
    eta_tclock ~ 8.6436 # Table IV: IIV on clock time 2.94 h (RSE 20.3%); 2.94^2; additive hours in the cosine argument
    etaiov_rbase ~ 25.8064 | OCC # Table IV: IOV in baseline 5.08 mmHg (RSE 27.0%); 5.08^2; additive mmHg on the mean
    etaiov_tclock ~ 0.363609 | OCC # Table IV: IOV on clock time 0.603 h (RSE 33.8%); 0.603^2; additive hours in the cosine argument

    # ====================================================================
    # Drug effect -- effect-compartment hysteresis + fractional inhibitory
    # Emax (Hempel 1998 Eq. 5, Table IV). BP = Bsl * (1 - Emax*Ce/(EC50+Ce)).
    # ====================================================================
    lke0 <- log(0.198)
    label("Effect-compartment equilibration rate constant ke0 (1/h)") # Table IV: ke0 = 0.198 1/h (RSE 44.9%)
    lemax <- log(0.167)
    label("Maximum fractional decrease in diastolic blood pressure Emax (fraction)") # Table IV: Emax = 16.7% (RSE 41.7%)
    lec50 <- log(0.945)
    label("Effect-site concentration giving 50% of Emax, EC50 (ug/L)") # Table IV: EC50 = 0.945 ug/L (RSE 111%)

    etalke0 ~ log(1 + 1.91^2) # Table IV: IIV in ke0 191% CV (RSE 39.6%)
    etalemax ~ log(1 + 0.502^2) # Table IV: IIV in Emax 50.2% CV (RSE 46.2%); exp(eta) form (Eq. 5)
    etalec50 ~ log(1 + 1.30^2) # Table IV: IIV in EC50 130% CV (RSE 51.2%); exp(eta) form (Eq. 5)

    # Residual PD error (additive on diastolic blood pressure, Table IV).
    addSd_DBP <- 8.61
    label("Additive residual error on diastolic blood pressure DBP (mmHg)") # Table IV: residual variability 8.61 mmHg (RSE 2.39%)
  })

  model({
    # ---- Pharmacokinetics ----
    # Apparent clearance falls linearly with creatinine clearance (Eq. 6).
    cl <- exp(lcl + etalcl) * (1 + cov_crcl_cl * (CRCL - 90))
    vc <- exp(lvc)
    ka <- exp(lka + etalka)
    kel <- cl / vc # typical 35/132 = 0.265 1/h (Results: kel = 0.265, t1/2 = 2.61 h)

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central
    # Moxonidine plasma concentration in ug/L. Dose is mg and vc is L, so
    # central/vc is mg/L; * 1000 converts mg/L to ug/L. A 0.6 mg dose over
    # V/F = 132 L gives dose/V = 4.5 ug/L, consistent with the ~3.4 ug/L
    # typical Cmax in Figure 1.
    Cc <- (central / vc) * 1000

    # ---- Effect-compartment hysteresis ----
    # d Ce/dt = ke0 * (Cc - Ce); Ce is the effect-site concentration.
    ke0 <- exp(lke0 + etalke0)
    d/dt(effect) <- ke0 * (Cc - effect)

    # ---- Circadian baseline (Eq. 3, two cosine terms) ----
    # The clock time entering the cosines carries additive IIV (eta_tclock)
    # and IOV (etaiov_tclock) in hours; harmonic 1 has a 24-h period and no
    # phase shift (theta_3 'Not included'); harmonic 2 has a 12-h period and
    # acrophase tacro2. The shared amplitude IIV enters as (1 + eta). The
    # mean carries log-normal IIV and additive mmHg IOV (etaiov_rbase).
    tc <- TCLOCK + eta_tclock + etaiov_tclock
    famp1 <- rbase_circ_famp1 * (1 + eta_rbase_circ_famp)
    famp2 <- rbase_circ_famp2 * (1 + eta_rbase_circ_famp)
    rbase <- exp(lrbase + etalrbase)
    Bsl <- etaiov_rbase +
      rbase * (1 + famp1 * cos(2 * pi * tc / 24) +
        famp2 * cos(2 * pi * (tc - tacro2) / 12))

    # ---- Fractional inhibitory Emax drug effect (Eq. 5) ----
    emax <- exp(lemax + etalemax)
    ec50 <- exp(lec50 + etalec50)
    DBP <- Bsl * (1 - emax * effect / (ec50 + effect))

    # Two outputs: plasma moxonidine (ug/L) and diastolic blood pressure
    # (mmHg). In an event table, tag records with dvid = 1 (Cc) or
    # dvid = 2 (DBP).
    Cc ~ add(addSd) + prop(propSd)
    DBP ~ add(addSd_DBP)
  })
}
