Jansen_2026_oxycodone <- function() {
  description <- paste0(
    "Population PK/PD model for oral oxycodone (full mu-opioid receptor ",
    "agonist) in healthy volunteers (Jansen 2026), the active comparator ",
    "to cebranopadol. PK is one central compartment fed by three serial ",
    "first-order absorption compartments (single rate constant ka) with ",
    "an absorption lag; no peripheral compartment was retained. Three ",
    "sigmoidal Emax models (EMAX fixed to 1) share the PK and describe ",
    "the respiratory depressant effect on isohypercapnic ventilation ",
    "(V.E55) and the antinociceptive effect on electrical pain tolerance ",
    "through effect compartments, and miosis directly from plasma ",
    "concentration (effect-site equilibration not identifiable). Doses ",
    "are in milligrams and concentrations in ng/mL."
  )
  reference <- paste0(
    "Jansen S, Olofsen E, Moss L, Grieco JC, Lesnick ML, Hackworth JC, ",
    "van Velzen M, Dahan A, Sarton E, Groeneveld GJ, Niesters M, van der ",
    "Schrier R. Respiratory and Antinociceptive Effects of Nociceptin ",
    "Receptor-mu-Opioid Receptor Agonist Cebranopadol versus Full Opioid ",
    "Receptor Agonist Oxycodone: A Comparison in Healthy Volunteers. ",
    "Anesthesiology. 2026;144:913. doi:10.1097/ALN.0000000000005894. ",
    "PK parameters from Supplemental Table 2; PD parameters from main-text ",
    "Table 3; PD model equations from Supplemental Digital Content ",
    "paragraph 3.2 (Eqns 1-4)."
  )
  vignette <- "Jansen_2026_cebranopadol_oxycodone"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    OCC = list(
      description = "Occasion indicator for inter-occasion variability",
      units = "(count)",
      type = "categorical",
      reference_category = "1",
      notes = paste0(
        "In the partial-crossover trial a subject could receive the same ",
        "drug on more than one treatment day, so the paper carried ",
        "inter-occasion variability (IOV) in addition to inter-individual ",
        "variability (Supplemental Table 2 and Table 3). Consumed by the ",
        "'etaiov_* ~ ... | OCC' nesting in ini(), not by any model() ",
        "expression. rxode2 draws the occasion effect per subject and ",
        "occasion only when at least one subject has two or more OCC ",
        "levels; for a single-occasion simulation set OCC = 1 throughout ",
        "and the IOV contributes nothing."
      ),
      source_name = "OCC"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "oxycodone", units = "mg", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "oxycodone", units = "mg", specimen = "administration site", verified = TRUE),
    transit2 = list(analyte = "oxycodone", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "oxycodone", units = "mg", specimen = "plasma", verified = TRUE),
    effect1 = list(analyte = "oxycodone", units = "ng/mL", specimen = "not applicable", verified = TRUE),
    effect2 = list(analyte = "oxycodone", units = "ng/mL", specimen = "not applicable", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 30L,
    n_studies = 1L,
    age_range = "18-45 years",
    age_median = "27.7 years (mean; SD 5.8)",
    weight_range = "50 kg or more (BMI 18-32 kg/m^2)",
    weight_median = "71 kg (mean; SD 13)",
    sex_female_pct = 40,
    race_ethnicity = c(White = 67, Asian = 10, Black = 7, Mixed = 13, Unspecified = 3),
    disease_state = "healthy volunteers",
    dose_range = "oxycodone 30 or 60 mg oral single dose (4 mg IV ondansetron antiemetic prophylaxis)",
    regions = "The Netherlands",
    notes = paste0(
      "Randomized, double-blind, placebo-controlled, four-period, ",
      "six-treatment partial-crossover study (Jansen 2026 Results and ",
      "Subjects). 18 men, 12 women; 20 White, 3 Asian, 2 Black, 4 mixed ",
      "origin, 1 unspecified. PK/PD was an exploratory secondary analysis ",
      "(NONMEM 7.5.1, SAEM); no structured covariate analysis was ",
      "performed because of the limited sample size."
    )
  )

  ini({
    # ----- PK structural parameters (Supplemental Table 2, oxycodone) -----
    # Apparent values (V/F, CL/F): oral-only data, F not identifiable.
    lka <- log(10); label("First-order absorption rate constant, shared across the three absorption compartments (1/h)")  # Supp Table 2: Ka = 10
    lcl <- log(86); label("Apparent oral clearance CL/F (L/h)")  # Supp Table 2: CL/F = 86
    lvc <- log(688); label("Apparent central volume of distribution V/F (L)")  # Supp Table 2: V/F = 688
    ltlag <- log(0.38); label("Absorption lag time from intake to the first absorption compartment (h)")  # Supp Table 2: TLag = 0.38

    # ----- PD: respiratory depression, isohypercapnic ventilation V.E55 (Table 3) -----
    # Eqn (2): V.E55 = V.E55(0) * (1 - Effect), Effect = EMAX*(Ce/C50)^g / (1 + (Ce/C50)^g).
    lrbase_ve55 <- log(26.6); label("Baseline isohypercapnic ventilation V.E55 before dosing (L/min)")  # Table 3, oxycodone V.E55 Baseline = 26.6
    lec50_ve55 <- log(36); label("Effect-site concentration giving 50% of maximum respiratory effect (ng/mL)")  # Table 3: C50 = 36 ng/mL
    hill_ve55 <- fixed(1); label("Sigmoidicity (Hill) exponent for the respiratory effect (unitless)")  # Table 3: gamma fixed to 1
    lke0_ve55 <- log(log(2) / (7.6 / 60)); label("Effect-site equilibration rate constant for respiration (1/h)")  # Table 3: t1/2ke0 = 7.6 min

    # ----- PD: antinociception, electrical pain tolerance current (Table 3) -----
    # Eqn (3): Current = Current(0) / (1 - Effect) (tolerance rises with drug).
    lrbase_pain <- log(19.3); label("Baseline electrical pain tolerance current before dosing (mA)")  # Table 3, oxycodone pain Baseline = 19.3
    lec50_pain <- log(619); label("Effect-site concentration giving 50% of maximum antinociceptive effect (ng/mL)")  # Table 3: C50 = 619 ng/mL
    hill_pain <- fixed(1); label("Sigmoidicity (Hill) exponent for the antinociceptive effect (unitless)")  # Table 3: gamma fixed to 1
    lke0_pain <- log(log(2) / (3.8 / 60)); label("Effect-site equilibration rate constant for pain tolerance (1/h)")  # Table 3: t1/2ke0 = 3.8 min

    # ----- PD: miosis, pupil diameter (Table 3) -----
    # Eqn (4): Pupil = Pupil(0) * (1 - Effect). For oxycodone miosis the
    # effect-site half-life was not significantly greater than zero, so the
    # plasma concentration was used directly as the PD driver (Supp 4.2.1).
    lrbase_pupil <- log(4.41); label("Baseline pupil diameter before dosing (mm)")  # Table 3, oxycodone miosis Baseline = 4.41
    lec50_pupil <- log(97); label("Plasma concentration giving 50% of maximum miotic effect (ng/mL)")  # Table 3: C50 = 97 ng/mL
    hill_pupil <- 0.691; label("Sigmoidicity (Hill) exponent for the miotic effect (unitless)")  # Table 3: gamma = 0.691 (estimated)

    # ----- Shared maximum fractional effect -----
    lemax <- fixed(log(1)); label("Maximum fractional effect EMAX, shared across endpoints (fraction)")  # Supp 4.2.1: EMAX fixed to 1 for all endpoints

    # ----- Inter-individual variability (IIV; log-scale variances) -----
    # Reported omega^2 values ARE the log-scale variances: CV% = sqrt(exp(omega^2) - 1).
    etalcl ~ 0.1  # Supp Table 2: CL/F inter-subject variability omega^2 = 0.1 (CV 33%)
    etalrbase_ve55 ~ 0.42  # Table 3: V.E55 baseline inter-subject variability = 0.42 (CV 72%)
    etalrbase_pain ~ 0.128  # Table 3: pain baseline inter-subject variability = 0.128 (CV 37%)
    etahill_pain ~ 0.24  # Table 3: pain gamma inter-subject variability = 0.24 (CV 51%)
    etalrbase_pupil ~ 0.0143  # Table 3: miosis baseline inter-subject variability = 0.0143 (CV 12%)

    # ----- Inter-occasion variability (IOV; log-scale variances, per OCC) -----
    etaiov_lvc ~ 0.16 | OCC  # Supp Table 2: V/F inter-occasion variability = 0.16 (CV 41%)
    etaiov_lka ~ 0.6 | OCC  # Supp Table 2: Ka inter-occasion variability = 0.6 (CV 88%)
    etaiov_lrbase_ve55 ~ 0.141647 | OCC  # Table 3: V.E55 baseline inter-occasion variability, back-solved from CV 39%: log(1 + 0.39^2)
    etaiov_hill_ve55 ~ 1.25 | OCC  # Table 3: V.E55 gamma inter-occasion variability = 1.25 (CV 158%)
    etaiov_lrbase_pain ~ 0.034 | OCC  # Table 3: pain baseline inter-occasion variability = 0.034 (CV 18%)
    etaiov_lec50_pain ~ 1.1 | OCC  # Table 3: pain C50 inter-occasion variability = 1.1 (CV 141%)
    etaiov_lrbase_pupil ~ 0.007 | OCC  # Table 3: miosis baseline inter-occasion variability = 0.007 (CV 8%)
    etaiov_lec50_pupil ~ 0.31 | OCC  # Table 3: miosis C50 inter-occasion variability = 0.31 (CV 59%)
    etaiov_hill_pupil ~ 0.15 | OCC  # Table 3: miosis gamma inter-occasion variability = 0.15 (CV 40%)

    # ----- Residual error (additive, per endpoint; Table 3 sigma^2) -----
    # Encoded as SD = sqrt(sigma^2). The paper additionally inflated the
    # 24-h-measurement variance to sigma^2 + sigmae^2 (oxycodone sigmae^2:
    # V.E55 105, pain 9.7, miosis 0.104); that single-timepoint
    # augmentation is not encoded here (see vignette Errata).
    addSd_ve55 <- 5.394442; label("Additive residual error for V.E55 (L/min)")  # Table 3: sigma^2 = 29.1 -> SD = sqrt(29.1)
    addSd_pain <- 3.124100; label("Additive residual error for pain tolerance current (mA)")  # Table 3: sigma^2 = 9.76 -> SD = sqrt(9.76)
    addSd_pupil <- 0.296648; label("Additive residual error for pupil diameter (mm)")  # Table 3: sigma^2 = 0.088 -> SD = sqrt(0.088)
  })

  model({
    # ----- 1. Individual PK parameters -----
    ka <- exp(lka + etaiov_lka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etaiov_lvc)
    tlag <- exp(ltlag)
    kel <- cl / vc

    # ----- 2. Individual PD parameters -----
    emax <- exp(lemax)
    ec50_ve55 <- exp(lec50_ve55)
    hillve55 <- hill_ve55 * exp(etaiov_hill_ve55)
    ke0_ve55 <- exp(lke0_ve55)
    rbase_ve55 <- exp(lrbase_ve55 + etalrbase_ve55 + etaiov_lrbase_ve55)

    ec50_pain <- exp(lec50_pain + etaiov_lec50_pain)
    hillpain <- hill_pain * exp(etahill_pain)
    ke0_pain <- exp(lke0_pain)
    rbase_pain <- exp(lrbase_pain + etalrbase_pain + etaiov_lrbase_pain)

    ec50_pupil <- exp(lec50_pupil + etaiov_lec50_pupil)
    hillpupil <- hill_pupil * exp(etaiov_hill_pupil)
    rbase_pupil <- exp(lrbase_pupil + etalrbase_pupil + etaiov_lrbase_pupil)

    # ----- 3. PK ODE system: depot -> transit1 -> transit2 -> central -----
    # Three serial absorption compartments, each emptying at the shared ka;
    # dose enters depot with the absorption lag (Fig. 4, Supp 4.1.2).
    d / dt(depot) <- -ka * depot
    d / dt(transit1) <- ka * depot - ka * transit1
    d / dt(transit2) <- ka * transit1 - ka * transit2
    d / dt(central) <- ka * transit2 - kel * central
    alag(depot) <- tlag

    # Plasma concentration: dose in mg, V/F in L => mg/L = ug/mL; x1000 -> ng/mL.
    Cc <- central / vc * 1000

    # ----- 4. Effect-site (biophase) concentrations -----
    d / dt(effect1) <- ke0_ve55 * (Cc - effect1)
    d / dt(effect2) <- ke0_pain * (Cc - effect2)

    # ----- 5. Endpoints (sigmoidal Emax; Supp Eqns 1-4) -----
    eff_ve55 <- emax * effect1^hillve55 / (ec50_ve55^hillve55 + effect1^hillve55)
    ve55 <- rbase_ve55 * (1 - eff_ve55)

    eff_pain <- emax * effect2^hillpain / (ec50_pain^hillpain + effect2^hillpain)
    pain <- rbase_pain / (1 - eff_pain)

    # Miosis uses plasma concentration Cc directly (no effect compartment).
    eff_pupil <- emax * Cc^hillpupil / (ec50_pupil^hillpupil + Cc^hillpupil)
    pupil <- rbase_pupil * (1 - eff_pupil)

    ve55 ~ add(addSd_ve55)
    pain ~ add(addSd_pain)
    pupil ~ add(addSd_pupil)
  })
}
