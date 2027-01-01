Hammer_2008_fenoldopam <- function() {
  description <- paste(
    "Pediatric population PK/PD model for intravenous fenoldopam mesylate",
    "(a selective dopamine-1 receptor agonist) used for controlled",
    "hypotension during anesthesia and surgery in children 3 weeks to",
    "12.75 years of age (Hammer 2008). A one-compartment disposition model",
    "with weight-normalized clearance drives two parallel direct-effect",
    "pharmacodynamic relationships on the hemodynamic endpoints: an Emax",
    "reduction of mean arterial pressure (MAP) anchored on the subject's",
    "own baseline MAP, and a linear increase of heart rate (HR) anchored",
    "on the subject's own baseline HR. The analysis supported FDA pediatric",
    "labeling of fenoldopam."
  )
  reference <- paste(
    "Hammer GB, Verghese ST, Drover DR, Yaster M, Tobin JR.",
    "Pharmacokinetics and pharmacodynamics of fenoldopam mesylate for",
    "blood pressure control in pediatric patients. BMC Anesthesiol.",
    "2008;8:6. doi:10.1186/1471-2253-8-6"
  )
  vignette <- "Hammer_2008_fenoldopam"
  units <- list(time = "h", dosing = "ug", concentration = "ng/mL")
  dosing <- "central"

  compartmentData <- list(
    central = list(
      analyte = "fenoldopam",
      units = "ug",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Linear (per-kg) size scalar on clearance. Hammer 2008 reports",
        "clearance weight-normalized as 3.06 L/h/kg, so the absolute",
        "clearance is CL = 3.06 * WT (allometric exponent exactly 1 by the",
        "per-kg normalization, not estimated). Because both CL and the",
        "derived volume (V = CL/ke) scale linearly with weight, the",
        "steady-state concentration for a weight-normalized infusion rate",
        "(mcg/kg/min) is weight-independent, matching the paper's finding",
        "that ~0.5 mcg/kg/min gives ~10 ng/mL steady state. Cohort mean",
        "weight ~16 kg (Table 1). Age was tested and was NOT a significant",
        "covariate (see covariatesDataExcluded)."
      ),
      source_name = "Weight (kg), Table 1"
    ),
    MEAN_ARTERIAL_PRESSURE_BL = list(
      description = "Mean arterial pressure at treatment baseline (pre-fenoldopam, after stabilization of anesthesia)",
      units = "mmHg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Additive baseline anchor of the MAP Emax term",
        "(map = MEAN_ARTERIAL_PRESSURE_BL + emax * Cc/(ec50 + Cc)). Hammer 2008 reports that",
        "baseline MAP significantly enhanced the Emax model fit; the paper",
        "does not tabulate a typical baseline MAP, so downstream users",
        "supply each subject's own pre-treatment MAP. A target MAP floor of",
        "50 mmHg (40 mmHg for neonates) was used during titration."
      ),
      source_name = "baseline MAP (covariate in the Emax model)"
    ),
    HR_BL = list(
      description = "Heart rate at treatment baseline (pre-fenoldopam, after stabilization of anesthesia)",
      units = "beats/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Additive baseline anchor of the linear HR term",
        "(hr = HR_BL + slope * Cc). Hammer 2008 reports that baseline HR",
        "was a significant covariate in the linear HR model. The paper also",
        "reports a population intercept of 39 beats/min for the",
        "concentration-HR regression, but does not report the baseline-HR",
        "coefficient needed to combine the two; the subject's own baseline",
        "HR is therefore used as the intercept anchor, which reproduces the",
        "change-from-baseline HR magnitudes of Figure 2 (slope * Cc). See",
        "the vignette Assumptions and deviations section."
      ),
      source_name = "baseline HR (covariate in the linear HR model)"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Subject age",
      units = "years",
      type = "continuous",
      notes = paste(
        "Screened against the elimination rate constant, the MAP Emax model",
        "and the linear HR model (Hammer 2008 Results, PK/PD Analyses) but",
        "NOT retained in any layer: 'The effect of age was not significant",
        "for any of the PK, PD or side-effect profile evaluations.' Mean age",
        "51.9 months (~4.3 years), range 3 weeks to 12.75 years."
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 76L,
    n_studies = 1L,
    age_range = "3 weeks to 12.75 years",
    age_median = "51.9 months (mean; ~4.3 years)",
    weight_range = NA_character_,
    weight_median = "~16 kg (cohort means 14.1-19.1 kg across dose groups)",
    sex_female_pct = 44,
    race_ethnicity = "65% Caucasian (50/77); remainder not detailed",
    disease_state = "Children undergoing surgery (posterior spinal fusion and other major orthopedic, craniofacial and neurosurgical procedures) in which deliberate controlled hypotension was induced under general anesthesia. Tanner Stage 1 or 2; weight >= 2 kg.",
    dose_range = "Blinded 30-minute continuous IV infusion at 0.05, 0.2, 0.8 or 3.2 mcg/kg/min (or placebo), followed by open-label titration (initiated at 0.1 mcg/kg/min, adjusted in 0.3-0.5 mcg/kg/min steps; effective range 0.2-1.2 mcg/kg/min).",
    regions = "United States (multi-institutional)",
    notes = paste(
      "Randomized, multicenter, placebo-controlled, double-blind,",
      "dose-ranging, two-phase (blinded then open-label titration) trial.",
      "77 enrolled; 1 excluded (pump malfunction, received no drug);",
      "76 completed. Sparse PK sampling (a 20-minute blinded-interval sample",
      "for all patients; additional 5/10/15-minute samples for patients",
      ">= 2 years; samples before and 5 minutes after open-label",
      "discontinuation). Plasma fenoldopam by validated HPLC-MS/MS.",
      "PK, MAP and HR modeled with NONMEM version V. Demographics from",
      "Hammer 2008 Table 1. The study supported FDA pediatric labeling of",
      "fenoldopam."
    )
  )

  ini({
    # ---- One-compartment IV disposition (Hammer 2008 Results, PK/PD
    #      Analyses, 'compartmental PK analysis') ------------------------
    # Clearance is reported weight-normalized (L/h/kg); absolute CL is
    # exp(lcl) * WT inside model(). The elimination rate constant ke is a
    # directly estimated population central value, and the central volume
    # is derived as V = CL/ke (Hammer 2008 does not report V separately).
    # half-life = ln(2)/13.2 h = 3.15 min, matching the reported 3.15 min.
    lcl <- log(3.06); label("Weight-normalized clearance (L/h/kg)")             # Results: compartmental CL 3.06 +/- 0.62 L/h/kg
    lkel <- log(13.2); label("Elimination rate constant (1/h)")                 # Results: compartmental ke 13.2 +/- 1.23 1/h

    # ---- MAP direct Emax effect (Hammer 2008 Results, PK/PD Analyses) --
    # The paper's best MAP model is an Emax of the change from baseline MAP;
    # Emax is NEGATIVE (a reduction), so the bare `emax` name is used (the
    # log transform is inapplicable to a signed effect). Baseline MAP was
    # the one retained covariate and enters as the additive anchor.
    emax <- -27; label("Maximum change in mean arterial pressure (mmHg)")       # Results: Emax -27 +/- 5.4 mmHg
    lec50 <- log(9.1); label("Fenoldopam concentration for half-maximal MAP effect (ng/mL)")  # Results: EC50 9.1 +/- 4.23 ng/mL

    # ---- HR direct linear effect (Hammer 2008 Results, PK/PD Analyses) -
    # HR rose linearly with plasma concentration. The reported slope is
    # 0.24 beats/min per ng/mL; baseline HR was a significant covariate and
    # is used as the additive anchor (see covariateData$HR_BL and the
    # vignette for the treatment of the reported 39 beats/min intercept).
    slope <- 0.24; label("Linear heart-rate increase per unit fenoldopam concentration (beats/min/(ng/mL))")  # Results: slope 0.24 +/- 0.05 beats/min per ng/mL

    # ---- Residual variability -----------------------------------------
    # Hammer 2008 does not report residual-error magnitudes for any
    # endpoint, so each is held at zero (a deterministic typical-value
    # model). See the vignette Assumptions and deviations section.
    propSd <- fixed(0); label("Proportional residual SD for fenoldopam; not reported (fraction)")   # not reported
    addSd_map <- fixed(0); label("Additive residual SD for MAP; not reported (mmHg)")               # not reported
    addSd_hr <- fixed(0); label("Additive residual SD for heart rate; not reported (beats/min)")    # not reported
  })

  model({
    # ---- Individual PK parameters -------------------------------------
    # CL reported per kg -> absolute CL scales linearly with body weight.
    cl <- exp(lcl) * WT
    kel <- exp(lkel)
    vc <- cl / kel

    # ---- Disposition (IV infusion dosed into central) -----------------
    d/dt(central) <- -kel * central
    Cc <- central / vc

    # ---- Direct-effect hemodynamic endpoints --------------------------
    ec50 <- exp(lec50)
    # MAP falls from baseline following a saturable Emax relationship.
    map <- MEAN_ARTERIAL_PRESSURE_BL + emax * Cc / (ec50 + Cc)
    # HR rises from baseline linearly with concentration.
    hr <- HR_BL + slope * Cc

    Cc ~ prop(propSd)
    map ~ add(addSd_map)
    hr ~ add(addSd_hr)
  })
}
