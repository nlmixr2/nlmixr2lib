Khamwan_2016_fdg_pediatric <- function() {
  description <- paste(
    "Whole-body compartmental radiotracer PK model for",
    "[18F]fluorodeoxyglucose (FDG) in PEDIATRIC patients (newborns",
    "through 5-year-olds), fitted by Khamwan et al. 2016 to retrospective",
    "whole-body PET data from 35 children at Boston Children's Hospital",
    "(and literature infant/newborn data) for radiation-dosimetry and",
    "image-simulation use. The adult FDG model of Hays and Segall is",
    "restructured into an 11-compartment closed system: plasma exchanges",
    "bidirectionally with erythrocytes, a rapidly-exchanging (fast) brain",
    "pool that feeds a slowly-exchanging (deep) brain pool, lungs, heart",
    "wall, kidneys, a fast liver pool that feeds a slow (deep) liver sink,",
    "and a fast 'other tissues' pool feeding a slow (deep) 'other' sink.",
    "States carry DECAY-CORRECTED percent-injected-activity (%IA); the",
    "measured/actual organ activity is the state times physical 18F decay",
    "exp(-log(2) * time / 110 min). Organ outputs add the blood physically",
    "contained in each organ (fractional blood volume x plasma+erythrocyte",
    "activity) per the Additional file 1 'sample' equations. Deterministic:",
    "no between-subject variability and no residual error were reported",
    "(SAAM II nonlinear least-squares fit). Companion model from the same",
    "paper: Khamwan_2016_fdg_premature.R (the premature-infant fit).",
    "NOTE: the published fast/slow BRAIN rate constants (Table 2) do not",
    "reproduce the paper's own brain TIAC (Table 3) or brain curves",
    "(Figs. 2-3); all other organs reproduce Table 3 to 3 significant",
    "figures. See the validation vignette Errata.",
    sep = " "
  )
  reference <- paste(
    "Khamwan K, Krofcheck D, Lekdee K, Pasawang P, Tocharoenchai C,",
    "Pusuwan P, Vutrapongwatana U, Chaudakshetrin P, Treerutkuarkul A,",
    "Sgouros G. Pharmacokinetic modeling of [18F]fluorodeoxyglucose (FDG)",
    "for premature infants, and newborns through 5-year-olds.",
    "EJNMMI Res. 2016;6(1):28. doi:10.1186/s13550-016-0179-6",
    sep = " "
  )
  vignette <- "Khamwan_2016_fdg"
  units <- list(
    time = "min",
    dosing = "%IA (percent of injected activity; set the plasma bolus to 100)",
    concentration = "%IA (organ outputs are percent injected activity, not a concentration)"
  )

  population <- list(
    species = "human",
    n_subjects = 35L,
    n_studies = 1L,
    age_range = "2 weeks to 5 years",
    age_median = "1 year 4 months (mean)",
    weight_range = "3.1-22.0 kg",
    weight_median = "11.47 kg (mean, SD 4.73)",
    sex_female_pct = 45.7,
    disease_state = paste(
      "Children undergoing whole-body [18F]-FDG PET primarily for cancer",
      "diagnosis and staging (various solid tumours and lymphomas);",
      "regions of interest excluded tumour tissue so the model reflects",
      "normal-tissue FDG uptake.",
      sep = " "
    ),
    dose_range = paste(
      "5.55 MBq/kg [18F]-FDG intravenous bolus (20-126 MBq administered;",
      "children <= 4.7 kg received 26 MBq, one 2-week-old received 20 MBq).",
      "Imaging 60-126 min after injection.",
      sep = " "
    ),
    regions = "Boston Children's Hospital, USA (Nov 2009 - Mar 2015)",
    notes = paste(
      "Patient-level characteristics in Table 1. Single-time-point",
      "whole-body images from 35 children (imaging times 60-126 min) were",
      "binned into 5-min intervals (mean +/- SD per bin) and fitted",
      "together with literature premature-infant/newborn data (Niven and",
      "Nahmias; Ruotsalainen et al.). Because each child contributed one",
      "time point, the fit is a single deterministic typical-value curve",
      "per organ, not a mixed-effects model.",
      sep = " "
    )
  )

  compartmentData <- list(
    central = list(analyte = "[18F]fluorodeoxyglucose", units = "%IA", specimen = "plasma", verified = TRUE),
    erythrocytes = list(analyte = "[18F]fluorodeoxyglucose", units = "%IA", specimen = "blood cell", verified = TRUE),
    brain = list(analyte = "[18F]fluorodeoxyglucose", units = "%IA", specimen = "tissue", verified = TRUE),
    brain_deep = list(analyte = "[18F]fluorodeoxyglucose", units = "%IA", specimen = "tissue", verified = TRUE),
    lung = list(analyte = "[18F]fluorodeoxyglucose", units = "%IA", specimen = "tissue", verified = TRUE),
    heart = list(analyte = "[18F]fluorodeoxyglucose", units = "%IA", specimen = "tissue", verified = TRUE),
    kidney = list(analyte = "[18F]fluorodeoxyglucose", units = "%IA", specimen = "tissue", verified = TRUE),
    liver = list(analyte = "[18F]fluorodeoxyglucose", units = "%IA", specimen = "tissue", verified = TRUE),
    liver_deep = list(analyte = "[18F]fluorodeoxyglucose", units = "%IA", specimen = "tissue", verified = TRUE),
    other = list(analyte = "[18F]fluorodeoxyglucose", units = "%IA", specimen = "tissue", verified = TRUE),
    other_deep = list(analyte = "[18F]fluorodeoxyglucose", units = "%IA", specimen = "tissue", verified = TRUE)
  )

  ini({
    # ================================================================
    # First-order transfer rate constants (1/min). Table 2, column
    # '0- to 5-year-olds'. The model tracks amounts as decay-corrected
    # %IA, so these rate constants are the primary identifiable
    # quantities (no volumes of distribution). All are held fixed to
    # the published point estimates: the SAAM II fit reported no
    # standard errors, no between-subject variability and no residual
    # error. Named by the k_<from>_<to> directional-transfer
    # convention; brain_deep / liver_deep / other_deep are the
    # slowly-exchanging ('slow') pools, which exchange only with their
    # fast organ pool (the registered <organ>_deep suffix).
    # ================================================================
    lk_central_erythrocytes <- fixed(log(5.31e-04)) ; label("Plasma to erythrocytes, k1 (1/min)")      # Table 2 '0- to 5-year-olds' k1 = 5.31E-04
    lk_erythrocytes_central <- fixed(log(6.88e+01)) ; label("Erythrocytes to plasma, k2 (1/min)")       # Table 2 '0- to 5-year-olds' k2 = 6.88E+01
    lk_central_brain        <- fixed(log(3.70e-03)) ; label("Plasma to fast brain, k3 (1/min)")         # Table 2 '0- to 5-year-olds' k3 = 3.70E-03
    lk_brain_central        <- fixed(log(1.00e-01)) ; label("Fast brain to plasma, k4 (1/min)")         # Table 2 '0- to 5-year-olds' k4 = 1.00E-01
    lk_brain_brain_deep     <- fixed(log(1.00e+00)) ; label("Fast brain to slow brain, k5 (1/min)")     # Table 2 '0- to 5-year-olds' k5 = 1.00E+00
    lk_brain_deep_brain     <- fixed(log(9.57e-04)) ; label("Slow brain to fast brain, k6 (1/min)")     # Table 2 '0- to 5-year-olds' k6 = 9.57E-04
    lk_central_lung         <- fixed(log(5.00e-06)) ; label("Plasma to lungs, k7 (1/min)")              # Table 2 '0- to 5-year-olds' k7 = 5.00E-06
    lk_lung_central         <- fixed(log(6.50e-04)) ; label("Lungs to plasma, k8 (1/min)")              # Table 2 '0- to 5-year-olds' k8 = 6.50E-04
    lk_central_heart        <- fixed(log(8.00e-07)) ; label("Plasma to heart wall, k9 (1/min)")         # Table 2 '0- to 5-year-olds' k9 = 8.00E-07
    lk_heart_central        <- fixed(log(5.50e-01)) ; label("Heart wall to plasma, k10 (1/min)")        # Table 2 '0- to 5-year-olds' k10 = 5.50E-01
    lk_central_kidney       <- fixed(log(2.75e-03)) ; label("Plasma to kidneys, k11 (1/min)")           # Table 2 '0- to 5-year-olds' k11 = 2.75E-03
    lk_kidney_central       <- fixed(log(5.50e-02)) ; label("Kidneys to plasma, k12 (1/min)")           # Table 2 '0- to 5-year-olds' k12 = 5.50E-02
    lk_central_liver        <- fixed(log(2.00e-02)) ; label("Plasma to fast liver, k13 (1/min)")        # Table 2 '0- to 5-year-olds' k13 = 2.00E-02
    lk_liver_central        <- fixed(log(3.00e+00)) ; label("Fast liver to plasma, k14 (1/min)")        # Table 2 '0- to 5-year-olds' k14 = 3.00E+00
    lk_liver_liver_deep     <- fixed(log(1.50e-03)) ; label("Fast liver to slow liver, k15 (1/min)")    # Table 2 '0- to 5-year-olds' k15 = 1.50E-03
    lk_central_other        <- fixed(log(4.20e-02)) ; label("Plasma to fast 'other' tissues, k16 (1/min)")  # Table 2 '0- to 5-year-olds' k16 = 4.20E-02
    lk_other_central        <- fixed(log(8.90e-02)) ; label("Fast 'other' tissues to plasma, k17 (1/min)")  # Table 2 '0- to 5-year-olds' k17 = 8.90E-02
    lk_other_other_deep     <- fixed(log(9.47e-03)) ; label("Fast 'other' to slow 'other', k18 (1/min)")    # Table 2 '0- to 5-year-olds' k18 = 9.47E-03
  })

  model({
    # Rate constants on the natural scale (1/min)
    k_central_erythrocytes <- exp(lk_central_erythrocytes)
    k_erythrocytes_central <- exp(lk_erythrocytes_central)
    k_central_brain        <- exp(lk_central_brain)
    k_brain_central        <- exp(lk_brain_central)
    k_brain_brain_deep     <- exp(lk_brain_brain_deep)
    k_brain_deep_brain     <- exp(lk_brain_deep_brain)
    k_central_lung         <- exp(lk_central_lung)
    k_lung_central         <- exp(lk_lung_central)
    k_central_heart        <- exp(lk_central_heart)
    k_heart_central        <- exp(lk_heart_central)
    k_central_kidney       <- exp(lk_central_kidney)
    k_kidney_central       <- exp(lk_kidney_central)
    k_central_liver        <- exp(lk_central_liver)
    k_liver_central        <- exp(lk_liver_central)
    k_liver_liver_deep     <- exp(lk_liver_liver_deep)
    k_central_other        <- exp(lk_central_other)
    k_other_central        <- exp(lk_other_central)
    k_other_other_deep     <- exp(lk_other_other_deep)

    # Closed 11-compartment system (Fig. 1; Additional file 1 ODEs). The
    # tracer is injected as an intravenous bolus into plasma (central);
    # set the dose amount to 100 to read outputs directly as %IA. The
    # slow liver and slow 'other' pools are one-way sinks (no return to
    # their fast pool), as printed in the supplement equations.
    d/dt(central) <- -(k_central_erythrocytes + k_central_brain + k_central_lung +
      k_central_heart + k_central_kidney + k_central_liver + k_central_other) * central +
      k_erythrocytes_central * erythrocytes + k_brain_central * brain +
      k_lung_central * lung + k_heart_central * heart + k_kidney_central * kidney +
      k_liver_central * liver + k_other_central * other
    d/dt(erythrocytes) <- k_central_erythrocytes * central - k_erythrocytes_central * erythrocytes
    d/dt(brain)        <- k_central_brain * central - (k_brain_central + k_brain_brain_deep) * brain +
      k_brain_deep_brain * brain_deep
    d/dt(brain_deep)   <- k_brain_brain_deep * brain - k_brain_deep_brain * brain_deep
    d/dt(lung)         <- k_central_lung * central - k_lung_central * lung
    d/dt(heart)        <- k_central_heart * central - k_heart_central * heart
    d/dt(kidney)       <- k_central_kidney * central - k_kidney_central * kidney
    d/dt(liver)        <- k_central_liver * central - (k_liver_central + k_liver_liver_deep) * liver
    d/dt(liver_deep)   <- k_liver_liver_deep * liver
    d/dt(other)        <- k_central_other * central - (k_other_central + k_other_other_deep) * other
    d/dt(other_deep)   <- k_other_other_deep * other

    # Physical decay of 18F (half-life 109.77 min, printed as 110 min in
    # Additional file 1). The ODE states are decay-corrected; multiply by
    # fdecay to obtain the measured (actual) activity that the figures and
    # the time-integrated activity coefficients (TIAC) use.
    fdecay <- exp(-log(2) * time / 110)

    # Organ outputs as DECAY-CORRECTED %IA = tissue pool(s) + blood
    # physically contained in the organ. Fractional blood volumes from
    # Table 4 ('0- to 5-year-olds'): brain 0.135, lungs 0.030, heart
    # 0.031, liver 0.098. The blood activity is split between plasma and
    # erythrocytes with plasma weight a = 0.6 for brain and lungs
    # (Additional file 1 samples 2-3); heart and liver use total blood
    # plasma+erythrocytes (samples 1 and 5). Kidneys carry no blood term
    # (sample 4). The printed brain sample equation reads
    # '(q5+q6)*0.135*(a*q1+(1-a)*q2)'; the leading operator is an
    # obvious transcription artefact for '+' (every other organ adds its
    # blood term), so it is read as an addition here.
    s_brain  <- brain + brain_deep + 0.135 * (0.6 * central + 0.4 * erythrocytes)
    s_lung   <- lung + 0.030 * (0.6 * central + 0.4 * erythrocytes)
    s_heart  <- heart + 0.031 * (central + erythrocytes)
    s_kidney <- kidney
    s_liver  <- liver + liver_deep + 0.098 * (central + erythrocytes)

    # Measured (actual) organ activity in %IA, i.e. the decay-corrected
    # signal times physical 18F decay; these are the quantities plotted in
    # Fig. 3 and integrated for the TIAC in Table 3.
    pct_brain  <- s_brain * fdecay
    pct_lung   <- s_lung * fdecay
    pct_heart  <- s_heart * fdecay
    pct_kidney <- s_kidney * fdecay
    pct_liver  <- s_liver * fdecay
  })
}
