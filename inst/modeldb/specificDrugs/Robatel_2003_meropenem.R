Robatel_2003_meropenem <- function() {
  description <- paste(
    "Four-compartment mechanistic PK model for intravenous meropenem in",
    "critically ill adults undergoing continuous venovenous hemodiafiltration",
    "(CVVHDF): a two-compartment patient disposition model (central and",
    "peripheral systemic compartments, first-order non-circuit elimination from",
    "the central compartment) joined to the two compartments of the extracorporeal",
    "filter (blood-side and filtrate-dialysate-side), whose transfer rate",
    "constants are hemodiafiltration flows divided by the fixed filter volumes",
    "and a sieving coefficient. Fitted individually per patient in Kinetica",
    "(two-stage), so the packaged values are the reported population central",
    "tendencies and the model carries no interindividual variability or residual",
    "error. Plasma (arterial, Cc), post-filter venous plasma (Cv) and",
    "filtrate-dialysate (Cfd) concentrations are observed."
  )
  reference <- paste(
    "Robatel C, Decosterd LA, Biollaz J, Eckert P, Schaller MD, Buclin T (2003).",
    "Pharmacokinetics and Dosage Adaptation of Meropenem during Continuous",
    "Venovenous Hemodiafiltration in Critically Ill Patients.",
    "Journal of Clinical Pharmacology 43(12):1329-1340.",
    "doi:10.1177/0091270003260286."
  )
  vignette <- "Robatel_2003_meropenem"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # Paper -> canonical state names (Figure 1, four-compartment model):
  #   Z1 central compartment, volume V, concentration CA = Z1 / V -> central
  #   Z2 peripheral compartment                                   -> peripheral1
  #   Z3 filter blood-side compartment, volume Vf,
  #      concentration CV = Z3 / Vf (post-filter 'venous' plasma)  -> circuit_plasma
  #   Z4 filtrate-dialysate cartridge, volume Vc,
  #      concentration CFD = Z4 / Vc                               -> circuit_dialysate
  compartmentData <- list(
    central = list(analyte = "meropenem", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "meropenem", units = "mg", specimen = "plasma", verified = TRUE),
    circuit_plasma = list(analyte = "meropenem", units = "mg", specimen = "plasma", verified = TRUE),
    circuit_dialysate = list(analyte = "meropenem", units = "mg", specimen = "dialysate", verified = TRUE)
  )

  covariateData <- list(
    HCT = list(
      description = "Hematocrit; corrects the circuit blood flow to the plasma flow presented to the filter, QPlasma = QBlood * (1 - Ht)",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Methods, Continuous Venovenous Hemodiafiltration, and the k13 / k31",
        "definitions: the plasma flow pumped into the filter is the whole-blood",
        "pump flow corrected for hematocrit, QPlasma = QBlood * (1 - Ht). The",
        "paper carries Ht on the fraction scale in that formula; the canonical",
        "column is percent, so model() divides by 100. Table I per-patient Ht",
        "ranged 25-34 %; the cohort mean used as the default is 29 % (Table I",
        "mean of the analysed occasions)."
      ),
      source_name = "Ht"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 15L,
    n_studies = 1L,
    age_range = "48-76 years",
    weight_range = "45-100 kg",
    sex_female_pct = 33,
    race_ethnicity = "Not reported",
    disease_state = paste(
      "Critically ill intensive-care adults with acute renal failure treated by",
      "continuous venovenous hemodiafiltration (CVVHDF) and receiving meropenem",
      "for severe nosocomial or community-acquired infection (septic shock,",
      "cardiogenic shock, multiple organ failure, ARDS). Thirteen of fifteen",
      "were mechanically ventilated (Table I)."
    ),
    dose_range = paste(
      "500 or 1000 mg meropenem every 8-12 h as a 25-minute intravenous infusion;",
      "actual infused dose assayed in the infusate (509-1118 mg, Table I).",
      "At least the third dose of a constant regimen before study (Methods)."
    ),
    regions = "Lausanne University Hospital, Switzerland",
    renal_function = paste(
      "Acute renal failure on CVVHDF; serum creatinine 76-414 micromol/L.",
      "Residual renal function in 3 patients (urinary clearance 0.3-2.4 L/h),",
      "negligible in the rest (Table I, Table II)."
    ),
    notes = paste(
      "Fifteen patients; patients 3 and 9 investigated on two occasions, giving",
      "fifteen analysed patient-occasions (patient 1 occasion 1 and patients 4",
      "and 10 excluded). Mean hemodiafiltration settings (Table I, abstract):",
      "blood flow 7.1 L/h, predilution 0.5 L/h, countercurrent dialysate 1.2 L/h,",
      "pure ultrafiltration 0.13 L/h, total filtrate-dialysate 1.8 L/h. Filter:",
      "0.9 m^2 AN69 polyacrylonitrile hollow fibre (Multiflow 100, Hospal)."
    )
  )

  ini({
    # Structural primary parameters estimated per patient in Kinetica and
    # summarised across the fifteen patient-occasions in Table III. The model
    # estimated k12, k21, k10, V and the sieving coefficient SC; the circuit
    # rate constants k13, k31, k34, k40 are composites fixed by filter
    # dimensions and each patient's hemodiafiltration flows (see model()).
    # Two-stage individual fits: no population IIV or residual error was
    # reported, so the packaged model is typical-value only.
    lk12 <- log(6.11)
    label("Central-to-peripheral transfer rate constant k12 (1/h)") # Table III, 'k12' arithmetic mean = 6.11 (SD 5.70)
    lk21 <- log(2.38)
    label("Peripheral-to-central transfer rate constant k21 (1/h)") # Table III, 'k21' arithmetic mean = 2.38 (SD 1.27)
    lkel <- log(0.57)
    label("Non-circuit (renal + nonrenal) elimination rate constant k10 (1/h)") # Table III, 'k10' arithmetic mean = 0.57 (SD 0.37); CL_RNR = k10 * V
    lvc <- log(7.6)
    label("Central compartment volume V (L)") # Table III, 'V' geometric mean = 7.6 (CV 27%)
    sieving <- 0.89
    label("Meropenem sieving coefficient SC across the filter membrane, CFD/CV (unitless)") # Table III, 'SC' geometric mean = 0.89 (CV 32%)

    # Filter dimensions, fixed (Methods, Compartmental Modeling).
    v_filter <- fixed(0.066)
    label("Filter blood-side compartment volume Vf (L)") # Methods: 'volume of the filter blood compartment (Vf) is determined by the inner filter dimensions (i.e., 0.066 L)'
    v_dialysate <- fixed(0.095)
    label("Filtrate-dialysate cartridge volume Vc (L)") # Methods: 'VC is the volume of the outer filtrate-dialysate cartridge (i.e., 0.095 L)'

    # Hemodiafiltration flows, fixed by the device settings in each patient
    # (Methods). Held here at the cohort mean (Table I, abstract) and overridden
    # per scenario in the validation vignette to reproduce the paper's flow
    # sensitivity and dose-adaptation predictions.
    q_blood_circuit <- fixed(7.1)
    label("Circuit whole-blood flow QBlood (L/h)") # Abstract / Table I: mean blood flow 7.1 L/h (0.9); QPlasma = QBlood * (1 - Ht)
    q_fluid_removal <- fixed(0.13)
    label("Pure ultrafiltration (patient fluid removal) flow QUF (L/h)") # Methods / Table I: pure ultrafiltration rate mean 0.13 L/h (0.07)
    q_pre_blood_pump <- fixed(0.5)
    label("Predilution replacement fluid flow QPredilution (L/h)") # Methods / Table I: replacement predilution flow mean 0.5 L/h (0.3)
    q_dialysate <- fixed(1.2)
    label("Countercurrent dialysate flow QD (L/h)") # Methods / Table I: countercurrent dialysate flow mean 1.2 L/h (0.3)

    # No residual-error model was reported for the individual fits; carried as
    # fixed(0) so the typical-value prediction is deterministic.
    propSd <- fixed(0)
    label("Proportional residual SD, arterial plasma (fraction)") # not reported; individual Kinetica fits
    propSd_Cv <- fixed(0)
    label("Proportional residual SD, post-filter venous plasma (fraction)") # not reported; individual Kinetica fits
    propSd_Cfd <- fixed(0)
    label("Proportional residual SD, filtrate-dialysate (fraction)") # not reported; individual Kinetica fits
  })
  model({
    k12 <- exp(lk12)
    k21 <- exp(lk21)
    kel <- exp(lkel)
    vc <- exp(lvc)

    # Plasma flow into the filter, corrected for hematocrit (Methods: QPlasma =
    # QBlood * (1 - Ht)). HCT is carried as percent, so divide by 100.
    qplasma <- q_blood_circuit * (1 - HCT / 100)

    # Circuit rate constants (Methods, Compartmental Modeling). k13 central ->
    # filter blood; k31 filter blood -> central (outflow corrected for the
    # ultrafiltration leaving to the dialysate side); k34 filter blood ->
    # filtrate-dialysate (sieving-weighted); k40 filtrate-dialysate -> out.
    qfd <- q_dialysate + q_fluid_removal + q_pre_blood_pump
    k13 <- qplasma / vc
    k31 <- (qplasma - q_fluid_removal) / v_filter
    k34 <- sieving * qfd / v_filter
    k40 <- qfd / v_dialysate

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1 -
      k13 * central + k31 * circuit_plasma
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(circuit_plasma) <- k13 * central - k31 * circuit_plasma - k34 * circuit_plasma
    d/dt(circuit_dialysate) <- k34 * circuit_plasma - k40 * circuit_dialysate

    Cc <- central / vc # arterial plasma CA
    Cv <- circuit_plasma / v_filter # post-filter venous plasma CV
    Cfd <- circuit_dialysate / v_dialysate # filtrate-dialysate CFD

    Cc ~ prop(propSd)
    Cv ~ prop(propSd_Cv)
    Cfd ~ prop(propSd_Cfd)
  })
}
