Taccone_2010_amikacin <- function() {
  description <- paste(
    "Two-compartment IV-infusion pharmacokinetic model for a 25 mg/kg",
    "(total body weight) amikacin loading dose in adult ICU patients with",
    "severe sepsis or septic shock during the first 24 h of treatment",
    "(Taccone 2010). Typical values are the medians of individual",
    "two-compartment WinNonlin fits (two-stage analysis); central and",
    "peripheral volumes scale linearly with total body weight (reported in",
    "L/kg), clearance is absolute. No between-subject or residual",
    "variability was estimated; the model is deterministic."
  )
  reference <- paste(
    "Taccone FS, Laterre PF, Spapen H, Dugernier T, Delattre I, Layeux B,",
    "De Backer D, Wittebole X, Wallemacq P, Vincent JL, Jacobs F (2010).",
    "Revisiting the loading dose of amikacin for patients with severe sepsis",
    "and septic shock. Crit Care 14(2):R53. doi:10.1186/cc8945.",
    sep = " "
  )
  vignette <- "Taccone_2010_amikacin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Total body weight (TBW) on the day of amikacin administration, used",
        "by the paper for the 25 mg/kg loading dose and to normalise the",
        "individual volumes (Table 2 reports Vd1 and Vd2 per kg). Scales vc",
        "and vp linearly (vc = 0.23 L/kg * WT); clearance and",
        "intercompartmental clearance are absolute. Median TBW ~70 kg (median",
        "dose 1,750 mg at 25 mg/kg)."
      ),
      source_name = "TBW"
    )
  )

  compartmentData <- list(
    central = list(analyte = "amikacin", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "amikacin", units = "mg", specimen = "serum", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 74L,
    n_studies = 1L,
    age_range = "63 +/- 13 years (mean +/- SD); adults >= 18 years",
    weight_range = "not reported; BMI 24.7 +/- 4.6 kg/m^2 (mean +/- SD), BMI > 40 excluded; median TBW ~70 kg (median dose 1,750 mg at 25 mg/kg)",
    sex_female_pct = 32.4,
    disease_state = paste(
      "Severe sepsis (n = 17) or septic shock (n = 56) in the ICU; median",
      "APACHE II 21, SOFA 8; 76% mechanically ventilated, 27% acute renal",
      "failure; chronic dialysis excluded"
    ),
    renal_function = "Cockcroft-Gault CrCl (TBW) 54 [33-86] mL/min (median [IQR]); 38 patients < 50 mL/min",
    dose_range = "Single 25 mg/kg TBW IV loading dose over 30 min (rounded to 125 mg; median 1,750 mg, range 1,125-3,000 mg)",
    regions = "Belgium (four ICUs)",
    notes = paste(
      "Open prospective multicentre study, January 2005 - June 2006 (Methods;",
      "Table 1). Serum sampled at 0, 1, 1.5, 4.5, 8 and 24 h after the start",
      "of the infusion; fluorescence polarisation immunoassay (LOQ 0.8 ug/mL)."
    )
  )

  ini({
    # Table 2, column 'All (n = 74)', medians of individual two-compartment
    # WinNonlin fits. The Vd1/Vd2 rows are labelled '(L)' but sum to the Vss
    # row (0.23 + 0.18 = 0.41 L/kg), so they are L/kg.
    lvc <- log(0.23); label("Central volume per kg total body weight (L/kg)") # Table 2 'Vd1 (central)' = 0.23
    lvp <- log(0.18); label("Peripheral volume per kg total body weight (L/kg)") # Table 2 'Vd2 (peripheral)' = 0.18
    # Table 2 'CL (ml/min/kg)' = 1.98, read as L/h (absolute): only that unit
    # reproduces the same table's AUC (Dose/CL = 1750/1.98 = 884 vs AUC0-24
    # 798; CrCl < 50: 1357 vs 1177; CrCl > 50: 501 vs 466) and its t1/2 as
    # ln(2) * Vd1 / CL (5.6, 8.7, 3.1 h vs 4.6, 7.6, 3.3 h). As printed
    # (0.119 L/h/kg) the AUC would be 210 mg*h/L.
    lcl <- log(1.98); label("Clearance (L/h)") # Table 2 'CL' = 1.98, unit read as L/h (see above)
    # Not reported. Derived: the one free value once CL, Vd1 and Vd2 are
    # fixed, solved so the typical 70-kg, 25 mg/kg profile reaches Table 2
    # 'Cmax' = 91.7 ug/mL (end of the 30-min infusion, extrapolated from the
    # distribution phase per Methods 'PK analysis').
    lq <- log(10.75); label("Intercompartmental clearance (L/h)") # derived from Table 2 'Cmax' = 91.7

    # Individual fits only (two-stage); no residual variance was reported.
    addSd <- fixed(0); label("Additive residual error; not estimated (mg/L)")
  })

  model({
    vc <- exp(lvc) * WT
    vp <- exp(lvp) * WT
    cl <- exp(lcl)
    q <- exp(lq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ add(addSd)
  })
}
