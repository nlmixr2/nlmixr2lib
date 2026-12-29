Roch_2011_caspofungin_pig_shock <- function() {
  description <- paste(
    "Preclinical (pig). Two-compartment population PK model for intravenous",
    "caspofungin in anaesthetised, mechanically ventilated pigs subjected to",
    "2-hour haemorrhagic hypovolaemic shock followed by goal-directed isotonic",
    "saline fluid loading (n = 12), receiving a single 70 mg 1-hour intravenous",
    "infusion started at the beginning of resuscitation (Roch 2011).",
    "Parameterised in terms of central clearance (CL), central volume",
    "(V1 -> vc), intercompartmental clearance (Q), and peripheral volume",
    "(V2 -> vp), estimated in Monolix version 3.1 release 2 with diagonal",
    "log-normal inter-individual variability on all four parameters and",
    "proportional residual error. Terminal lung tissue concentrations measured",
    "at 4 h were analysed only by tissue-to-plasma ratio and are not modelled",
    "as a compartment. The companion normovolaemic control group is",
    "modellib('Roch_2011_caspofungin_pig_control')."
  )
  reference <- paste(
    "Roch A, Woloch C, Blayac D, Solas C, Quaranta S, Mardelle V,",
    "Castanier M, Papazian L, Sampol-Manos E (2011). Effect of fluid loading",
    "during hypovolaemic shock on caspofungin pharmacokinetic parameters in",
    "pig. Crit Care 15(5):R219. doi:10.1186/cc10455. PMID: 21933398.",
    "PMCID: PMC3334764."
  )
  vignette <- "Roch_2011_caspofungin_pig"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    central = list(
      analyte = "caspofungin",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "caspofungin",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "pig",
    n_subjects = 12L,
    n_studies = 1L,
    age_median = "4 months (all animals 4-month-old)",
    weight_range = "40 +/- 3 kg (mean +/- SD across all 28 pigs)",
    disease_state = paste(
      "Deep haemorrhagic hypovolaemic shock (blood withdrawal 39 +/- 7 mL/kg",
      "maintaining MAP 40-45 mmHg, >40% decrease in cardiac index, and",
      "SVO2 < 30% for 120 min) followed by 4-h goal-directed isotonic saline",
      "fluid resuscitation (90 +/- 17 mL/kg total) under mechanical ventilation",
      "and midazolam/fentanyl/pancuronium anaesthesia."
    ),
    dose_range = "caspofungin acetate 70 mg (diluted in 50 mL saline) as a single 1-h IV infusion into the right atrium at start of resuscitation",
    regions = "France (Marseille)",
    sampling = paste(
      "Arterial EDTA plasma sampled predose and at 15, 30, 60, 90 min and",
      "2, 3 and 4 h after infusion start (HPLC with fluorescence detection,",
      "LLOQ 0.3 ug/mL); terminal lung tissue sampled at 4 h after euthanasia",
      "(not modelled)."
    ),
    notes = paste(
      "Roch 2011 Materials and methods and Table 2: twenty-eight 4-month-old",
      "pigs (40 +/- 3 kg) were assigned to a hypovolaemic-shock group (n = 12)",
      "or a control group (n = 16); this file is the shock group. Extravascular",
      "lung water index was 9.3 +/- 1.6 mL/kg (mean +/- SD, P < 0.01 vs",
      "control). No covariates were included in the Monolix 3.1 release 2",
      "population PK model; the two groups were fitted separately. Sex and",
      "breed were not reported."
    )
  )

  ini({
    # Structural parameters -- Roch 2011 Table 2, Shock group (n = 12)
    lcl <- log(0.21); label("Central elimination clearance CL (L/h)") # Table 2, Shock 'CL (L/hour)' = 0.21 (RSE 26%)
    lvc <- log(0.96); label("Central volume of distribution V1 (L)") # Table 2, Shock 'V1 (L)' = 0.96 (RSE 45%)
    lq <- log(8.16); label("Intercompartmental clearance Q (L/h)") # Table 2, Shock 'Q (L/hour)' = 8.16 (RSE 39%, P < 0.05 vs control)
    lvp <- log(2.8); label("Peripheral volume of distribution V2 (L)") # Table 2, Shock 'V2 (L)' = 2.8 (RSE 15%, P < 0.05 vs control)

    # Inter-individual variability -- Roch 2011 Table 2, Shock group (n = 12)
    # Reported as omega (%) and converted via omega^2 = log(1 + CV^2).
    etalcl ~ log(1 + 0.25^2) # Table 2, Shock 'omega (CL) (%)' = 25 (RSE 21%); omega^2 = log(1 + 0.25^2) = 0.0606
    etalvc ~ log(1 + 0.10^2) # Table 2, Shock 'omega (V1) (%)' = 10 (RSE 37%); omega^2 = log(1 + 0.10^2) = 0.0100
    etalq ~ log(1 + 0.10^2) # Table 2, Shock 'omega (Q) (%)' = 10 (RSE 32%); omega^2 = log(1 + 0.10^2) = 0.0100
    etalvp ~ log(1 + 0.10^2) # Table 2, Shock 'omega (V2) (%)' = 10 (RSE 35%); omega^2 = log(1 + 0.10^2) = 0.0100

    # Residual variability -- Roch 2011 Table 2, Shock group (n = 12)
    propSd <- 0.28; label("Proportional residual error (fraction)") # Table 2, Shock 'sigma (%)' = 28 (RSE 13%)
  })

  model({
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Two-compartment mammillary model (Methods, 'Caspofungin pharmacokinetic
    # analysis'); dosed via 1-h IV infusion into the central compartment.
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in mg, volume in L -> central / vc in mg/L == ug/mL.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
