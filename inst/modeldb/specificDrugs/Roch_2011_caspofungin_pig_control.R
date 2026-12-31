Roch_2011_caspofungin_pig_control <- function() {
  description <- paste(
    "Preclinical (pig). Two-compartment population PK model for intravenous",
    "caspofungin in anaesthetised, mechanically ventilated control pigs",
    "(no haemorrhage or fluid loading; n = 16) receiving a single 70 mg",
    "1-hour intravenous infusion (Roch 2011). Parameterised in terms of",
    "central clearance (CL), central volume (V1 -> vc), intercompartmental",
    "clearance (Q), and peripheral volume (V2 -> vp), estimated in Monolix",
    "version 3.1 release 2 with diagonal log-normal inter-individual",
    "variability on all four parameters and proportional residual error.",
    "Terminal lung tissue concentrations measured at 4 h were analysed only",
    "by tissue-to-plasma ratio and are not modelled as a compartment. The",
    "companion hypovolaemic-shock and fluid-loading group is",
    "modellib('Roch_2011_caspofungin_pig_shock')."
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
    n_subjects = 16L,
    n_studies = 1L,
    age_median = "4 months (all animals 4-month-old)",
    weight_range = "40 +/- 3 kg (mean +/- SD across all 28 pigs)",
    disease_state = paste(
      "Control pigs (anaesthetised with midazolam, fentanyl and pancuronium,",
      "tracheotomised and mechanically ventilated with continuous maintenance",
      "saline 3 mL/kg/h; no haemorrhage or resuscitation fluid loading)."
    ),
    dose_range = "caspofungin acetate 70 mg (diluted in 50 mL saline) as a single 1-h IV infusion into the right atrium",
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
      "or a control group (n = 16); this file is the control group. Extravascular",
      "lung water index was 5.7 +/- 1 mL/kg (mean +/- SD). No covariates were",
      "included in the Monolix 3.1 release 2 population PK model; the two",
      "groups were fitted separately. Sex and breed were not reported."
    )
  )

  ini({
    # Structural parameters -- Roch 2011 Table 2, Control group (n = 16)
    lcl <- log(0.29); label("Central elimination clearance CL (L/h)") # Table 2, Control 'CL (L/hour)' = 0.29 (RSE 20%)
    lvc <- log(0.98); label("Central volume of distribution V1 (L)") # Table 2, Control 'V1 (L)' = 0.98 (RSE 24%)
    lq <- log(4.23); label("Intercompartmental clearance Q (L/h)") # Table 2, Control 'Q (L/hour)' = 4.23 (RSE 30%)
    lvp <- log(1.43); label("Peripheral volume of distribution V2 (L)") # Table 2, Control 'V2 (L)' = 1.43 (RSE 12%)

    # Inter-individual variability -- Roch 2011 Table 2, Control group (n = 16)
    # Reported as omega (%) and converted via omega^2 = log(1 + CV^2).
    etalcl ~ log(1 + 0.75^2) # Table 2, Control 'omega (CL) (%)' = 75 (RSE 39%); omega^2 = log(1 + 0.75^2) = 0.4463
    etalvc ~ log(1 + 0.80^2) # Table 2, Control 'omega (V1) (%)' = 80 (RSE 36%); omega^2 = log(1 + 0.80^2) = 0.4947
    etalq ~ log(1 + 0.54^2) # Table 2, Control 'omega (Q) (%)' = 54 (RSE 35%); omega^2 = log(1 + 0.54^2) = 0.2559
    etalvp ~ log(1 + 0.19^2) # Table 2, Control 'omega (V2) (%)' = 19 (RSE 34%); omega^2 = log(1 + 0.19^2) = 0.0355

    # Residual variability -- Roch 2011 Table 2, Control group (n = 16)
    propSd <- 0.34; label("Proportional residual error (fraction)") # Table 2, Control 'sigma (%)' = 34 (RSE 8%)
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
