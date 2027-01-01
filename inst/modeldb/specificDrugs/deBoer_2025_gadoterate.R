deBoer_2025_gadoterate <- function() {
  description <- paste(
    "Renal tracer-kinetic model of the gadolinium contrast agent gadoterate meglumine",
    "measured by dynamic contrast-enhanced MRI (MR renography) in adults with type 2",
    "diabetes. A seven-compartment chain driven by the measured aortic arterial input",
    "function (converted to plasma by an assumed haematocrit of 0.45): cortical arterial",
    "plasma, vasa recta, venous plasma, proximal tubules, loop of Henle, distal tubules and",
    "collecting ducts, each a well-mixed compartment with its own mean transit time. A",
    "glomerular extraction fraction of the cortical arterial outflow enters the tubules, a",
    "medullary fraction of the unfiltered outflow passes through the vasa recta and the rest",
    "goes straight to the venous plasma. Two outputs: the cortical tissue concentration",
    "(arterial + venous plasma + proximal + distal tubules) and the inner-medullary tissue",
    "concentration (vasa recta + loop of Henle + collecting ducts). Parameters are the",
    "group means of individual kidney fits; no between-kidney random effects or",
    "residual-error model were reported.",
    sep = " "
  )
  reference <- paste(
    "de Boer A, Harteveld AA, Pieters TT, Blankestijn PJ, Bos C, Froeling M, Joles JA,",
    "Verhaar MC, Leiner T, Sourbron SP. (2025). A method to measure renal inner medullary",
    "perfusion using MR renography. MAGMA 38(5):745-755. doi:10.1007/s10334-025-01225-7.",
    sep = " "
  )
  vignette <- "deBoer_2025_gadoterate"

  units <- list(
    time = "s",
    dosing = paste(
      "n/a (no dosing events; the kidney is driven by the measured aortic signal change",
      "CP_GADOTERATE_AU)"
    ),
    concentration = paste(
      "a.u. (MR signal change above the pre-contrast baseline, used as a linear surrogate of",
      "gadolinium concentration; the same units as CP_GADOTERATE_AU)"
    )
  )

  covariateData <- list(
    CP_GADOTERATE_AU = list(
      description = paste(
        "Arterial (descending-aorta) whole-blood MR signal change above the pre-contrast",
        "baseline after an intravenous bolus of gadoterate meglumine"
      ),
      units = "(unitless)",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying error-free regressor (the measured arterial input function), declared",
        "linear() so rxode2 interpolates linearly between acquisitions (temporal resolution",
        "1.6 s). The model converts it to plasma as CP_GADOTERATE_AU / (1 - hct) (de Boer",
        "2025 Methods, Implementation of the model: 'A hematocrit of 0.45 was assumed to",
        "convert the aorta blood concentration to plasma concentration'). 0 before contrast",
        "arrival."
      ),
      source_name = "CA(t)"
    )
  )

  paper_specific_parameters <- c(
    "perf_cortex",
    "ftubular_cortex",
    "perf_medulla",
    "mtt_renal_arterial_plasma",
    "mtt_renal_venous_plasma",
    "mtt_vasa_recta",
    "mtt_proximal_tubule",
    "mtt_loop_of_henle",
    "mtt_distal_tubule",
    "mtt_collecting_duct"
  )
  paper_specific_compartments <- c(
    "renal_arterial_plasma",
    "renal_venous_plasma",
    "vasa_recta",
    "proximal_tubule",
    "loop_of_henle",
    "distal_tubule",
    "collecting_duct"
  )

  compartmentData <- list(
    renal_arterial_plasma = list(analyte = "gadoterate", units = "a.u.", specimen = "plasma", verified = TRUE),
    vasa_recta = list(analyte = "gadoterate", units = "a.u.", specimen = "plasma", verified = TRUE),
    renal_venous_plasma = list(analyte = "gadoterate", units = "a.u.", specimen = "plasma", verified = TRUE),
    proximal_tubule = list(analyte = "gadoterate", units = "a.u.", specimen = "urine", verified = TRUE),
    loop_of_henle = list(analyte = "gadoterate", units = "a.u.", specimen = "urine", verified = TRUE),
    distal_tubule = list(analyte = "gadoterate", units = "a.u.", specimen = "urine", verified = TRUE),
    collecting_duct = list(analyte = "gadoterate", units = "a.u.", specimen = "urine", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 20,
    n_studies = 1,
    n_kidneys = 40,
    disease_state = paste(
      "Type 2 diabetes (diabetic kidney disease imaging-biomarker study iBEAt), eGFR above",
      "30 mL/min/1.73 m2"
    ),
    dose_range = paste(
      "Single intravenous bolus of gadoterate meglumine 0.05 mL/kg at 2 mL/s followed by a",
      "20 mL saline flush (a quarter of the standard dose)"
    ),
    regions = "Netherlands (one recruiting site of the iBEAt study)",
    notes = paste(
      "de Boer 2025 Methods, Patient data collection, and Results, DCE data: the first 24",
      "patients of one site were selected and 4 were excluded for inflow artefacts in the",
      "arterial input function, leaving 20 patients and 40 kidneys (Table S1). Age, weight",
      "and sex were not reported. Each kidney was fitted separately (regularised least",
      "squares, best of 100 random starts); the packaged values are the group means."
    )
  )

  ini({
    # de Boer 2025 Table 2, 'Patient data', 'Fitted value' column: groupwise mean (SD) over
    # the 40 kidney fits. The SD across kidneys is quoted in each comment and carries no
    # random effect.
    perf_cortex <- fixed(246)
    label("Cortical plasma perfusion Fcor (mL/100 mL/min)") # Table 2 'Fcor (mL/100 mL/min)' patient mean (SD) = 246 (73); also Table 3
    ftubular_cortex <- fixed(55)
    label("Tubular flow FT = EFF * Fcor, GFR per tissue volume (mL/100 mL/min)") # Table 2 'FT (mL/100 mL/min)' patient mean (SD) = 55 (21); also Table 3
    perf_medulla <- fixed(37)
    label("Inner-medullary plasma perfusion Fmed = Emed * (1 - EFF) * Fcor (mL/100 mL/min)") # Table 2 'Fmed (mL/100 mL/min)' patient mean (SD) = 37 (23); Abstract

    mtt_renal_arterial_plasma <- fixed(1.3)
    label("Mean transit time of the cortical arterial plasma compartment MTT_PA (s)") # Table 2 'MTTPA (s)' patient mean (SD) = 1.3 (1.8)
    mtt_renal_venous_plasma <- fixed(11)
    label("Mean transit time of the venous plasma compartment MTT_PV (s)") # Table 2 'MTTPV (s)' patient mean (SD) = 11 (3.9)
    mtt_vasa_recta <- fixed(140)
    label("Mean transit time of the vasa recta compartment MTT_VR (s)") # Table 2 'MTTVR (s)' patient mean (SD) = 140 (113)
    mtt_proximal_tubule <- fixed(52)
    label("Mean transit time of the proximal tubules compartment MTT_PT (s)") # Table 2 'MTTPT (s)' patient mean (SD) = 52 (19)
    mtt_loop_of_henle <- fixed(80)
    label("Mean transit time of the loop of Henle compartment MTT_LH (s)") # Table 2 'MTTLH (s)' patient mean (SD) = 80 (70)
    mtt_distal_tubule <- fixed(36)
    label("Mean transit time of the distal tubules compartment MTT_DT (s)") # Table 2 'MTTDT (s)' patient mean (SD) = 36 (53)
    mtt_collecting_duct <- fixed(30)
    label("Mean transit time of the collecting duct compartment MTT_CD (s)") # Table 2 'MTTCD (s)' patient mean (SD) = 30 (21)

    hct <- fixed(0.45)
    label("Assumed haematocrit converting aortic blood to plasma signal (fraction)") # Methods, Implementation of the model: 'A hematocrit of 0.45 was assumed'

    # No residual-error model was reported (regularised least-squares fits); zero additive
    # SDs keep the model a typical-value predictor of the two tissue curves.
    addSd_Ccortex <- fixed(0)
    label("Additive residual SD of the cortical signal; not reported (unitless)") # not reported (Methods, Implementation of the model)
    addSd_Cmedulla <- fixed(0)
    label("Additive residual SD of the inner-medullary signal; not reported (unitless)") # not reported (Methods, Implementation of the model)
  })

  model({
    linear(CP_GADOTERATE_AU)

    # Arterial plasma input, aortic blood signal divided by (1 - Hct).
    ca_plasma <- CP_GADOTERATE_AU / (1 - hct)

    # Free parameters of the paper recovered from the printed derived flows:
    # FT = EFF * Fcor (Table 2 footnote) and Fmed = Emed * (1 - EFF) * Fcor (Theory).
    ef_glomerular <- ftubular_cortex / perf_cortex
    frac_medulla <- perf_medulla / ((1 - ef_glomerular) * perf_cortex)

    # mL/100 mL/min to mL/mL/s.
    fcor <- perf_cortex / 6000

    # Each state is V_X * C_X, the compartment's contribution to the tissue concentration
    # (Eqs. 8-9). A compartment with residue exp(-t / MTT_X) is the first-order ODE
    # d(V_X C_X)/dt = inflow - V_X C_X / MTT_X, so Eqs. 1-7 (convolutions of residue and
    # propagator functions) are the solution of this chain (Supplement, Theory, Eqs. 1-7).
    out_pa <- renal_arterial_plasma / mtt_renal_arterial_plasma
    d/dt(renal_arterial_plasma) <- fcor * ca_plasma - out_pa
    d/dt(vasa_recta) <- frac_medulla * (1 - ef_glomerular) * out_pa -
      vasa_recta / mtt_vasa_recta
    d/dt(renal_venous_plasma) <- (1 - frac_medulla) * (1 - ef_glomerular) * out_pa +
      vasa_recta / mtt_vasa_recta - renal_venous_plasma / mtt_renal_venous_plasma
    d/dt(proximal_tubule) <- ef_glomerular * out_pa - proximal_tubule / mtt_proximal_tubule
    d/dt(loop_of_henle) <- proximal_tubule / mtt_proximal_tubule - loop_of_henle / mtt_loop_of_henle
    d/dt(distal_tubule) <- loop_of_henle / mtt_loop_of_henle - distal_tubule / mtt_distal_tubule
    d/dt(collecting_duct) <- distal_tubule / mtt_distal_tubule - collecting_duct / mtt_collecting_duct

    # Eq. 8: cortex = arterial plasma + venous plasma + proximal tubules + distal tubules.
    Ccortex <- renal_arterial_plasma + renal_venous_plasma + proximal_tubule + distal_tubule
    # Eq. 9: inner medulla = vasa recta + loop of Henle + collecting ducts.
    Cmedulla <- vasa_recta + loop_of_henle + collecting_duct

    Ccortex ~ add(addSd_Ccortex)
    Cmedulla ~ add(addSd_Cmedulla)
  })
}
