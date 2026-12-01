phenylalanine_charbonneau_2021 <- function() {
  description <- "Phenylalanine model for absorption and metabolism in healthy subjects and patients with PKU"
  reference <- paste(
    "Charbonneau MR, Denney WS, Horvath NG, Cantarella P, Castillo MJ,",
    "Puurunen MK, Brennan AM. Development of a mechanistic model to predict",
    "synthetic biotic activity in healthy volunteers and patients with",
    "phenylketonuria. Commun Biol. 2021;4(1):898.",
    "doi:10.1038/s42003-021-02183-1.",
    sep = " "
  )
  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. analyte/specimen proposed by a local model from the
  # model description; units derived from the units block. verified = FALSE
  # means NOT checked against the source paper.
  compartmentData <- list(
    gut = list(analyte = "phenylalanine", units = NA_character_, specimen = "tissue", verified = FALSE),
    phe = list(analyte = "phenylalanine", units = NA_character_, specimen = "plasma", verified = FALSE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight in kg",
      units = "kg",
      type = "continuous"
    )
  )
  depends <- c("f_pah", "bl_phe")
  # parameters come from Table 4 in paper
  ini({
    bl_phe <- 1.18; label("Baseline Phenylalanine (Phe) concentration (mmol/L)")
    bl_gut <- 0; label("Baseline Phe in the gut (mg)")

    ka_gut <- 0.25; label("Absorption rate from gut to plasma (1/h)")
    v_npd <- 0.012; label("Rate of net protein breakdown ((mmol/L)/h)")

    vmax_pah <- 0.9; label("Maximum rate of Phe breakdown by PAH in a healthy subject ((mmol/L)/h)")
    f_pah <- 0; label("Fraction of healthy PAH activity; PKU patient = 0 to 0.02 (fraction)")
    km_pah <- 0.51; label("Michaelis-Menten constant for Phe with PAH (mmol/L)")
    kact_pah <- 0.54; label("Phe activation constant for PAH (mmol/L)")

    vmax_trans <- 0.063; label("Maximum rate of Phe breakdown by transaminase ((mmol/L)/h)")
    km_trans <- 1.37; label("Michaelis-Menten constant for Phe with transaminase (mmol/L)")

    lcl_renal <- log(5.696e-4); label("Renal clearance of Phe per body weight ((L/kg)/h)")

    vd <- 0.5; label("Body-weight normalized volume distribution of Phe (L/kg)")
  })
  model({
    # Molecular weight of Phe (g/mol)
    mw_phe <- 165.19
    # Unit conversion adjustment from Gut to Plasma concentrations (mmol/L)/mg
    f_gut_plasma <- 1/(mw_phe * vd * WT)

    v_pah <- vmax_pah*f_pah / (1 + km_pah/phe + km_pah*kact_pah/(phe^2)) # units: (mmol/L)/h
    v_trans <- vmax_trans / (1 + km_trans/phe) # units: (mmol/L)/h
    cl_renal <- exp(lcl_renal)
    v_renal <- phe * cl_renal * vd # units: (mmol/L)/h

    d/dt(gut) <- -ka_gut*gut
    d/dt(phe) <- ka_gut*gut*f_gut_plasma + v_npd - v_pah - v_trans - v_renal
    gut(0) <- bl_gut
    phe(0) <- bl_phe
    phe_umol <- phe * 1000 # units: umol/L (more commonly used in clinical laboratories)

    # The following is an augmentation of the model reported in the paper.  It
    # indicates the approximate daily Phe intake (in mg) to achieve
    # steady-state.
    daily_phe_intake <- 24 * (v_pah + v_trans + v_renal - v_npd) / f_gut_plasma
  })
}
