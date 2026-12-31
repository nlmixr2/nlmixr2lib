Schulz_2022_voriconazoleNoxide_cypinhibition <- function() {
  description <- paste(
    "In vitro (pooled human liver microsomes). Reversible inhibition of",
    "CYP2C19, CYP2C9 and CYP3A4 by voriconazole N-oxide, the major",
    "circulating metabolite of voriconazole, measured on the marker",
    "reactions S-mephenytoin 4-hydroxylation (CYP2C19), diclofenac",
    "4-hydroxylation (CYP2C9) and midazolam 1-hydroxylation (CYP3A4).",
    "Each reaction is a separate fit of Michaelis-Menten kinetics with the",
    "inhibition type chosen by AIC: noncompetitive for CYP2C19 and CYP3A4,",
    "V = Vmax / ((1 + Km/S) * (1 + I/Ki)), and competitive for CYP2C9,",
    "V = Vmax / (1 + Km/S * (1 + I/Ki)). The three marker-substrate",
    "concentrations and the N-oxide (inhibitor) concentration are supplied",
    "as covariates; the three formation velocities are separate outputs.",
    "The CYP2C19 Ki (58.6 uM) exceeds the highest N-oxide concentration",
    "tested (34.2 uM) and the authors advise caution in its use.",
    "Siblings: Schulz_2022_voriconazole_cypinhibition and",
    "Schulz_2022_hydroxyvoriconazole_cypinhibition.",
    sep = " "
  )

  reference <- paste(
    "Schulz J, Thomas A, Saleh A, Mikus G, Kloft C, Michelet R.",
    "Towards the Elucidation of the Pharmacokinetics of Voriconazole: A",
    "Quantitative Characterization of Its Metabolism.",
    "Pharmaceutics. 2022;14(3):477. doi:10.3390/pharmaceutics14030477.",
    "PMCID: PMC8948939. Inhibition type, Ki, Km and Vmax: Supplementary",
    "Table S4, inhibitor 'NO' (Ki also in Section 3.5). Inhibition",
    "equations: Equations (10) competitive and (11) noncompetitive.",
    "IC50 values used as the cross-check: Table 3.",
    sep = " "
  )

  vignette <- "Schulz_2022_voriconazole_invitro"

  units <- list(
    time = "min",
    dosing = "(none; substrate and inhibitor incubation concentrations are supplied as covariates)",
    concentration = "uM (incubation concentrations); the outputs are metabolite formation velocities in pmol/min/mg microsomal protein"
  )

  covariateData <- list(
    CP_VORICONAZOLE_NOXIDE_UM = list(
      description = "Voriconazole N-oxide concentration added to the microsomal incubation as the inhibitor (I in Equations (10)-(12))",
      units = "uM",
      type = "continuous",
      reference_category = NULL,
      notes = "Nominal (added, total) incubation concentration. Studied at 0, 0.0958, 0.958, 3.83, 9.58 and 34.2 uM. Set to 0 for the uninhibited reaction.",
      source_name = "[I]"
    ),
    CP_SMEPHENYTOIN_UM = list(
      description = "S-mephenytoin (CYP2C19 marker substrate) concentration in the incubation",
      units = "uM",
      type = "continuous",
      reference_category = NULL,
      notes = "Studied at 9.16, 13.7, 18.3, 55.0, 91.6 and 458 uM in HLM at 0.2 mg/mL.",
      source_name = "[S]"
    ),
    CP_DICLOFENAC_UM = list(
      description = "Diclofenac (CYP2C9 marker substrate) concentration in the incubation",
      units = "uM",
      type = "continuous",
      reference_category = NULL,
      notes = "Studied at 1.69, 3.38, 4.73, 6.75, 27.0 and 169 uM in HLM at 0.08 mg/mL.",
      source_name = "[S]"
    ),
    CP_MIDAZOLAM_UM = list(
      description = "Midazolam (CYP3A4 marker substrate) concentration in the incubation",
      units = "uM",
      type = "continuous",
      reference_category = NULL,
      notes = "Studied at 0.767, 1.53, 3.07, 4.60, 9.21 and 30.7 uM in HLM at 0.05 mg/mL.",
      source_name = "[S]"
    )
  )

  paper_specific_parameters <- c(
    "ki_2c19",
    "ki_2c9"
  )

  population <- list(
    species = "in vitro (pooled human liver microsomes)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    system = "Pooled human liver microsomes (150 donors) at 0.2 (CYP2C19), 0.08 (CYP2C9) and 0.05 (CYP3A4) mg/mL protein in 50 mM TRIS-HCl, pH 7.5, with an NADPH re-generating system",
    temperature = "37 C",
    kinetic_incubation = "Marker-reaction sampling at 15 and 25 min (CYP2C19), 5 and 10 min (CYP2C9) and 7 and 12 min (CYP3A4)",
    concentration_range = "Voriconazole N-oxide 0-34.2 uM; marker substrate ranges in covariateData",
    replication = "n = 2 per substrate-inhibitor combination; competitive, noncompetitive and uncompetitive models fitted with R 'nls' and the type chosen by AIC (difference > 2)",
    disease_state = "not applicable (in vitro)",
    notes = "IC50 shift assays with a 30 min pre-incubation, with or without NADPH, showed no time-dependent inhibition (Table 3), so only reversible inhibition is modelled."
  )

  ini({
    # CYP2C19, S-mephenytoin 4-hydroxylation: noncompetitive
    km_2c19 <- 33.1
    label("Km of S-mephenytoin 4-hydroxylation in HLM, N-oxide inhibition fit (uM)") # Table S4, CYP2C19 / NO: KM = 33.1 (29.8-36.7) uM

    vmax_2c19 <- 42.4
    label("Vmax of S-mephenytoin 4-hydroxylation in HLM, N-oxide inhibition fit; per mg protein (pmol/min/mg)") # Table S4, CYP2C19 / NO: Vmax = 42.4 (40.8-44.0) pmol/min/mg

    ki_2c19 <- 58.6
    label("Noncompetitive inhibition constant of voriconazole N-oxide on CYP2C19 (uM)") # Table S4 and Section 3.5, CYP2C19 / NO: Ki = 58.6 (46.8-75.2) uM, noncompetitive

    # CYP2C9, diclofenac 4-hydroxylation: competitive
    km_2c9 <- 6.32
    label("Km of diclofenac 4-hydroxylation in HLM, N-oxide inhibition fit (uM)") # Table S4, CYP2C9 / NO: KM = 6.32 (5.60-7.13) uM

    vmax_2c9 <- 2084
    label("Vmax of diclofenac 4-hydroxylation in HLM, N-oxide inhibition fit; per mg protein (pmol/min/mg)") # Table S4, CYP2C9 / NO: Vmax = 2084 (2016-2154) pmol/min/mg

    ki_2c9 <- 5.47
    label("Competitive inhibition constant of voriconazole N-oxide on CYP2C9 (uM)") # Table S4 and Section 3.5, CYP2C9 / NO: Ki = 5.47 (4.32-7.00) uM, competitive

    # CYP3A4, midazolam 1-hydroxylation: noncompetitive
    km_3a4 <- 4.05
    label("Km of midazolam 1-hydroxylation in HLM, N-oxide inhibition fit (uM)") # Table S4, CYP3A4 / NO: KM = 4.05 (3.65-4.48) uM

    vmax_3a4 <- 505
    label("Vmax of midazolam 1-hydroxylation in HLM, N-oxide inhibition fit; per mg protein (pmol/min/mg)") # Table S4, CYP3A4 / NO: Vmax = 505 (486-525) pmol/min/mg

    ki_3a4 <- 5.24
    label("Noncompetitive inhibition constant of voriconazole N-oxide on CYP3A4 (uM)") # Table S4 and Section 3.5, CYP3A4 / NO: Ki = 5.24 (4.68-5.86) uM, noncompetitive

    addSd_vMephenytoin4oh <- fixed(0)
    label("Additive residual SD of the 4-hydroxymephenytoin formation velocity, zero because the source reports none; per mg protein (pmol/min/mg)")

    addSd_vDiclofenac4oh <- fixed(0)
    label("Additive residual SD of the 4-hydroxydiclofenac formation velocity, zero because the source reports none; per mg protein (pmol/min/mg)")

    addSd_vMidazolam1oh <- fixed(0)
    label("Additive residual SD of the 1-hydroxymidazolam formation velocity, zero because the source reports none; per mg protein (pmol/min/mg)")
  })

  model({
    # Equation (11), noncompetitive: the inhibitor lowers the apparent Vmax.
    vMephenytoin4oh <- vmax_2c19 / ((1 + km_2c19 / CP_SMEPHENYTOIN_UM) * (1 + CP_VORICONAZOLE_NOXIDE_UM / ki_2c19))

    # Equation (10), competitive: the inhibitor raises the apparent Km.
    vDiclofenac4oh <- vmax_2c9 / (1 + km_2c9 / CP_DICLOFENAC_UM * (1 + CP_VORICONAZOLE_NOXIDE_UM / ki_2c9))

    # Equation (11), noncompetitive.
    vMidazolam1oh <- vmax_3a4 / ((1 + km_3a4 / CP_MIDAZOLAM_UM) * (1 + CP_VORICONAZOLE_NOXIDE_UM / ki_3a4))

    vMephenytoin4oh ~ add(addSd_vMephenytoin4oh)
    vDiclofenac4oh ~ add(addSd_vDiclofenac4oh)
    vMidazolam1oh ~ add(addSd_vMidazolam1oh)
  })
}
