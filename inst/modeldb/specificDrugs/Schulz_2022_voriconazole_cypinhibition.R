Schulz_2022_voriconazole_cypinhibition <- function() {
  description <- paste(
    "In vitro (pooled human liver microsomes). Reversible inhibition of",
    "CYP2C19, CYP2C9 and CYP3A4 by voriconazole, measured on the marker",
    "reactions S-mephenytoin 4-hydroxylation (CYP2C19), diclofenac",
    "4-hydroxylation (CYP2C9) and midazolam 1-hydroxylation (CYP3A4).",
    "Each reaction is a separate fit of Michaelis-Menten kinetics with the",
    "inhibition type chosen by AIC: competitive for CYP2C19 and CYP2C9,",
    "V = Vmax / (1 + Km/S * (1 + I/Ki)), and noncompetitive for CYP3A4,",
    "V = Vmax / ((1 + Km/S) * (1 + I/Ki)). The three marker-substrate",
    "concentrations and the voriconazole (inhibitor) concentration are",
    "supplied as covariates; the three formation velocities are separate",
    "outputs. No time-dependent inhibition was found. Siblings for the two",
    "metabolites as inhibitors: Schulz_2022_voriconazoleNoxide_cypinhibition",
    "and Schulz_2022_hydroxyvoriconazole_cypinhibition.",
    sep = " "
  )

  reference <- paste(
    "Schulz J, Thomas A, Saleh A, Mikus G, Kloft C, Michelet R.",
    "Towards the Elucidation of the Pharmacokinetics of Voriconazole: A",
    "Quantitative Characterization of Its Metabolism.",
    "Pharmaceutics. 2022;14(3):477. doi:10.3390/pharmaceutics14030477.",
    "PMCID: PMC8948939. Inhibition type, Ki, Km and Vmax: Supplementary",
    "Table S4, inhibitor 'VRC' (Ki also in Section 3.5). Inhibition",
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
    CP_VORICONAZOLE_UM = list(
      description = "Voriconazole concentration added to the microsomal incubation as the inhibitor (I in Equations (10)-(12))",
      units = "uM",
      type = "continuous",
      reference_category = NULL,
      notes = "Nominal (added, total) incubation concentration. Studied at 0, 0.10, 1.0, 5.0, 10.0 and 100 uM. Set to 0 for the uninhibited reaction.",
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
    concentration_range = "Voriconazole 0-100 uM; marker substrate ranges in covariateData",
    replication = "n = 2 per substrate-inhibitor combination; competitive, noncompetitive and uncompetitive models fitted with R 'nls' and the type chosen by AIC (difference > 2)",
    disease_state = "not applicable (in vitro)",
    notes = "IC50 shift assays with a 30 min pre-incubation, with or without NADPH, showed no time-dependent inhibition (Table 3), so only reversible inhibition is modelled."
  )

  ini({
    # CYP2C19, S-mephenytoin 4-hydroxylation: competitive
    km_2c19 <- 37.0
    label("Km of S-mephenytoin 4-hydroxylation in HLM, voriconazole inhibition fit (uM)") # Table S4, CYP2C19 / VRC: KM = 37.0 (34.3-40.0) uM

    vmax_2c19 <- 36.9
    label("Vmax of S-mephenytoin 4-hydroxylation in HLM, voriconazole inhibition fit; per mg protein (pmol/min/mg)") # Table S4, CYP2C19 / VRC: Vmax = 36.9 (36.1-37.8) pmol/min/mg

    ki_2c19 <- 1.90
    label("Competitive inhibition constant of voriconazole on CYP2C19 (uM)") # Table S4 and Section 3.5, CYP2C19 / VRC: Ki = 1.90 (1.70-2.12) uM, competitive

    # CYP2C9, diclofenac 4-hydroxylation: competitive
    km_2c9 <- 5.80
    label("Km of diclofenac 4-hydroxylation in HLM, voriconazole inhibition fit (uM)") # Table S4, CYP2C9 / VRC: KM = 5.80 (5.14-6.52) uM

    vmax_2c9 <- 2159
    label("Vmax of diclofenac 4-hydroxylation in HLM, voriconazole inhibition fit; per mg protein (pmol/min/mg)") # Table S4, CYP2C9 / VRC: Vmax = 2159 (2089-2230) pmol/min/mg

    ki_2c9 <- 2.57
    label("Competitive inhibition constant of voriconazole on CYP2C9 (uM)") # Table S4 and Section 3.5, CYP2C9 / VRC: Ki = 2.57 (2.16-3.14) uM, competitive

    # CYP3A4, midazolam 1-hydroxylation: noncompetitive
    km_3a4 <- 3.52
    label("Km of midazolam 1-hydroxylation in HLM, voriconazole inhibition fit (uM)") # Table S4, CYP3A4 / VRC: KM = 3.52 (3.05-4.05) uM

    vmax_3a4 <- 527
    label("Vmax of midazolam 1-hydroxylation in HLM, voriconazole inhibition fit; per mg protein (pmol/min/mg)") # Table S4, CYP3A4 / VRC: Vmax = 527 (500-554) pmol/min/mg

    ki_3a4 <- 2.75
    label("Noncompetitive inhibition constant of voriconazole on CYP3A4 (uM)") # Table S4 and Section 3.5, CYP3A4 / VRC: Ki = 2.75 (2.35-3.22) uM, noncompetitive

    # No residual standard error is reported for any of the 'nls' fits.
    addSd_vMephenytoin4oh <- fixed(0)
    label("Additive residual SD of the 4-hydroxymephenytoin formation velocity, zero because the source reports none; per mg protein (pmol/min/mg)")

    addSd_vDiclofenac4oh <- fixed(0)
    label("Additive residual SD of the 4-hydroxydiclofenac formation velocity, zero because the source reports none; per mg protein (pmol/min/mg)")

    addSd_vMidazolam1oh <- fixed(0)
    label("Additive residual SD of the 1-hydroxymidazolam formation velocity, zero because the source reports none; per mg protein (pmol/min/mg)")
  })

  model({
    # Equation (10), competitive: the inhibitor raises the apparent Km.
    vMephenytoin4oh <- vmax_2c19 / (1 + km_2c19 / CP_SMEPHENYTOIN_UM * (1 + CP_VORICONAZOLE_UM / ki_2c19))
    vDiclofenac4oh <- vmax_2c9 / (1 + km_2c9 / CP_DICLOFENAC_UM * (1 + CP_VORICONAZOLE_UM / ki_2c9))

    # Equation (11), noncompetitive: the inhibitor lowers the apparent Vmax.
    vMidazolam1oh <- vmax_3a4 / ((1 + km_3a4 / CP_MIDAZOLAM_UM) * (1 + CP_VORICONAZOLE_UM / ki_3a4))

    vMephenytoin4oh ~ add(addSd_vMephenytoin4oh)
    vDiclofenac4oh ~ add(addSd_vDiclofenac4oh)
    vMidazolam1oh ~ add(addSd_vMidazolam1oh)
  })
}
