Schulz_2022_voriconazole_him <- function() {
  description <- paste(
    "In vitro (pooled human intestine microsomes). Michaelis-Menten",
    "enzyme-kinetic model of voriconazole N-oxidation, the formation of",
    "voriconazole N-oxide, in pooled human intestine microsomes:",
    "v = Vmax * S / (Km + S) with Vmax per mg of microsomal protein and the",
    "substrate concentration S supplied as the covariate CP_VORICONAZOLE_UM.",
    "The source reports no extrapolation of the intestinal clearance to",
    "in vivo. Hepatic sibling: Schulz_2022_voriconazole_hlm.",
    sep = " "
  )

  reference <- paste(
    "Schulz J, Thomas A, Saleh A, Mikus G, Kloft C, Michelet R.",
    "Towards the Elucidation of the Pharmacokinetics of Voriconazole: A",
    "Quantitative Characterization of Its Metabolism.",
    "Pharmaceutics. 2022;14(3):477. doi:10.3390/pharmaceutics14030477.",
    "PMCID: PMC8948939. Km and Vmax: Table 1, row 'HIM'. Velocity equation:",
    "Equation (2). Intrinsic clearance used as the check: Section 3.1.",
    sep = " "
  )

  vignette <- "Schulz_2022_voriconazole_invitro"

  units <- list(
    time = "min",
    dosing = "(none; the voriconazole incubation concentration is supplied as the covariate CP_VORICONAZOLE_UM)",
    concentration = "uM (incubation concentration of voriconazole); the output vNoxide is a velocity in pmol/min/mg microsomal protein"
  )

  covariateData <- list(
    CP_VORICONAZOLE_UM = list(
      description = "Voriconazole concentration added to the microsomal incubation (the substrate concentration S of Equation (2))",
      units = "uM",
      type = "continuous",
      reference_category = NULL,
      notes = "Nominal (added, total) incubation concentration; Km is an apparent constant. Studied range 0.5-100 uM.",
      source_name = "[S]"
    )
  )

  paper_specific_parameters <- c("km_him")

  population <- list(
    species = "in vitro (pooled human intestine microsomes)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    system = "Pooled human intestine microsomes (Corning) at 0.5 mg/mL microsomal protein in 50 mM TRIS-HCl, pH 7.5, with an NADPH re-generating system",
    temperature = "37 C",
    kinetic_incubation = "5, 15 and 25 min; voriconazole N-oxide quantified by LC-MS/MS",
    concentration_range = "0.5, 1, 2, 3, 4, 5, 8, 10, 15, 30, 60 and 100 uM voriconazole",
    replication = "n = 3 per concentration and time (Figure 2B: n = 9 per concentration); Km and Vmax estimated by nonlinear least squares (R 'nls')",
    disease_state = "not applicable (in vitro)",
    notes = "The intestinal intrinsic clearance (1.52 uL/min/mg) is 5.76-fold lower than the hepatic one, which the authors attribute to the lower intestinal CYP abundances (CYP2C19 2.1, CYP2C9 11 and CYP3A4 58 pmol/mg)."
  )

  ini({
    km_him <- 2.53
    label("Michaelis constant of voriconazole N-oxidation in pooled human intestine microsomes (uM)") # Table 1, HIM: KM = 2.53 (2.15-2.92) uM

    vmax_him <- 3.85
    label("Maximum velocity of voriconazole N-oxide formation in pooled human intestine microsomes; per mg protein (pmol/min/mg)") # Table 1, HIM: Vmax = 3.85 (3.70-4.00) pmol/min/mg

    addSd <- fixed(0)
    label("Additive residual SD of the N-oxide formation velocity, zero because the source reports none; per mg protein (pmol/min/mg)")
  })

  model({
    # Equation (2)
    vNoxide <- vmax_him * CP_VORICONAZOLE_UM / (km_him + CP_VORICONAZOLE_UM)

    # Vmax/Km in uL/min/mg protein (Section 3.1: 1.52)
    clint_him <- vmax_him / km_him

    vNoxide ~ add(addSd)
  })
}
