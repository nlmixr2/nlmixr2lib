Schulz_2022_voriconazole_rcyp2c19 <- function() {
  description <- paste(
    "In vitro (recombinant human CYP2C19). Michaelis-Menten enzyme-kinetic",
    "model of voriconazole N-oxidation by recombinant human CYP2C19, with",
    "the authors' conversion of the recombinant intrinsic clearance to its",
    "human-liver-microsome equivalent through intersystem extrapolation",
    "factors (ISEF) derived from the S-mephenytoin 4-hydroxylation marker",
    "reaction, by both the Vmax-ratio and the CLint-ratio definitions:",
    "v = Vmax * S / (Km + S) with Vmax per pmol of CYP and the substrate",
    "concentration S supplied as the covariate CP_VORICONAZOLE_UM.",
    "Siblings: Schulz_2022_voriconazole_rcyp2c9, _rcyp3a4 and _hlm.",
    sep = " "
  )

  reference <- paste(
    "Schulz J, Thomas A, Saleh A, Mikus G, Kloft C, Michelet R.",
    "Towards the Elucidation of the Pharmacokinetics of Voriconazole: A",
    "Quantitative Characterization of Its Metabolism.",
    "Pharmaceutics. 2022;14(3):477. doi:10.3390/pharmaceutics14030477.",
    "PMCID: PMC8948939. Voriconazole Km and Vmax: Table 1, row 'rhCYP2C19'.",
    "Marker-reaction (S-mephenytoin 4-hydroxylation) Km and Vmax in HLM and",
    "in rhCYP2C19: Supplementary Table S3. Hepatic CYP2C19 abundance:",
    "Supplementary Table S1. ISEF and HLM-equivalent clearance equations:",
    "Equations (3)-(5). Printed ISEF and extrapolated clearances used as the",
    "check: Section 3.2.",
    sep = " "
  )

  vignette <- "Schulz_2022_voriconazole_invitro"

  units <- list(
    time = "min",
    dosing = "(none; the voriconazole incubation concentration is supplied as the covariate CP_VORICONAZOLE_UM)",
    concentration = "uM (incubation concentration of voriconazole); the output vNoxide is a velocity in pmol/min/pmol CYP2C19"
  )

  covariateData <- list(
    CP_VORICONAZOLE_UM = list(
      description = "Voriconazole concentration added to the recombinant-enzyme incubation (the substrate concentration S of Equation (2))",
      units = "uM",
      type = "continuous",
      reference_category = NULL,
      notes = "Nominal (added, total) incubation concentration; Km is an apparent constant. Studied concentrations 0.5, 1, 2, 3, 4, 8, 30 and 100 uM.",
      source_name = "[S]"
    )
  )

  paper_specific_parameters <- c("km_rcyp2c19")

  population <- list(
    species = "in vitro (recombinant human CYP2C19)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    system = "Recombinant human CYP2C19 (Corning) at 5 pmol/mL (n = 3) and 15 pmol/mL (n = 6) in 50 mM TRIS-HCl, pH 7.5, with an NADPH re-generating system",
    temperature = "37 C",
    kinetic_incubation = "15 and 25 min; voriconazole N-oxide quantified by LC-MS/MS",
    concentration_range = "0.5, 1, 2, 3, 4, 8, 30 and 100 uM voriconazole",
    replication = "Figure 2C: n = 18 per concentration; Km and Vmax estimated by nonlinear least squares (R 'nls')",
    disease_state = "not applicable (in vitro)",
    notes = "Marker-reaction kinetics for the ISEF (Supplementary Section S1): HLM at 0.02 mg/mL and rhCYP2C19 at 2.5 pmol/mL, S-mephenytoin 4.58-458 uM, sampled at 15 and 25 min."
  )

  ini({
    km_rcyp2c19 <- 1.31
    label("Michaelis constant of voriconazole N-oxidation by recombinant CYP2C19 (uM)") # Table 1, rhCYP2C19: KM = 1.31 (0.862-1.75) uM

    vmax_rcyp2c19 <- 1.64
    label("Maximum velocity of voriconazole N-oxide formation by recombinant CYP2C19, per pmol CYP (pmol/min/pmol)") # Table 1, rhCYP2C19: Vmax = 1.64 (1.50-1.77) pmol/min/pmol

    # Marker reaction S-mephenytoin 4-hydroxylation, estimated in a separate
    # fit and used here only as fixed inputs to the ISEF (Equations 3-4).
    km_mr_hlm <- fixed(53.0)
    label("Km of S-mephenytoin 4-hydroxylation in pooled HLM (uM)") # Table S3, CYP2C19 HLM: KM = 53.0 uM

    vmax_mr_hlm <- fixed(44.7)
    label("Vmax of S-mephenytoin 4-hydroxylation in pooled HLM; per mg protein (pmol/min/mg)") # Table S3, CYP2C19 HLM: Vmax = 44.7 pmol/min/mg

    km_mr_rcyp <- fixed(22.1)
    label("Km of S-mephenytoin 4-hydroxylation by recombinant CYP2C19 (uM)") # Table S3, rhCYP2C19: KM = 22.1 uM

    vmax_mr_rcyp <- fixed(7.10)
    label("Vmax of S-mephenytoin 4-hydroxylation by recombinant CYP2C19, per pmol CYP (pmol/min/pmol)") # Table S3, rhCYP2C19: Vmax = 7.10 pmol/min/pmol

    abund_cyp2c19 <- fixed(11)
    label("CYP2C19 abundance in human liver microsomes; per mg protein (pmol/mg)") # Table S1: CYP2C19 = 11 pmol/mg

    addSd <- fixed(0)
    label("Additive residual SD of the N-oxide formation velocity, zero because the source reports none, per pmol CYP (pmol/min/pmol)")
  })

  model({
    # Equation (2)
    vNoxide <- vmax_rcyp2c19 * CP_VORICONAZOLE_UM / (km_rcyp2c19 + CP_VORICONAZOLE_UM)

    # Vmax/Km, uL/min/pmol CYP (Section 3.1: 1.25)
    clint_rcyp2c19 <- vmax_rcyp2c19 / km_rcyp2c19

    # Equation (3), Vmax-based ISEF (Section 3.2: 0.573)
    isef_vmax <- vmax_mr_hlm / (vmax_mr_rcyp * abund_cyp2c19)
    # Equation (4), CLint-based ISEF (Section 3.2: 0.239)
    isef_clint <- (vmax_mr_hlm / km_mr_hlm) / ((vmax_mr_rcyp / km_mr_rcyp) * abund_cyp2c19)

    # Equation (5): HLM-equivalent intrinsic clearance, uL/min/mg protein
    # (Section 3.2: 7.89 with the Vmax ISEF, 3.30 with the CLint ISEF)
    clint_hlm_isef_vmax <- isef_vmax * clint_rcyp2c19 * abund_cyp2c19
    clint_hlm_isef_clint <- isef_clint * clint_rcyp2c19 * abund_cyp2c19

    vNoxide ~ add(addSd)
  })
}
