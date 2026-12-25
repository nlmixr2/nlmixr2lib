Schulz_2022_voriconazole_rcyp3a4 <- function() {
  description <- paste(
    "In vitro (recombinant human CYP3A4). Michaelis-Menten enzyme-kinetic",
    "model of voriconazole N-oxidation by recombinant human CYP3A4, with",
    "the authors' conversion of the recombinant intrinsic clearance to its",
    "human-liver-microsome equivalent through intersystem extrapolation",
    "factors (ISEF) derived from the midazolam 1-hydroxylation marker",
    "reaction, by both the Vmax-ratio and the CLint-ratio definitions:",
    "v = Vmax * S / (Km + S) with Vmax per pmol of CYP and the substrate",
    "concentration S supplied as the covariate CP_VORICONAZOLE_UM.",
    "Siblings: Schulz_2022_voriconazole_rcyp2c19, _rcyp2c9 and _hlm.",
    sep = " "
  )

  reference <- paste(
    "Schulz J, Thomas A, Saleh A, Mikus G, Kloft C, Michelet R.",
    "Towards the Elucidation of the Pharmacokinetics of Voriconazole: A",
    "Quantitative Characterization of Its Metabolism.",
    "Pharmaceutics. 2022;14(3):477. doi:10.3390/pharmaceutics14030477.",
    "PMCID: PMC8948939. Voriconazole Km and Vmax: Table 1, row 'rhCYP3A4'.",
    "Marker-reaction (midazolam 1-hydroxylation) Km and Vmax in HLM and in",
    "rhCYP3A4: Supplementary Table S3. Hepatic CYP3A4 abundance:",
    "Supplementary Table S1. ISEF and HLM-equivalent clearance equations:",
    "Equations (3)-(5). Printed ISEF and extrapolated clearances used as the",
    "check: Section 3.2.",
    sep = " "
  )

  vignette <- "Schulz_2022_voriconazole_invitro"

  units <- list(
    time = "min",
    dosing = "(none; the voriconazole incubation concentration is supplied as the covariate CP_VORICONAZOLE_UM)",
    concentration = "uM (incubation concentration of voriconazole); the output vNoxide is a velocity in pmol/min/pmol CYP3A4"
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

  paper_specific_parameters <- c("km_rcyp3a4")

  population <- list(
    species = "in vitro (recombinant human CYP3A4)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    system = "Recombinant human CYP3A4 (Corning) at 20 pmol/mL (n = 3) and 40 pmol/mL (n = 6) in 50 mM TRIS-HCl, pH 7.5, with an NADPH re-generating system",
    temperature = "37 C",
    kinetic_incubation = "15 and 25 min; voriconazole N-oxide quantified by LC-MS/MS",
    concentration_range = "0.5, 1, 2, 3, 4, 8, 30 and 100 uM voriconazole",
    replication = "Figure 2E: n = 18 per concentration; Km and Vmax estimated by nonlinear least squares (R 'nls')",
    disease_state = "not applicable (in vitro)",
    notes = "Marker-reaction kinetics for the ISEF (Supplementary Section S1): HLM at 0.05 mg/mL and rhCYP3A4 at 12.5 and 25 pmol/mL, midazolam 0.307-30.7 uM, sampled at 7 and 12 min."
  )

  ini({
    km_rcyp3a4 <- 1.20
    label("Michaelis constant of voriconazole N-oxidation by recombinant CYP3A4 (uM)") # Table 1, rhCYP3A4: KM = 1.20 (0.830-1.58) uM

    vmax_rcyp3a4 <- 0.00893
    label("Maximum velocity of voriconazole N-oxide formation by recombinant CYP3A4, per pmol CYP (pmol/min/pmol)") # Table 1, rhCYP3A4: Vmax = 0.00893 (0.00827-0.00958) pmol/min/pmol

    # Marker reaction midazolam 1-hydroxylation, estimated in a separate fit
    # and used here only as fixed inputs to the ISEF (Equations 3-4).
    km_mr_hlm <- fixed(4.45)
    label("Km of midazolam 1-hydroxylation in pooled HLM (uM)") # Table S3, CYP3A4 HLM: KM = 4.45 uM

    vmax_mr_hlm <- fixed(559)
    label("Vmax of midazolam 1-hydroxylation in pooled HLM; per mg protein (pmol/min/mg)") # Table S3, CYP3A4 HLM: Vmax = 559 pmol/min/mg

    km_mr_rcyp <- fixed(1.96)
    label("Km of midazolam 1-hydroxylation by recombinant CYP3A4 (uM)") # Table S3, rhCYP3A4: KM = 1.96 uM

    vmax_mr_rcyp <- fixed(1.67)
    label("Vmax of midazolam 1-hydroxylation by recombinant CYP3A4, per pmol CYP (pmol/min/pmol)") # Table S3, rhCYP3A4: Vmax = 1.67 pmol/min/pmol

    abund_cyp3a4 <- fixed(93)
    label("CYP3A4 abundance in human liver microsomes; per mg protein (pmol/mg)") # Table S1: CYP3A4 = 93 pmol/mg

    addSd <- fixed(0)
    label("Additive residual SD of the N-oxide formation velocity, zero because the source reports none, per pmol CYP (pmol/min/pmol)")
  })

  model({
    # Equation (2)
    vNoxide <- vmax_rcyp3a4 * CP_VORICONAZOLE_UM / (km_rcyp3a4 + CP_VORICONAZOLE_UM)

    # Vmax/Km, uL/min/pmol CYP (Section 3.1: 0.00742)
    clint_rcyp3a4 <- vmax_rcyp3a4 / km_rcyp3a4

    # Equation (3), Vmax-based ISEF (Section 3.2: 3.60)
    isef_vmax <- vmax_mr_hlm / (vmax_mr_rcyp * abund_cyp3a4)
    # Equation (4), CLint-based ISEF (Section 3.2: 1.59)
    isef_clint <- (vmax_mr_hlm / km_mr_hlm) / ((vmax_mr_rcyp / km_mr_rcyp) * abund_cyp3a4)

    # Equation (5): HLM-equivalent intrinsic clearance, uL/min/mg protein
    # (Section 3.2: 2.48 with the Vmax ISEF, 1.10 with the CLint ISEF)
    clint_hlm_isef_vmax <- isef_vmax * clint_rcyp3a4 * abund_cyp3a4
    clint_hlm_isef_clint <- isef_clint * clint_rcyp3a4 * abund_cyp3a4

    vNoxide ~ add(addSd)
  })
}
