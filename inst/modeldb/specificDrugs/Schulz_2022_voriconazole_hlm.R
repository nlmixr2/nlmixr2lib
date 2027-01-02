Schulz_2022_voriconazole_hlm <- function() {
  description <- paste(
    "In vitro (pooled human liver microsomes). Michaelis-Menten enzyme-kinetic",
    "model of voriconazole N-oxidation, the formation of voriconazole N-oxide",
    "(the major circulating metabolite), in human liver microsomes pooled",
    "from 150 donors, with the authors' in-vitro-to-in-vivo extrapolation",
    "(IVIVE) of the microsomal intrinsic clearance to a whole-liver intrinsic",
    "clearance and, through the well-stirred liver model, to an in vivo",
    "hepatic plasma clearance. The fitted velocity is",
    "v = Vmax * S / (Km + S) with Vmax per mg of microsomal protein; the",
    "substrate concentration S is supplied as the covariate",
    "CP_VORICONAZOLE_UM. Sibling files carry the same reaction in human",
    "intestine microsomes (Schulz_2022_voriconazole_him) and in recombinant",
    "CYP2C19, CYP2C9 and CYP3A4 (Schulz_2022_voriconazole_rcyp2c19,",
    "_rcyp2c9, _rcyp3a4), and the reversible CYP inhibition by voriconazole",
    "and its two metabolites (Schulz_2022_voriconazole_cypinhibition,",
    "Schulz_2022_voriconazoleNoxide_cypinhibition,",
    "Schulz_2022_hydroxyvoriconazole_cypinhibition).",
    sep = " "
  )

  reference <- paste(
    "Schulz J, Thomas A, Saleh A, Mikus G, Kloft C, Michelet R.",
    "Towards the Elucidation of the Pharmacokinetics of Voriconazole: A",
    "Quantitative Characterization of Its Metabolism.",
    "Pharmaceutics. 2022;14(3):477. doi:10.3390/pharmaceutics14030477.",
    "PMCID: PMC8948939. Km and Vmax: Table 1, row 'HLM'. Velocity equation:",
    "Equation (2). IVIVE: Equations (7) and (8), with MPPGL, liver mass,",
    "hepatic blood flow, fraction unbound in plasma and blood-to-plasma ratio",
    "from Supplementary Table S1. Extrapolated clearances used as the check:",
    "Section 3.3.",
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
      notes = "Nominal (added, total) incubation concentration, as used by the source; no fraction unbound in the incubation was measured, so Km is an apparent (total-concentration) constant. Studied range 0.5-100 uM.",
      source_name = "[S]"
    )
  )

  paper_specific_parameters <- c("liver_mass")

  population <- list(
    species = "in vitro (pooled human liver microsomes)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    system = "Pooled human liver microsomes (Corning; 150 donors, equal sex distribution) at 0.2 mg/mL microsomal protein in 50 mM TRIS-HCl, pH 7.5, with an NADPH re-generating system",
    temperature = "37 C",
    kinetic_incubation = "10, 20 and 30 min; reaction stopped in dry-ice-cooled methanol; voriconazole N-oxide quantified by LC-MS/MS",
    concentration_range = "0.5, 2, 3, 4, 5, 8, 10, 15, 20, 30, 60 and 100 uM voriconazole",
    replication = "n = 3 per concentration and time (Figure 2A: n = 8-9 per concentration); Km and Vmax estimated by nonlinear least squares (R 'nls')",
    disease_state = "not applicable (in vitro)",
    notes = paste(
      "Linearity of N-oxide formation with time and enzyme concentration and the absence of voriconazole depletion (< 10 percent) were verified before the kinetic runs.",
      "Hydroxyvoriconazole was not formed in any microsomal or recombinant system, so only N-oxidation is characterised kinetically.",
      "Voriconazole N-oxide and hydroxyvoriconazole were stable over 60 min in HLM (no secondary metabolism)."
    )
  )

  ini({
    # Table 1, row 'HLM': KM 2.98 (2.63-3.33) uM, Vmax 26.1 (25.4-26.8) pmol/min/mg
    km_hlm <- 2.98
    label("Michaelis constant of voriconazole N-oxidation in pooled human liver microsomes (uM)") # Table 1, HLM: KM = 2.98 uM

    vmax_hlm <- 26.1
    label("Maximum velocity of voriconazole N-oxide formation in pooled human liver microsomes; per mg protein (pmol/min/mg)") # Table 1, HLM: Vmax = 26.1 pmol/min/mg

    # Physiological scaling inputs for the IVIVE, all literature values
    # adopted by the source (Supplementary Table S1).
    mppgl <- fixed(39.46)
    label("Microsomal protein per gram of liver (mg/g)") # Table S1: MPPGL = 39.46 mg/g

    liver_mass <- fixed(1561)
    label("Mean human liver mass (g)") # Table S1: liver mass = 1561 g

    q_liver <- fixed(1450)
    label("Hepatic blood flow (mL/min)") # Table S1: QH = 1450 mL/min

    fu <- fixed(0.5)
    label("Fraction of voriconazole unbound in plasma (unitless)") # Table S1: fuP = 0.5

    bpr <- fixed(1)
    label("Voriconazole blood-to-plasma concentration ratio (unitless)") # Table S1: BP = 1

    # The source fitted with unweighted 'nls' and reports no residual
    # standard error; fixed at zero so the model returns the published curve.
    addSd <- fixed(0)
    label("Additive residual SD of the N-oxide formation velocity, zero because the source reports none; per mg protein (pmol/min/mg)")
  })

  model({
    # Equation (2): Michaelis-Menten velocity of N-oxide formation.
    vNoxide <- vmax_hlm * CP_VORICONAZOLE_UM / (km_hlm + CP_VORICONAZOLE_UM)

    # Intrinsic clearance Vmax/Km. With Vmax in pmol/min/mg and Km in uM
    # (= pmol/uL) this is uL/min/mg protein (Section 3.1: 8.76).
    clint_hlm <- vmax_hlm / km_hlm

    # Equation (7): whole-liver intrinsic clearance in mL/min
    # (mg/g * g * uL/min/mg = uL/min; / 1000 -> mL/min). Section 3.3: 540.
    clint_hep_invivo <- mppgl * liver_mass * clint_hlm / 1000

    # Equation (8): well-stirred liver model, hepatic plasma clearance in
    # mL/min. Section 3.3: 227.
    clint_hep_unbound <- fu / bpr * clint_hep_invivo
    cl_hep <- q_liver * clint_hep_unbound / (q_liver + clint_hep_unbound)

    vNoxide ~ add(addSd)
  })
}
