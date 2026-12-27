Usach_2022_nortriptyline_rat_invitro <- function() {
  description <- paste(
    "In vitro (rat full-thickness skin, Franz diffusion cell).",
    "One-compartment infinite-dose percutaneous permeation model for a 5% (m/m)",
    "nortriptyline (NT) gel applied to excised male Wistar rat skin (1.45 cm^2,",
    "37 C, 30 h). Drug enters the skin membrane at a constant zero-order rate",
    "R0 (kin, equivalent to steady-state flux Jss) and exits to the receptor",
    "chamber by first-order kinetics (kout). Cumulative mass permeated per unit",
    "area (cum_mass = QR) is obtained by mass balance (R0*t - QM), and",
    "instantaneous permeation flux is kout*QM. Fitted in NONMEM 7.3 to mean",
    "cumulative receptor amounts (n = 4 diffusion cells); no between-cell",
    "variability or residual error was reported. Companion to the in vivo",
    "intravenous (Usach_2022_nortriptyline_rat_iv) and transdermal",
    "(Usach_2022_nortriptyline_rat_transdermal) rat PK models from the same",
    "publication.",
    sep = " "
  )
  reference <- paste(
    "Usach I, Di Marco S, Diez O, Alos M, Peris JE.",
    "The Usefulness of In Vitro Percutaneous Absorption Experiments Applying",
    "the Infinite Dose Technique to Predict In Vivo Plasma Levels: Comparison",
    "of Model-Predicted and Observed Plasma Concentrations of Nortriptyline in",
    "Rats.",
    "Pharmaceutics. 2022;14(7):1457.",
    "doi:10.3390/pharmaceutics14071457.",
    "PMID: 35890351; PMCID: PMC9319520.",
    sep = " "
  )
  vignette <- "Usach_2022_nortriptyline"
  # Infinite-dose donor chamber is represented by the constant zero-order input
  # kin (R0), so no dose records are required.
  units <- list(
    time = "h",
    dosing = "none",
    amount = "ug/cm^2",
    concentration = "ug/cm^2"
  )

  covariateData <- list()

  compartmentData <- list(
    skin = list(
      analyte = "nortriptyline",
      units = "ug/cm^2",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "in vitro (rat skin, male Wistar)",
    n_subjects = 4L,
    n_studies = 1L,
    weight_range = "280-310 g",
    sex_female_pct = 0,
    disease_state = "healthy (excised full-thickness rat skin)",
    dose_range = paste(
      "0.4 mL of 5% (m/m; 50,000 ug/mL) nortriptyline HCl gel applied to",
      "1.45 cm^2 skin area in vertical Franz diffusion cells at 37 C;",
      "gel replaced with fresh gel at 9 h to maintain infinite-dose conditions."
    ),
    regions = "Spain (Valencia)",
    notes = paste(
      "Sections 2.3-2.5 and 3 (Figure 4): n = 4 diffusion cells, receptor",
      "solution 9 mL PBS pH 7.4, sampled at 3, 5, 7, 9, 24, 26, 28, and 30 h.",
      "Derived permeability coefficient Kp = R0 / CD = 0.0046 cm/h."
    )
  )

  ini({
    # Fitted to in vitro cumulative receptor data (QR, t) in NONMEM 7.3
    # (Sections 2.5 and 3, Figure 4); no IIV or residual error reported.
    lkin <- log(229)
    label("Constant zero-order input rate into rat skin R0 / Jss (ug/cm^2/h)") # Section 3, Figure 4: R0 (or Jss) = 229 +/- 13 ug/cm^2/h (value +/- SE)
    lkout <- log(0.10)
    label("First-order efflux rate constant from rat skin to receptor kout (1/h)") # Section 3, Figure 4: kout = 0.10 +/- 0.01 1/h (value +/- SE)
  })

  model({
    # 1. Individual parameters (deterministic; no IIV reported)
    kin <- exp(lkin)
    kout <- exp(lkout)

    # 2. ODE system (Equation 7: dQM/dt = R0 - kout * QM; skin(0) = 0)
    d/dt(skin) <- kin - kout * skin

    # 3. Derived permeation outputs (Equations 9 and 11)
    # Cumulative mass permeated per unit area (ug/cm^2) by mass balance QR = R0*t - QM
    cum_mass <- kin * time - skin
    # Permeation flux (ug/cm^2/h): J = kout * QM = R0 * (1 - exp(-kout * t))
    flux <- kout * skin
  })
}
