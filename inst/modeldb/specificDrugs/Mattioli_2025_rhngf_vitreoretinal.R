Mattioli_2025_rhngf_vitreoretinal <- function() {
  description <- paste(
    "QSP (ocular transport, reduced 2-compartment, calibrated).",
    "Preclinical (rabbit). Reduced vitreous-retina model of recombinant",
    "human nerve growth factor (rhNGF) after intravitreal (IVT) delivery,",
    "from Mattioli 2025 (Equations 1-2; parameters Table S2). The full-eye",
    "model is lumped to two states -- vitreous humor and retina -- with the",
    "upstream anterior barriers collapsed into a dose drop factor fB. A",
    "first-order device-release term feeds the vitreous (zero for a bolus",
    "IVT injection, where the dose instead starts in the vitreous);",
    "drug exchanges across the vitreoretinal interface at rate k (scaled by",
    "the vitreous:retina volume ratio into the retina), the vitreous clears",
    "at qv and the retina clears at R. The default parameters are the",
    "single-dose IVT free-drug calibration (Table S2, PhII_Ivt column),",
    "which reproduces the retinal uptake peak at ~72 h and the slow decline",
    "over 60 days (Figures 4D, 5). The paper also reports calibrations for a",
    "second free-drug fit, a microparticle (sustained-release) formulation",
    "and multiple-administration free drug (see the vignette). Deterministic:",
    "no IIV and no residual error. Time is in DAYS.",
    sep = " "
  )
  reference <- paste(
    "Mattioli L, et al. Human nerve growth factor delivery to the retina:",
    "Quantitative methodology and mathematical modeling in preclinical",
    "settings. PNAS Nexus. 2025;4(8):pgaf250. doi:10.1093/pnasnexus/pgaf250.",
    "PMID: 40838018. PMCID: PMC12363669. Reduced-model ODEs: main text",
    "Equations 1-2; calibrated parameters: Table S2 (phenomenological",
    "parameters of the reduced transport model).",
    sep = " "
  )
  vignette <- "Mattioli_2025_rhngf"

  paper_specific_compartments <- c("vitreous", "retina")
  paper_specific_parameters <- c(
    "clr_retina",
    "clr_vitreous",
    "dose_vitreous",
    "k_transport",
    "rel_rate"
  )

  units <- list(
    time = "day",
    dosing = "dose-normalized (default); set dose_vitreous for a bolus IVT amount",
    concentration = "1/mL (dose fraction per mL; set a real dose to get ng/mL)"
  )

  dosing <- "vitreous"

  compartmentData <- list(
    vitreous = list(
      analyte = "rhNGF, free",
      units = "1/mL",
      specimen = "vitreous",
      verified = TRUE
    ),
    retina = list(
      analyte = "rhNGF, free",
      units = "1/mL",
      specimen = "retina",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "rabbit (New Zealand White)",
    n_subjects = 54L,
    n_studies = 1L,
    disease_state = "healthy (preclinical ocular biodistribution, phase II IVT)",
    dose_range = "Single intravitreal injection of 15N-labelled rhNGF, 90 uL/eye",
    notes = paste(
      "Calibrated to in vivo rabbit IVT biodistribution (Tables S6, S8, S9;",
      "Figure 5), goodness of fit Pearson r > 0.8. Default parameters are the",
      "single-dose free-drug fit (Table S2, PhII_Ivt). The other Table S2",
      "columns (free drug qv=0.53, k=0.031, R=0.037; microparticle qv=0.76,",
      "r=0.82, k=0.02, R=7e-7; multiple-administration free drug qv=0.34,",
      "r=0.87, k=0.013, R=6e-10; all per day) are given in the vignette. The",
      "retina volume is taken as 0.07 mL from the 70 mg average retinal wet",
      "mass reported in Methods (Quantification of 15N-rhNGF), since Table S2",
      "tabulates only the lumped rate constants; the vitreous volume 1.08 mL",
      "is the rabbit value stated with Equation 3. See Errata.",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # Calibrated rate constants -- Table S2, free-drug single-dose IVT
    # (PhII_Ivt) column. Per day.
    # =====================================================================
    clr_vitreous <- fixed(0.0089)
    label("Clearance rate of drug from the vitreous, qv (1/day)")  # Table S2, q_v = 0.0089 d^-1 (free drug, PhII_Ivt)
    k_transport <- fixed(0.1396)
    label("Transport rate across the vitreous-retinal interface, k (1/day)")  # Table S2, k = 0.1396 d^-1 (free drug, PhII_Ivt)
    clr_retina <- fixed(1.3403)
    label("Clearance rate of drug from the retina, R (1/day)")  # Table S2, R = 1.3403 d^-1 (free drug, PhII_Ivt)

    # =====================================================================
    # Device release (Equation 1). Zero for a bolus IVT injection: the dose
    # then starts in the vitreous via dose_vitreous. Non-zero for a
    # sustained-release device (e.g. microparticle, Table S2 r = 0.82 d^-1).
    # =====================================================================
    rel_rate <- fixed(0)
    label("First-order device release rate, r (1/day)")  # Equation 1, r (0 for bolus IVT; Table S2 gives 0.82-0.87 d^-1 for microparticle / multiple administration)
    c0_release <- fixed(0)
    label("Loaded drug concentration in the release device, C0 (1/mL)")  # Equation 1, C0 (loaded drug concentration); 0 for a bolus

    # =====================================================================
    # Bolus input and volumes
    # =====================================================================
    dose_vitreous <- fixed(1)
    label("Dose placed in the vitreous at t=0 for a bolus IVT injection (unitless)")  # Equation 1 note: for bolus IVT the initial condition is Cv(0) = Cv0; here vitreous(0) = dose_vitreous / v_vitreous
    v_vitreous <- fixed(1.08)
    label("Volume of vitreous humor in rabbit, VV (mL)")  # Equation 3 text: VV = 1.08 mL (volume of the vitreous in rabbits)
    v_retina <- fixed(0.07)
    label("Volume of retina (mL)")  # Methods (Quantification of 15N-rhNGF): average retinal wet mass 70 mg -> ~0.07 mL (density ~1 g/mL). Enters only as the Vv/Vr ratio in Equation 2. See Errata.
  })

  model({
    # Bolus IVT initial condition (Equation 1 note). Setting state(0) here
    # overrides rxSolve(inits=); control the bolus through dose_vitreous.
    vitreous(0) <- dose_vitreous / v_vitreous

    # Vitreous (Equation 1): first-order release in, exchange with retina,
    # vitreous clearance. The release term is zero for a bolus.
    d/dt(vitreous) <- rel_rate * c0_release * exp(-rel_rate * time) -
      k_transport * (vitreous - retina) -
      clr_vitreous * vitreous

    # Retina (Equation 2): inflow from vitreous scaled by the vitreous:retina
    # volume ratio, retinal clearance.
    d/dt(retina) <- k_transport * (vitreous - retina) * (v_vitreous / v_retina) -
      clr_retina * retina

    Cc <- retina # therapeutic target: retinal concentration
    conc_vitreous <- vitreous
  })
}
