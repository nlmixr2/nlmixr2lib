Usach_2022_nortriptyline_rat_transdermal <- function() {
  description <- paste(
    "Preclinical (rat).",
    "Three-compartment (skin, central, peripheral) finite-dose transdermal",
    "pharmacokinetic model for a 5% (m/m) nortriptyline (NT) gel applied",
    "percutaneously to male Wistar rats (0.4 mL gel = 20 mg NT over 1.39 cm^2,",
    "54 h). A finite-dose formulation depot feeds the skin compartment by",
    "first-order uptake (kin, from 54 h gel mass balance), the skin compartment",
    "delivers drug to the central plasma compartment by first-order efflux",
    "(kout, from the in vitro infinite-dose rat skin permeation fit), and",
    "systemic disposition follows a two-compartment model using distribution",
    "parameters (V1, V2, CLic) from the IV rat fit and apparent clearance",
    "(CLapp) from in vivo transdermal NCA. Deterministic forward-simulation",
    "model in NONMEM (all parameters held constant from their component",
    "determinations; no IIV or residual error reported). Companion to",
    "Usach_2022_nortriptyline_rat_invitro and Usach_2022_nortriptyline_rat_iv.",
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
  dosing <- c("depot")
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ng/mL"
  )

  covariateData <- list()

  compartmentData <- list(
    depot = list(
      analyte = "nortriptyline",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    skin = list(
      analyte = "nortriptyline",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    central = list(
      analyte = "nortriptyline",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "nortriptyline",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "rat (Wistar, male)",
    n_subjects = 5L,
    n_studies = 1L,
    weight_range = "280-310 g",
    sex_female_pct = 0,
    disease_state = "healthy",
    dose_range = paste(
      "Single percutaneous application of 0.4 mL of 5% (m/m; 50,000 ug/mL)",
      "nortriptyline HCl gel (20 mg NT) over 1.39 cm^2 shaved dorsal skin",
      "inside a sealed polypropylene cylinder for 54 h."
    ),
    regions = "Spain (Valencia)",
    notes = paste(
      "Sections 2.3, 2.6, 2.7, and 3 (Figure 3 and Figure 5): n = 5 jugular-",
      "cannulated male Wistar rats sampled at 8, 12, 24, 27, 30, 46, 48, 51,",
      "and 54 h (Figure 5 also plots a mean point at 22 h). At 54 h, 3% of",
      "initial NT remained in the gel and 5.2% in the exposed skin."
    )
  )

  ini({
    # All structural parameters were held constant in the NONMEM forward
    # simulation (Sections 2.7 and 3, Figure 3 and Figure 5):
    # kin from in vivo 54 h gel mass balance (Eq. 14), kout from the in vitro
    # infinite-dose permeation fit (Figure 4), distribution parameters from the
    # IV fit (Table 1), and CLapp from in vivo transdermal NCA (Section 3).
    lkin <- fixed(log(0.065))
    label("First-order input rate constant from gel formulation into skin kin; from 54 h gel mass balance (1/h)") # Section 3, Eq. 14: 3% NT remaining in gel at 54 h gives kin = 0.065 1/h
    lkout <- fixed(log(0.10))
    label("First-order efflux rate constant from skin to central kout; taken from in vitro fit (1/h)") # Section 3, Figure 4: in vitro infinite-dose fit kout = 0.10 +/- 0.01 1/h
    lcl <- fixed(log(3126))
    label("Apparent plasma clearance after transdermal dosing CLapp; from in vivo NCA (mL/h)") # Section 3: in vivo transdermal NCA CLapp = Dose / AUC = 3126 mL/h
    lvc <- fixed(log(488))
    label("Central compartment volume V1; taken from IV fit (mL)") # Table 1 (IV fit): V1 = 488 +/- 65 mL
    lvp <- fixed(log(1080))
    label("Peripheral compartment volume V2, derived as VT - V1; taken from IV fit (mL)") # Table 1 and Figure 3 (IV fit): VT = 1568 +/- 160 mL, V1 = 488 +/- 65 mL, V2 = VT - V1 = 1080 mL
    lq <- fixed(log(3340))
    label("Intercompartmental clearance CLic; taken from IV fit (mL/h)") # Table 1 (IV fit): CLic = 3340 +/- 933 mL/h

    # Residual error not reported in source; deterministic simulation model
    propSd <- fixed(0)
    label("Proportional residual error; not reported (fraction)") # Not reported in Usach 2022; deterministic model
  })

  model({
    # 1. Individual parameters (deterministic; no IIV reported)
    kin <- exp(lkin)
    kout <- exp(lkout)
    cl <- exp(lcl)
    vc <- exp(lvc)
    vp <- exp(lvp)
    q <- exp(lq)

    # 2. Micro-constants (Figure 3: k10 = CL/V1, k12 = CLic/V1, k21 = CLic/V2)
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 3. ODE system (Equations 12 and 13 coupled to two-compartment disposition, Figure 3)
    d/dt(depot) <- -kin * depot
    d/dt(skin) <- kin * depot - kout * skin
    d/dt(central) <- kout * skin - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 4. Observation (mg / mL * 1e6 = ng/mL)
    Cc <- 1e6 * central / vc
    Cc ~ prop(propSd)
  })
}
