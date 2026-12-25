Tong_2026_imipenem_rat_infection <- function() {
  description <- paste(
    "Preclinical (Sprague-Dawley rat, Klebsiella pneumoniae peritonitis).",
    "Two-compartment intravenous pharmacokinetic model for unbound imipenem",
    "in male Sprague-Dawley rats with established intra-abdominal infection,",
    "given a single 30 min intravenous infusion of imipenem 45 mg/kg",
    "(co-administered with relebactam 22.5 mg/kg), with peritoneal-fluid",
    "penetration described by an instantaneous-equilibrium partition",
    "coefficient Kp (Tong 2026, Table 2, 'Infection group', imipenem column).",
    "The peritoneal fluid is NOT a separate ODE state: the authors observed",
    "rapid equilibration without a distributional delay, so the unbound",
    "peritoneal-fluid concentration is the algebraic product Cpf = Kp x Cc",
    "(paper Eq. C_peritoneal = Xc x Kp / Vc). Parameters are the arithmetic",
    "means of six individual two-compartment fits in Phoenix WinNonlin (a",
    "standard two-stage analysis), reported as rate constants k12, k21, k10",
    "and the central volume Vc. The canonical clearance/volume parameters are",
    "the exact algebraic images of those rate constants: cl = k10 x Vc, q =",
    "k12 x Vc, vp = k12 x Vc / k21, so the model reproduces the authors'",
    "differential equations exactly. Volumes and clearances are per kg body",
    "weight, so the dose is given in mg/kg and central/vc is mg/L. No",
    "between-animal variability or residual-error magnitude was reported by",
    "the two-stage analysis, so none is carried and the proportional residual",
    "SD is fixed at zero.",
    sep = " "
  )
  reference <- paste(
    "Tong X, Wang Y, Wu H, Liu Y, Wang J, Zhang J, Chen Y, Wu X, Zhang Y, Cao",
    "G, et al.",
    "Imipenem and relebactam pharmacokinetics in peritoneal fluid:",
    "microdialysis reveals infection-independent penetration.",
    "Antimicrob Agents Chemother. 2026.",
    "doi:10.1128/aac.01838-25.",
    sep = " "
  )
  vignette <- "Tong_2026_imipenem_relebactam_peritoneal"

  # Table 2 reports the central volume in L/kg and all rate constants in 1/min,
  # so the dose is carried per kg in mg/kg and central/vc is mg/L, the unit of
  # the HPLC-UV assay and of the Table 1 / Figure 2 concentrations. Time is in
  # minutes throughout (the infusion lasts 30 min; samples run to 270 min).
  units <- list(time = "min", dosing = "mg/kg", concentration = "mg/L")

  compartmentData <- list(
    central = list(
      analyte = "imipenem",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "imipenem",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "rat (Sprague-Dawley, male)",
    n_subjects = 6L,
    n_studies = 1L,
    weight_range = "220-250 g",
    sex_female_pct = 0,
    disease_state = paste(
      "Cyclophosphamide-immunosuppressed rats (100 mg/kg on day 1, 75 mg/kg",
      "on day 5) with intra-abdominal infection established by intraperitoneal",
      "inoculation of Klebsiella pneumoniae on day 6; microdialysis performed",
      "on day 7 at 24 h post-infection (bacterial burden ~5.8 x 10^5 CFU/mL).",
      "Three of nine inoculated animals died, so six formed the final cohort.",
      sep = " "
    ),
    dose_range = paste(
      "Imipenem 45 mg/kg co-administered with relebactam 22.5 mg/kg as a",
      "single 30 min intravenous (tail-vein) infusion; the dose was derived",
      "from the clinical 500/250 mg dose by body-surface-area scaling",
      sep = " "
    ),
    regions = "China",
    notes = paste(
      "Unbound imipenem was monitored in plasma (jugular catheter, sampled at",
      "15, 30, 40, 60, 90, 120, 150, 180, 210 and 270 min) and in peritoneal",
      "fluid by microdialysis (CMA 30 linear probe, collected every 10 min),",
      "corrected for in vivo probe recovery (imipenem mean recovery 35.6%).",
      "Plasma concentrations were converted to unbound values with a reported",
      "protein-binding of 20%. Non-compartmental results are in Table 1; the",
      "packaged two-compartment parameters are Table 2.",
      sep = " "
    )
  )

  ini({
    # ------------------------------------------------------------------------
    # Disposition. Tong 2026 Table 2, 'Infection group', imipenem column. Each
    # row is the arithmetic mean of six individual Phoenix WinNonlin
    # two-compartment fits (a standard two-stage analysis), not a population
    # estimate. The authors' differential equations are written in the rate
    # constants k12, k21, k10 and the central volume Vc, so those four are the
    # primary parameters; the canonical clearance/volume names below are their
    # exact algebraic images:
    #   cl = k10 x Vc = 0.046 x 0.348 = 0.016008 L/min/kg
    #   vc = Vc       = 0.348 L/kg
    #   q  = k12 x Vc = 0.142 x 0.348 = 0.049416 L/min/kg
    #   vp = k12 x Vc / k21 = 0.049416 / 0.075 = 0.658880 L/kg
    # Solving in cl/vc/q/vp recovers kel = k10, k12 = q/vc and k21 = q/vp
    # exactly, so this is the authors' model with their reported rate-constant
    # means. NOTE: for the infection cohort the two-stage means are noisy (the
    # Table 2 SDs on k12 and k21 exceed their means), so the micro-constant
    # means are NOT mutually consistent with the Table 2 summary rows: the
    # implied Vss = vc + vp = 1.007 L/kg exceeds the reported Vss = 0.620, and
    # the implied CL = 0.016 exceeds the reported CL = 0.011 L/min/kg. This is
    # the familiar two-stage mean-of-individual-fits artefact (mean of ratios
    # != ratio of means); the values are transcribed exactly as reported and
    # are not tuned. See the vignette Assumptions and deviations section.
    # ------------------------------------------------------------------------
    lcl <- fixed(log(0.016008))
    label("Clearance CL (L/min/kg)")
    # Derived: Table 2 'k10' 0.046 1/min x 'Vc' 0.348 L/kg = 0.016008 L/min/kg
    # (the Table 2 'CL' summary row is 0.011; see header note on the two-stage
    # mean artefact)

    lvc <- fixed(log(0.348))
    label("Central volume of distribution Vc (L/kg)")
    # Table 2, row 'Vc' = 0.348 L/kg (SD 0.161)

    lq <- fixed(log(0.049416))
    label("Intercompartmental clearance Q (L/min/kg)")
    # Derived: Table 2 'k12' 0.142 1/min x 'Vc' 0.348 L/kg = 0.049416 L/min/kg

    lvp <- fixed(log(0.658880))
    label("Peripheral volume of distribution Vp (L/kg)")
    # Derived: 'k12' x 'Vc' / 'k21' = 0.049416 / 0.075 = 0.658880 L/kg

    lkp_peritoneal_fluid <- fixed(log(0.333))
    label("Peritoneal-fluid:plasma partition coefficient Kp (unitless)")
    # Table 2, row 'Kp' = 0.333 (SD 0.138); the ratio of unbound
    # peritoneal-fluid to unbound plasma concentration at equilibrium

    # ------------------------------------------------------------------------
    # Residual error. The two-stage analysis reported no residual-error
    # magnitude (Table 2 gives only the between-animal mean and SD of the
    # individual fits), so the proportional SD is fixed at 0.
    # ------------------------------------------------------------------------
    propSd <- fixed(0)
    label("Proportional residual SD; not reported (fraction)")
  })

  model({
    cl <- exp(lcl)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)
    kp_peritoneal_fluid <- exp(lkp_peritoneal_fluid)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Authors' two-compartment model (Tong 2026 Eqs. dXc/dt, dXp/dt) with an
    # intravenous infusion into central. k0 (the infusion rate) enters through
    # the dosing record.
    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # mg/kg over L/kg gives mg/L. Cc is unbound plasma; Cpf is the unbound
    # peritoneal-fluid concentration at instantaneous equilibrium (Eq.
    # C_peritoneal = Xc x Kp / Vc = Kp x Cc).
    Cc <- central / vc
    Cpf <- kp_peritoneal_fluid * Cc

    Cc ~ prop(propSd)
  })
}
