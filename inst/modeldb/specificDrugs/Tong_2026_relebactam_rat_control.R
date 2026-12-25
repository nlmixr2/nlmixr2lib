Tong_2026_relebactam_rat_control <- function() {
  description <- paste(
    "Preclinical (Sprague-Dawley rat, non-infected control).",
    "Two-compartment intravenous pharmacokinetic model for unbound relebactam",
    "in healthy male Sprague-Dawley rats given a single 30 min intravenous",
    "infusion of relebactam 22.5 mg/kg (co-administered with imipenem",
    "45 mg/kg), with peritoneal-fluid penetration described by an",
    "instantaneous-equilibrium partition coefficient Kp (Tong 2026, Table 2,",
    "'Control group', relebactam column). The peritoneal fluid is NOT a",
    "separate ODE state: the authors observed rapid equilibration without a",
    "distributional delay, so the unbound peritoneal-fluid concentration is",
    "the algebraic product Cpf = Kp x Cc (paper Eq. C_peritoneal = Xc x Kp /",
    "Vc). Parameters are the arithmetic means of six individual",
    "two-compartment fits in Phoenix WinNonlin (a standard two-stage",
    "analysis), reported as rate constants k12, k21, k10 and the central",
    "volume Vc. The canonical clearance/volume parameters are the exact",
    "algebraic images of those rate constants: cl = k10 x Vc, q = k12 x Vc,",
    "vp = k12 x Vc / k21, so the model reproduces the authors' differential",
    "equations exactly. Volumes and clearances are per kg body weight, so the",
    "dose is given in mg/kg and central/vc is mg/L. No between-animal",
    "variability or residual-error magnitude was reported by the two-stage",
    "analysis, so none is carried and the proportional residual SD is fixed",
    "at zero.",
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
  # the LC-MS/MS assay and of the Table 1 / Figure 3 concentrations. Time is in
  # minutes throughout (the infusion lasts 30 min; samples run to 270 min).
  units <- list(time = "min", dosing = "mg/kg", concentration = "mg/L")

  compartmentData <- list(
    central = list(
      analyte = "relebactam",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "relebactam",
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
      "Healthy, non-infected control rats. Animals in the vehicle-control arm",
      "received cyclophosphamide (100 mg/kg on day 1, 75 mg/kg on day 5) and",
      "an equal volume of sterile saline in place of the bacterial inoculum,",
      "so the control cohort is immunosuppressed but not infected.",
      sep = " "
    ),
    dose_range = paste(
      "Relebactam 22.5 mg/kg co-administered with imipenem 45 mg/kg as a",
      "single 30 min intravenous (tail-vein) infusion; the dose was derived",
      "from the clinical 500/250 mg dose by body-surface-area scaling",
      sep = " "
    ),
    regions = "China",
    notes = paste(
      "Unbound relebactam was monitored in plasma (jugular catheter, sampled",
      "at 15, 30, 40, 60, 90, 120, 150, 180, 210 and 270 min) and in",
      "peritoneal fluid by microdialysis (CMA 30 linear probe, collected every",
      "10 min), corrected for in vivo probe recovery (relebactam mean recovery",
      "28.6%). Plasma concentrations were converted to unbound values with a",
      "reported protein-binding of 17.2%. Non-compartmental results are in",
      "Table 1; the packaged two-compartment parameters are Table 2.",
      sep = " "
    )
  )

  ini({
    # ------------------------------------------------------------------------
    # Disposition. Tong 2026 Table 2, 'Control group', relebactam column. Each
    # row is the arithmetic mean of six individual Phoenix WinNonlin
    # two-compartment fits (a standard two-stage analysis), not a population
    # estimate. The authors' differential equations are written in the rate
    # constants k12, k21, k10 and the central volume Vc, so those four are the
    # primary parameters; the canonical clearance/volume names below are their
    # exact algebraic images:
    #   cl = k10 x Vc = 0.035 x 0.899 = 0.031465 L/min/kg
    #   vc = Vc       = 0.899 L/kg
    #   q  = k12 x Vc = 0.057 x 0.899 = 0.051243 L/min/kg
    #   vp = k12 x Vc / k21 = 0.051243 / 0.033 = 1.552818 L/kg
    # Solving in cl/vc/q/vp recovers kel = k10, k12 = q/vc and k21 = q/vp
    # exactly. For the control group these micro-constant means are close to
    # the Table 2 summary rows: vc + vp = 2.452 L/kg against the reported Vss =
    # 2.479, and cl = 0.031 against the reported CL = 0.029 L/min/kg.
    # ------------------------------------------------------------------------
    lcl <- fixed(log(0.031465))
    label("Clearance CL (L/min/kg)")
    # Derived: Table 2 'k10' 0.035 1/min x 'Vc' 0.899 L/kg = 0.031465 L/min/kg
    # (reproduces the Table 2 'CL' summary row 0.029 L/min/kg to within 8%)

    lvc <- fixed(log(0.899))
    label("Central volume of distribution Vc (L/kg)")
    # Table 2, row 'Vc' = 0.899 L/kg (SD 0.289)

    lq <- fixed(log(0.051243))
    label("Intercompartmental clearance Q (L/min/kg)")
    # Derived: Table 2 'k12' 0.057 1/min x 'Vc' 0.899 L/kg = 0.051243 L/min/kg

    lvp <- fixed(log(1.552818))
    label("Peripheral volume of distribution Vp (L/kg)")
    # Derived: 'k12' x 'Vc' / 'k21' = 0.051243 / 0.033 = 1.552818 L/kg
    # (reproduces Vss - Vc = 2.479 - 0.899 = 1.580 L/kg to within 2%)

    lkp_peritoneal_fluid <- fixed(log(0.679))
    label("Peritoneal-fluid:plasma partition coefficient Kp (unitless)")
    # Table 2, row 'Kp' = 0.679 (SD 0.257); the ratio of unbound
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
