Stein_2017_omalizumab_tmdd <- function() {
  description <- "TMDD (full binding). One-compartment target-mediated drug disposition model for subcutaneous omalizumab binding soluble immunoglobulin E (IgE) in serum, from the AFIR potency-metric paper of Stein and Ramakrishna 2017. Free drug, free IgE and the omalizumab-IgE complex are carried explicitly (drug amounts in nmol, target and complex in nM). The parameters were hand-tuned by the authors to digitised mean data after a single 90 mg dose (Meno-Tetang 2005), so the model is a typical-value description with no inter-individual variability and no residual error. Siblings: modellib('Stein_2017_bevacizumab_tmdd'), modellib('Stein_2017_siltuximab_tmdd')."
  reference <- paste(
    "Stein AM, Ramakrishna R. AFIR: A Dimensionless Potency Metric for",
    "Characterizing the Activity of Monoclonal Antibodies. CPT Pharmacometrics",
    "Syst Pharmacol. 2017;6(4):258-266. doi:10.1002/psp4.12169.",
    "Parameters are Table 1 and the authors' MATLAB code in Supporting",
    "Information file 4 (get_omalizumab_meno05_fig5a_param.m, ode_sc_1cmt_full.m)."
  )
  vignette <- "Stein_2017_afir_tmdd"
  units <- list(time = "day", dosing = "nmol", concentration = "nM")

  compartmentData <- list(
    depot = list(analyte = "omalizumab", units = "nmol", specimen = "administration site", verified = TRUE),
    central = list(analyte = "omalizumab (free)", units = "nmol", specimen = "serum", verified = TRUE),
    target = list(analyte = "IgE (free)", units = "nM", specimen = "serum", verified = TRUE),
    complex = list(analyte = "omalizumab-IgE complex", units = "nM", specimen = "serum", verified = TRUE)
  )

  dosing <- "depot"

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    disease_state = "subjects receiving omalizumab (anti-IgE); mean profile digitised from Meno-Tetang 2005 Figure 5a",
    dose_range = "single 90 mg subcutaneous dose (600 nmol at 150 kDa) for the fitted profile; the paper's sensitivity analyses use 150 mg every 4 weeks",
    notes = paste(
      "Stein 2017 is a theory paper. The Table 1 omalizumab parameters were tuned by hand so that",
      "the model reproduced digitised mean total drug, total IgE and free IgE after one 90 mg SC dose",
      "(Figure 1a, data of Meno-Tetang 2005), and are stated to differ slightly from published",
      "population estimates. No individual data were fitted, so there is no IIV and no residual",
      "error; propSd is fixed(0) only so the model can be simulated."
    )
  )

  ini({
    # Drug disposition (Table 1 'Drug' rows; MATLAB get_omalizumab_meno05_fig5a_param.m)
    lka <- fixed(log(0.35)); label("Subcutaneous absorption rate constant ka (1/day)") # Table 1 ka = 0.35 1/d
    lfdepot <- fixed(log(0.42)); label("Subcutaneous bioavailability F (fraction)") # Table 1 F = 0.42
    lcl <- fixed(log(0.015)); label("Linear clearance of free drug CL = keD * Vc (L/day)") # Table 1 CL = 0.015 L/d (keD = 0.005 1/d x Vc = 3 L)
    lvc <- fixed(log(3)); label("Central volume Vc (L)") # Table 1 Vc = 3 L

    # Target turnover (Table 1 'Target' rows)
    lksyn <- fixed(log(1.4)); label("Zero-order IgE synthesis rate ksyn (nM/day)") # Table 1 ksyn = 1.4 nM/d
    lkdeg <- fixed(log(0.9333)); label("First-order elimination rate of free IgE keT (1/day)") # Table 1 keT = 0.93 1/d; code keT = .9333 (T0 = ksyn/keT = 1.5 nM)

    # Complex and binding (Table 1 'Complex' rows)
    lkint <- fixed(log(0.2)); label("First-order elimination rate of the drug-IgE complex keDT (1/day)") # Table 1 keDT = 0.2 1/d
    lkoff <- fixed(log(23.3)); label("Dissociation rate constant koff (1/day)") # Table 1 koff = 23 1/d; code koff = 23.3 (Kd = 2.33 nM, Table 1 2.3)
    lkon <- fixed(log(10)); label("Association rate constant kon (1/(nM*day))") # Table 1 kon = 10 1/(nM d)

    # No residual error in the source (hand-tuned typical-value model).
    propSd <- fixed(0); label("Proportional residual error on total drug; ZERO - none in the source (fraction)")
  })

  model({
    ka <- exp(lka)
    fdepot <- exp(lfdepot)
    cl <- exp(lcl)
    vc <- exp(lvc)
    kel <- cl / vc

    ksyn <- exp(lksyn)
    kdeg <- exp(lkdeg)
    kint <- exp(lkint)
    koff <- exp(lkoff)
    kon <- exp(lkon)

    # Derived Table 1 quantities
    rbase_target <- ksyn / kdeg # T0 = ksyn/keT (Table 1 1.5 nM)
    kd <- koff / kon # Kd = koff/kon (Table 1 2.3 nM)

    target(0) <- rbase_target

    # Free drug concentration in serum (nM); central is an amount in nmol.
    Cc_unbound <- central / vc

    # Stein 2017 Eqs 1-3, written with the drug in amounts (as in ode_sc_1cmt_full.m)
    # and the target and complex in concentrations; binding terms are scaled by vc
    # in the drug equation.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - (kon * Cc_unbound * target - koff * complex) * vc
    d/dt(target) <- ksyn - kdeg * target - kon * Cc_unbound * target + koff * complex
    d/dt(complex) <- kon * Cc_unbound * target - koff * complex - kint * complex

    f(depot) <- fdepot

    # Outputs (Table 1 'Conc' rows): total drug Dtot = D + (DT), total target
    # Ttot = T + (DT), free target T, and the free-target ratio T/T0.
    target_total <- target + complex
    target_unbound <- target
    target_baseline_ratio_unbound <- target / rbase_target

    Cc <- Cc_unbound + complex
    Cc ~ prop(propSd)
  })
}
