Stein_2017_siltuximab_tmdd <- function() {
  description <- "TMDD (full binding). Two-compartment target-mediated drug disposition model for intravenous siltuximab binding soluble interleukin-6 (IL-6) in serum, from the AFIR potency-metric paper of Stein and Ramakrishna 2017. Free drug, free IL-6 and the siltuximab-IL-6 complex are carried explicitly (drug amounts in nmol, target and complex in nM); only free drug distributes to the peripheral compartment. Linear PK is Mayer 2015 for a 70 kg adult; the target and binding parameters were set by the authors from the literature and hand-tuned to digitised mean data after 6 mg/kg every 3 weeks (Puchalski 2010). Typical-value model with no inter-individual variability and no residual error. Siblings: modellib('Stein_2017_omalizumab_tmdd'), modellib('Stein_2017_bevacizumab_tmdd')."
  reference <- paste(
    "Stein AM, Ramakrishna R. AFIR: A Dimensionless Potency Metric for",
    "Characterizing the Activity of Monoclonal Antibodies. CPT Pharmacometrics",
    "Syst Pharmacol. 2017;6(4):258-266. doi:10.1002/psp4.12169.",
    "Parameters are Table 1 and the authors' MATLAB code in Supporting",
    "Information file 4 (get_siltuximab_mayer15_steintweak_param.m,",
    "ode_iv_2cmtc_full.m)."
  )
  vignette <- "Stein_2017_afir_tmdd"
  units <- list(time = "day", dosing = "nmol", concentration = "nM")

  compartmentData <- list(
    central = list(analyte = "siltuximab (free)", units = "nmol", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "siltuximab (free)", units = "nmol", specimen = "tissue", verified = TRUE),
    target = list(analyte = "IL-6 (free)", units = "nM", specimen = "serum", verified = TRUE),
    complex = list(analyte = "siltuximab-IL-6 complex", units = "nM", specimen = "serum", verified = TRUE)
  )

  dosing <- "central"

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    weight_median = "70 kg (fixed reference adult; Vc = 58.1 mL/kg x 70 kg)",
    disease_state = "patients receiving siltuximab (anti-IL-6); mean profile digitised from Puchalski 2010 Figure 1b and Supplementary Figure 2b",
    dose_range = "6 mg/kg IV every 3 weeks for a 70 kg adult (2800 nmol at 150 kDa) for the fitted profile; the paper's sensitivity analyses centre on 3 mg/kg every 3 weeks",
    notes = paste(
      "Stein 2017 is a theory paper. Linear PK micro-constants are Mayer 2015 Table 2 with",
      "Vc = 58.1 mL/kg scaled to 70 kg; ksyn, keT, keDT and Kd were set from the literature and the",
      "fit of Puchalski 2010 mean data, and kon (10 1/(nM d)) is stated in the code to be a guess.",
      "No individual data were fitted, so there is no IIV and no residual error; propSd is",
      "fixed(0) only so the model can be simulated."
    )
  )

  ini({
    # Drug disposition (Table 1 'Drug' rows; MATLAB code 'from Table 2 for Mayer15')
    lkel <- fixed(log(0.0584)); label("Elimination rate constant of free drug keD (1/day)") # Table 1 keD = 0.058 1/d; code keD = 0.0584
    lk12 <- fixed(log(0.138)); label("Central-to-peripheral rate constant k12 (1/day)") # Table 1 k12 = 0.14 1/d; code k12 = 0.138
    lk21 <- fixed(log(0.187)); label("Peripheral-to-central rate constant k21 (1/day)") # Table 1 k21 = 0.19 1/d; code k21 = 0.187
    lvc <- fixed(log(4.067)); label("Central volume Vc (L)") # Table 1 Vc = 4.1 L; code Vc = 58.1 mL/kg x 70 kg = 4.067 L

    # Target turnover (Table 1 'Target' rows)
    lksyn <- fixed(log(0.005)); label("Zero-order IL-6 synthesis rate ksyn (nM/day)") # Table 1 ksyn = 0.005 nM/d
    lkdeg <- fixed(log(40)); label("First-order elimination rate of free IL-6 keT (1/day)") # Table 1 keT = 40 1/d (code 40.00001)

    # Complex and binding (Table 1 'Complex' rows; code sets Kd = .02 and kon = 10)
    lkint <- fixed(log(0.03)); label("First-order elimination rate of the drug-IL-6 complex keDT (1/day)") # Table 1 keDT = 0.03 1/d
    lkoff <- fixed(log(0.2)); label("Dissociation rate constant koff (1/day)") # Table 1 koff = 0.2 1/d (= Kd x kon = 0.02 x 10)
    lkon <- fixed(log(10)); label("Association rate constant kon (1/(nM*day))") # Table 1 kon = 10 1/(nM d)

    # No residual error in the source (hand-tuned typical-value model).
    propSd <- fixed(0); label("Proportional residual error on total drug; ZERO - none in the source (fraction)")
  })

  model({
    kel <- exp(lkel)
    k12 <- exp(lk12)
    k21 <- exp(lk21)
    vc <- exp(lvc)
    cl <- kel * vc # Table 1 CL = keD x Vc (0.24 L/d)

    ksyn <- exp(lksyn)
    kdeg <- exp(lkdeg)
    kint <- exp(lkint)
    koff <- exp(lkoff)
    kon <- exp(lkon)

    rbase_target <- ksyn / kdeg # T0 = ksyn/keT (Table 1 1.2e-4 nM)
    kd <- koff / kon # Kd = koff/kon (Table 1 0.02 nM)

    target(0) <- rbase_target

    Cc_unbound <- central / vc

    # Stein 2017 Eqs 1-3 (intravenous branch), with drug in amounts as in
    # ode_iv_2cmtc_full.m; binding terms scaled by vc in the drug equation.
    d/dt(central) <- -k12 * central + k21 * peripheral1 - kel * central -
      (kon * Cc_unbound * target - koff * complex) * vc
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(target) <- ksyn - kdeg * target - kon * Cc_unbound * target + koff * complex
    d/dt(complex) <- kon * Cc_unbound * target - koff * complex - kint * complex

    target_total <- target + complex
    target_unbound <- target
    target_baseline_ratio_unbound <- target / rbase_target

    # Total drug Dtot = D + (DT) (Table 1), the measured quantity.
    Cc <- Cc_unbound + complex
    Cc ~ prop(propSd)
  })
}
