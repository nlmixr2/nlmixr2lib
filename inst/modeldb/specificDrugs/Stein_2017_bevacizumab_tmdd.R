Stein_2017_bevacizumab_tmdd <- function() {
  description <- "TMDD (full binding). Two-compartment target-mediated drug disposition model for intravenous bevacizumab binding soluble vascular endothelial growth factor (VEGF) in serum, from the AFIR potency-metric paper of Stein and Ramakrishna 2017. Free drug, free VEGF and the bevacizumab-VEGF complex are carried explicitly (drug amounts in nmol, target and complex in nM); only free drug distributes to the peripheral compartment. Linear PK is Panoilia 2015; the target and binding parameters were hand-tuned by the authors to digitised mean data after a single 5 mg/kg dose (Elmeliegy 2015). Typical-value model with no inter-individual variability and no residual error. Siblings: modellib('Stein_2017_omalizumab_tmdd'), modellib('Stein_2017_siltuximab_tmdd')."
  reference <- paste(
    "Stein AM, Ramakrishna R. AFIR: A Dimensionless Potency Metric for",
    "Characterizing the Activity of Monoclonal Antibodies. CPT Pharmacometrics",
    "Syst Pharmacol. 2017;6(4):258-266. doi:10.1002/psp4.12169.",
    "Parameters are Table 1 and the authors' MATLAB code in Supporting",
    "Information file 4 (get_bevacizumab_elmeliegy15_steintweak_param.m,",
    "ode_iv_2cmtc_full.m)."
  )
  vignette <- "Stein_2017_afir_tmdd"
  units <- list(time = "day", dosing = "nmol", concentration = "nM")

  compartmentData <- list(
    central = list(analyte = "bevacizumab (free)", units = "nmol", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "bevacizumab (free)", units = "nmol", specimen = "tissue", verified = TRUE),
    target = list(analyte = "VEGF (free)", units = "nM", specimen = "serum", verified = TRUE),
    complex = list(analyte = "bevacizumab-VEGF complex", units = "nM", specimen = "serum", verified = TRUE)
  )

  dosing <- "central"

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    disease_state = "patients receiving bevacizumab (anti-VEGF); mean profile digitised from Elmeliegy 2015 Figure 2",
    dose_range = "single 5 mg/kg IV dose for a 70 kg adult (2333 nmol at 150 kDa) for the fitted profile; the paper's sensitivity analyses use 5 mg/kg every 2 weeks",
    notes = paste(
      "Stein 2017 is a theory paper. Linear PK (CL, Vc, Vp, Q) is taken from Panoilia 2015; the",
      "VEGF baseline (T0 = 0.002 nM), total-target plateau (0.2 nM), complex elimination and",
      "binding constants were tuned by hand to digitised mean total drug and total VEGF after one",
      "5 mg/kg dose (Figure 1b, data of Elmeliegy 2015). No individual data were fitted, so there",
      "is no IIV and no residual error; propSd is fixed(0) only so the model can be simulated."
    )
  )

  ini({
    # Drug disposition (Table 1 'Drug' rows; MATLAB code 'Table 3 from panoilia15')
    lcl <- fixed(log(0.2)); label("Linear clearance of free drug CL (L/day)") # Table 1 CL = 0.2 L/d
    lvc <- fixed(log(3.14)); label("Central volume Vc (L)") # Table 1 Vc = 3.1 L; code V1 = 3.14
    lq <- fixed(log(0.36)); label("Intercompartmental clearance Q (L/day)") # Table 1 Q = 0.36 L/d
    lvp <- fixed(log(2.36)); label("Peripheral volume Vp (L)") # Table 1 Vp = 2.4 L; code V2 = 2.36

    # Target turnover (Table 1 'Target' rows; code sets T0 = .002, Tss = .2, keDT = .07)
    lksyn <- fixed(log(0.014)); label("Zero-order VEGF synthesis rate ksyn (nM/day)") # Table 1 ksyn = 0.014 nM/d (= Ttot,ss x keDT = 0.2 x 0.07)
    lkdeg <- fixed(log(7)); label("First-order elimination rate of free VEGF keT (1/day)") # Table 1 keT = 7 1/d (= ksyn/T0 = 0.014/0.002)

    # Complex and binding (Table 1 'Complex' rows)
    lkint <- fixed(log(0.07)); label("First-order elimination rate of the drug-VEGF complex keDT (1/day)") # Table 1 keDT = 0.07 1/d
    lkoff <- fixed(log(36)); label("Dissociation rate constant koff (1/day)") # Table 1 koff = 36 1/d
    lkon <- fixed(log(2)); label("Association rate constant kon (1/(nM*day))") # Table 1 kon = 2 1/(nM d)

    # No residual error in the source (hand-tuned typical-value model).
    propSd <- fixed(0); label("Proportional residual error on total drug; ZERO - none in the source (fraction)")
  })

  model({
    cl <- exp(lcl)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)
    kel <- cl / vc # Table 1 keD = CL/Vc (0.064 1/d)
    k12 <- q / vc # Table 1 k12 = Q/Vc (0.11 1/d)
    k21 <- q / vp # Table 1 k21 = Q/Vp (0.15 1/d)

    ksyn <- exp(lksyn)
    kdeg <- exp(lkdeg)
    kint <- exp(lkint)
    koff <- exp(lkoff)
    kon <- exp(lkon)

    rbase_target <- ksyn / kdeg # T0 = ksyn/keT (Table 1 0.002 nM)
    kd <- koff / kon # Kd = koff/kon (Table 1 18 nM)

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
