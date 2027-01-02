Georgiou_2017_gadoxetate <- function() {
  description <- paste(
    "Hepatic dynamic contrast-enhanced MRI (DCE-MRI) tracer-kinetic model of the",
    "hepatobiliary contrast agent gadoxetate (gadolinium ethoxybenzyl",
    "diethylenetriamine pentaacetic acid, Gd-EOB-DTPA) in healthy volunteers. A",
    "dual-input two-compartment uptake-and-efflux model (an extension of the Sourbron",
    "uptake model) driven by two measured time-varying blood forcing functions: the",
    "arterial (abdominal-aorta) and hepatic portal-vein gadoxetate concentrations,",
    "weighted by the arterial supply fraction fha and converted to plasma by the",
    "assumed haematocrit. The liver parenchyma is split into an extracellular space",
    "(vascular plus interstitial, lumped as liver_ecs, volume fraction few_liver) and",
    "an intracellular hepatocyte space (liver, volume fraction 1 - few_liver).",
    "Gadoxetate enters the extracellular space at plasma flow fp_liver, is taken up",
    "unidirectionally into hepatocytes at rate ki_liver (combining the sinusoidal",
    "OATP1B1/1B3 and NTCP uptake transporters), and is effluxed from hepatocytes into",
    "bile at rate kef_liver (the canalicular MRP2 transporter). The observed whole-liver",
    "concentration Cc is the volume-weighted sum of the two spaces. Deterministic",
    "mean-parameter model: parameters are the group means of individual least-squares",
    "fits over eight healthy volunteers (two visits, 50-minute acquisition); no",
    "between-subject random effects or statistical residual-error model were reported.",
    sep = " "
  )
  reference <- paste(
    "Georgiou L, Penny J, Nicholls G, Woodhouse N, Ble FX, Hubbard Cristinacce PL,",
    "Naish JH. Quantitative Assessment of Liver Function Using Gadoxetate-Enhanced",
    "Magnetic Resonance Imaging: Monitoring Transporter-Mediated Processes in Healthy",
    "Volunteers. Invest Radiol. 2017;52(2):111-119. doi:10.1097/RLI.0000000000000316.",
    sep = " "
  )
  vignette <- "Georgiou_2017_gadoxetate"
  # `liver_ecs` is the paper's lumped extracellular space (vascular plasma plus
  # interstitium, concentration ce); `liver` is the intracellular hepatocyte space
  # (concentration ci). Both states are tracer concentrations, not amounts.
  paper_specific_compartments <- c("liver_ecs")
  paper_specific_parameters <- c(
    "fp_liver",
    "ki_liver",
    "kef_liver"
  )
  units <- list(
    time = "min",
    dosing = paste(
      "n/a (no dosing event; hepatic uptake is driven by the measured arterial",
      "CP_GADOXETATE_MM and portal-vein CPORTAL_GADOXETATE_MM forcing functions)",
      sep = " "
    ),
    concentration = "mmol/L (gadoxetate concentration from the MR signal via T1 relaxivity)"
  )
  compartmentData <- list(
    liver_ecs = list(
      analyte = "gadoxetate",
      units = "mmol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    liver = list(
      analyte = "gadoxetate",
      units = "mmol/L",
      specimen = "tissue",
      verified = TRUE
    )
  )
  covariateData <- list(
    CP_GADOXETATE_MM = list(
      description = paste(
        "Arterial (abdominal-aorta ROI) whole-blood gadoxetate concentration",
        "(arterial input forcing function)",
        sep = " "
      ),
      units = "mmol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying error-free regressor declared linear() so rxode2 interpolates",
        "linearly between the 6.2 s dynamic frames. Georgiou 2017: the arterial input",
        "function was taken from an aorta ROI; a population-average AIF from 16",
        "individual curves was used. The model converts it to plasma as",
        "CP_GADOXETATE_MM / (1 - hct) (Supplement Eq. 5). Supply the raw aortic",
        "whole-blood concentration starting at 0 before contrast arrival. Because the",
        "model equations are linear and homogeneous in concentration, any",
        "self-consistent concentration unit yields identical rate constants.",
        sep = " "
      ),
      source_name = "ca(t)"
    ),
    CPORTAL_GADOXETATE_MM = list(
      description = paste(
        "Hepatic portal-vein whole-blood gadoxetate concentration",
        "(venous input forcing function)",
        sep = " "
      ),
      units = "mmol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying error-free regressor declared linear() so rxode2 interpolates",
        "linearly between the 6.2 s dynamic frames. Georgiou 2017: the venous input",
        "function was taken from a hepatic portal-vein ROI; a population-average VIF",
        "from 12 individual curves was used because breathing motion made a per-subject",
        "curve hard to obtain. Supply in the same concentration unit as",
        "CP_GADOXETATE_MM, starting at 0 before contrast arrival.",
        sep = " "
      ),
      source_name = "cv(t)"
    )
  )
  population <- list(
    species = "human",
    n_subjects = 8L,
    n_studies = 1L,
    n_visits = 2L,
    age_range = "18-29 years (5 men mean 25 y; 3 women mean 20 y)",
    sex_female_pct = 37.5,
    disease_state = "healthy volunteers with no history of renal or hepatic impairment",
    dose_range = paste(
      "Single intravenous bolus of gadoxetate (Primovist) 0.025 mmol/kg (0.1 mL/kg)",
      "at 2 mL/s, flushed with 20 mL saline; 50-minute dynamic acquisition at 6.2 s",
      "resolution on a 1.5 T scanner",
      sep = " "
    ),
    regions = "United Kingdom",
    notes = paste(
      "Ten volunteers recruited; eight completed both visits and were analysed. Each",
      "liver concentration-time series was fitted individually by least squares",
      "(Matlab) over the full 50-minute acquisition; the packaged values are the",
      "Table 1 group means over the eight volunteers and two visits. Haematocrit was",
      "assumed 0.45 for all participants; the intracellular volume fraction was taken",
      "as 1 - few_liver.",
      sep = " "
    )
  )
  ini({
    # Georgiou 2017 Table 1 'Estimated Tracer Kinetic Parameters ... for a 50-Minute
    # Acquisition Time' (Mean +/- sigma over 8 volunteers x 2 visits). Each series was
    # fitted individually by least squares; the group means are held constant here with
    # no random effects, and the printed spread is quoted in each comment.
    fp_liver <- fixed(1.00)
    label("Total plasma flow Fp per mL liver (mL/min/mL)") # Table 1 'Fp, mL/min per mL' Mean +/- sigma = 1.00 +/- 0.26
    few_liver <- fixed(0.20)
    label("Liver extracellular space volume fraction vecs (mL/mL)") # Table 1 'vecs, mL/mL' Mean +/- sigma = 0.20 +/- 0.05
    ki_liver <- fixed(0.22)
    label("Hepatocyte uptake rate ki into intracellular space (1/min)") # Table 1 'ki, /min' Mean +/- sigma = 0.22 +/- 0.05
    kef_liver <- fixed(0.017)
    label("Hepatocyte-to-bile efflux rate kef (1/min)") # Table 1 'kef, /min' Mean +/- sigma = 0.017 +/- 0.006
    f_hepatic_artery <- fixed(0.17)
    label("Hepatic arterial supply fraction fa of the dual input (fraction)") # Table 1 'fa' Mean +/- sigma = 0.17 +/- 0.12
    hct <- fixed(0.45)
    label("Assumed haematocrit converting blood to plasma concentration (fraction)") # Methods, Tracer Kinetic Model: 'hematocrit (Hct) was assumed to be 0.45 for all participants'

    # No statistical residual-error model was reported (least-squares fit of each
    # concentration-time series). A zero additive SD keeps the model a typical-value
    # predictor of the liver gadoxetate concentration.
    addSd <- fixed(0)
    label("Additive residual SD of the liver concentration; not reported (mmol/L)") # not reported (least-squares fit, Data Analysis)
  })
  model({
    # Measured arterial (aorta ROI) and portal-vein blood gadoxetate curves, linearly
    # interpolated between the 6.2 s dynamic MRI frames.
    linear(CP_GADOXETATE_MM)
    linear(CPORTAL_GADOXETATE_MM)

    # Hepatocyte intracellular volume fraction is the remainder of the parenchyma
    # (Methods: vi estimated as 1 - vecs).
    fint_liver <- 1 - few_liver

    # Dual blood input converted to plasma (Supplement Eq. 5):
    # cp(t) = (fa * ca(t) + (1 - fa) * cv(t)) / (1 - Hct).
    cp_in <- (f_hepatic_artery * CP_GADOXETATE_MM + (1 - f_hepatic_artery) * CPORTAL_GADOXETATE_MM) / (1 - hct)

    # Supplement Eq. 2: extracellular space, vecs * dce/dt = Fp*cp - Fp*ce - ki*ce.
    d/dt(liver_ecs) <- (fp_liver * cp_in - fp_liver * liver_ecs - ki_liver * liver_ecs) /
      few_liver
    liver_ecs(0) <- 0

    # Supplement Eq. 3: hepatocytes, vi * dci/dt = ki*ce - kef*ci.
    d/dt(liver) <- (ki_liver * liver_ecs - kef_liver * liver) / fint_liver
    liver(0) <- 0

    # Derived tracer-kinetic descriptors (Methods / Results).
    # Hepatic extraction fraction Ei = ki / (Fp + ki) (Results: 0.19 +/- 0.04).
    ei_liver <- ki_liver / (fp_liver + ki_liver)
    # Extracellular mean transit time Te = vecs / (Fp + ki) (order of tens of seconds).
    te_liver <- few_liver / (fp_liver + ki_liver)
    # Intracellular mean transit time Ti = vi / kef (Discussion: ~45 +/- 15 min).
    ti_liver <- fint_liver / kef_liver

    # Supplement Eq. 4: observed whole-liver concentration Cl = vecs*ce + vi*ci.
    Cc <- few_liver * liver_ecs + fint_liver * liver
    Cc ~ add(addSd)
  })
}
