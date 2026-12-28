Kuroda_2022_flunixin_horse <- function() {
  description <- paste(
    "Veterinary (Thoroughbred horse). Three-compartment population PK model for",
    "the nonsteroidal anti-inflammatory drug flunixin (given as flunixin",
    "meglumine) in healthy female Thoroughbred horses after IV bolus",
    "administration of 1.1 mg/kg flunixin, fitted by nonlinear mixed-effects",
    "modelling (Phoenix NLME 8.3) jointly to plasma and urine concentrations from",
    "10 horses dosed once and 10 horses dosed q 24 h for 5 days. Disposition is a",
    "central compartment (V) with plasma clearance CL and two peripheral",
    "compartments (V2 via distribution clearance CL2, the slow terminal phase;",
    "V3 via CL3). Urine concentration is the plasma concentration times a",
    "steady-state urine-to-plasma ratio Rss with no urinary kinetics, which the",
    "authors fitted only to urine samples from 24 h after a dose onward, so the",
    "urine output describes the pseudo-equilibrium phase only. Every volume and",
    "clearance is reported per kilogram of body weight (L/kg, L/kg/h), so the",
    "model scales them linearly with WT; doses are in mg and both outputs are in",
    "ng/mL. Exponential between-subject variability on all six disposition",
    "parameters and on Rss; combined proportional plus additive residual error",
    "with one proportional SD shared by plasma and urine and a separate additive",
    "SD for each matrix."
  )
  reference <- paste(
    "Kuroda T, Minamijima Y, Nomura M, Yamashita S, Yamada M, Nagata S, Mita H,",
    "Tamura N, Fukuda K, Kuwano A, Kusano K, Toutain P-L, Sato F. (2022).",
    "Medication control of flunixin in racing horses: Possible detection times",
    "using Monte Carlo simulations. Equine Veterinary Journal 54(5):979-988.",
    "doi:10.1111/evj.13532.",
    sep = " "
  )
  vignette <- "Kuroda_2022_flunixin_horse"
  # Kuroda 2022 Table 3 estimates two additive residual SDs (stdev0, stdev1),
  # one per observed matrix, and a single proportional SD (tvCMultStdev) that
  # the residual model of Equation 4 applies to both. The urine additive SD
  # carries the output suffix.
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ng/mL"
  )
  dosing <- "central"
  compartmentData <- list(
    central = list(analyte = "flunixin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "flunixin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral2 = list(analyte = "flunixin", units = "mg", specimen = "plasma", verified = TRUE)
  )
  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed adult-horse body weight. Kuroda 2022 Tables 2 and 3 report every structural volume",
        "and clearance per kilogram (L/kg, L/kg/h) and the dose was weight-based (1.1 mg/kg), so WT",
        "enters as a linear multiplier (exponent 1) on cl, vc, q, vp, q2 and vp2. This per-kilogram",
        "normalisation is the structure of the published model, not an estimated covariate effect;",
        "the paper tested no covariates. The study horses weighed 428-530 kg.",
        sep = " "
      ),
      source_name = "BW (bodyweight; Kuroda 2022 Study design)"
    )
  )
  population <- list(
    species = "horse (Thoroughbred)",
    n_subjects = 20L,
    n_studies = 1L,
    age_range = "3-10 years",
    weight_range = "428-530 kg",
    sex_female_pct = 100,
    disease_state = "healthy experimental horses",
    dose_range = paste(
      "1.1 mg/kg flunixin (Banamine 5% injection, flunixin meglumine) as a short IV bolus (< 10 s)",
      "into the right jugular vein: a single dose (n = 10) or q 24 h for 5 days, at 0, 24, 48, 72",
      "and 96 h (n = 10).",
      sep = " "
    ),
    sampling = paste(
      "Plasma, single-dose horses: 0 (pre-dose), 0.5, 1, 3, 6, 9, 24, 30, 48, 72, 120, 144, 168, 192,",
      "216 and 240 h. Plasma, multiple-dose horses: 24, 48, 72 and 96 h (pre-dose troughs), then",
      "96.5, 97, 99, 102, 105, 120, 126, 144, 168, 192, 216, 240, 264, 288, 312 and 336 h after the",
      "first dose. Urine by catheter at 3, 6, 9, 24, 30, 48, 72, 96 and 120 h (single dose) or 99,",
      "102, 105, 120, 126, 144, 168, 192, 216, 240, 264, 288, 312 and 336 h (multiple dose); only",
      "urine collected from 24 h after a dose was used to estimate Rss. LC-MS/MS assay validated",
      "over 0.1-100 ng/mL (plasma) and 3-3000 ng/mL (urine).",
      sep = " "
    ),
    regions = "Japan (Equine Research Institute and Laboratory of Racing Chemistry, Japan Racing Association)",
    notes = paste(
      "Only mares were studied, for convenience of urine collection. Horses were stalled",
      "individually with straw replaced daily to prevent oral recycling of urinary flunixin. No eta",
      "shrinkage exceeded 0.3, so a random effect was kept on every parameter. The paper's purpose was",
      "detection times against the IFHA international screening limits (plasma 1 ng/mL, urine",
      "100 ng/mL), from Monte Carlo simulation of 5000 virtual horses (Table 5); it reports an",
      "effective plasma concentration of 995.9 ng/mL (Equation 5, 1.1 mg/kg per 24 h divided by",
      "clearance per 24 h), an irrelevant plasma concentration of 2.0 ng/mL and an irrelevant urine",
      "concentration of 73.0 ng/mL (Table 4).",
      sep = " "
    )
  )
  ini({
    # Structural parameters: Kuroda 2022 Table 2, 'Typical value (single
    # run)' column -- the final estimates of the fitted model. Table 3 gives
    # bootstrap medians of the same parameters (n = 50 replicates); those are
    # quoted per line for comparison but not used.
    #
    # Naming map (Kuroda 2022 -> nlmixr2lib):
    #   V   -> vc   (central volume; 'V1' in the table abbreviations)
    #   V2  -> vp   (peripheral volume reached through CL2; slow, terminal)
    #   V3  -> vp2  (peripheral volume reached through CL3)
    #   CL  -> cl   (plasma clearance out of the central compartment)
    #   CL2 -> q    (central <-> peripheral1 distribution clearance)
    #   CL3 -> q2   (central <-> peripheral2 distribution clearance)
    #   Rss -> furine (steady-state urine:plasma concentration ratio)
    lvc <- log(0.149); label("Weight-normalized central volume of distribution V (L/kg)") # Table 2: tvV = 0.149 L/kg (Table 3 bootstrap median 0.151)
    lvp <- log(0.012); label("Weight-normalized peripheral volume V2 (L/kg)") # Table 2: tvV2 = 0.012 L/kg (Table 3 bootstrap median 0.013)
    lvp2 <- log(0.029); label("Weight-normalized peripheral volume V3 (L/kg)") # Table 2: tvV3 = 0.029 L/kg (Table 3 bootstrap median 0.03)
    lcl <- log(0.047); label("Weight-normalized plasma clearance CL (L/kg/h)") # Table 2: tvCL = 0.047 L/kg/h (Table 3 bootstrap median 0.05; text 0.046)
    lq <- log(0.00015); label("Weight-normalized distribution clearance CL2 to peripheral1 (L/kg/h)") # Table 2: tvCL2 = 0.00015 L/kg/h (Table 3 bootstrap median 0.00015)
    lq2 <- log(0.00443); label("Weight-normalized distribution clearance CL3 to peripheral2 (L/kg/h)") # Table 2: tvCL3 = 0.00443 L/kg/h (Table 3 bootstrap median 0.00429)

    # Methods, Pharmacokinetic analysis: urinary concentration expressed as
    # proportional to plasma concentration, with Rss the factor of
    # proportionality, estimated from urine collected from 24 h post dose.
    lratio_urine_central <- log(36.8); label("Steady-state urine-to-plasma concentration ratio Rss (unitless)") # Table 2: Rss = 36.8 (Table 3 bootstrap median 37.1)

    # Between-subject variability: Table 2 CV% column. Equation 1 is the
    # exponential model theta_i = theta_tv * exp(eta_i) and Equation 2 gives
    # CV% = 100 * sqrt(exp(omega^2) - 1), so omega^2 = log(1 + (CV%/100)^2).
    # No covariances are reported.
    etalvc ~ 0.00039992 # Table 2 CV% = 2.0 for V
    etalvp ~ 0.00176245 # Table 2 CV% = 4.2 for V2
    etalvp2 ~ 0.0358313 # Table 2 CV% = 19.1 for V3
    etalcl ~ 0.0861777 # Table 2 CV% = 30.0 for CL
    etalq ~ 0.0216676 # Table 2 CV% = 14.8 for CL2
    etalq2 ~ 0.0105531 # Table 2 CV% = 10.3 for CL3
    etalratio_urine_central ~ 0.268518 # Table 2 CV% = 55.5 for Rss

    # Residual error: Table 3 bootstrap medians (the only place the paper
    # reports them). Equation 4: C(t) = f(theta, Time) * (1 + eps1) + eps2.
    # The additive SDs are printed in 'ng/L'; the Figure 2 and Figure 4 axes,
    # the LC-MS/MS calibration range (from 0.1 ng/mL in plasma) and the close
    # IPRED fit down to 0.1 ng/mL in Figure 2 show they are ng/mL.
    propSd <- 0.30; label("Proportional residual error, plasma and urine (fraction)") # Table 3: tvCMultStdev = 0.30 (bootstrap CV% 8.0; 2.5-97.5% 0.25-0.34)
    addSd <- 0.063; label("Additive residual error, plasma (ng/mL)") # Table 3: stdev0 = 0.063 (bootstrap CV% 27.8; 2.5-97.5% 0.040-0.099)
    addSd_Curine <- 0.080; label("Additive residual error, urine (ng/mL)") # Table 3: stdev1 = 0.080 (bootstrap CV% 8.2; 2.5-97.5% 0.079-0.093)
  })
  model({
    vc <- exp(lvc + etalvc) * WT
    vp <- exp(lvp + etalvp) * WT
    vp2 <- exp(lvp2 + etalvp2) * WT
    cl <- exp(lcl + etalcl) * WT
    q <- exp(lq + etalq) * WT
    q2 <- exp(lq2 + etalq2) * WT
    ratio_urine_central <- exp(lratio_urine_central + etalratio_urine_central)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    d/dt(central) <- -kel * central -
      k12 * central + k21 * peripheral1 -
      k13 * central + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

    # mg / L = ug/mL; x 1000 gives ng/mL
    Cc <- central / vc * 1000
    Curine <- ratio_urine_central * Cc

    # One proportional SD (Table 3 tvCMultStdev) serves both matrices; an
    # endpoint cannot name the same ini() parameter twice, so the urine
    # endpoint reads it through an alias.
    propSd_Curine <- propSd

    Cc ~ prop(propSd) + add(addSd)
    Curine ~ prop(propSd_Curine) + add(addSd_Curine)
  })
}
