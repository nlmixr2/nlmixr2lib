Atkinson_2015_phenylephrine <- function() {
  description <- "Two-compartment population PK model for oral phenylephrine with a direct-effect Emax model linking plasma concentration to mean arterial pressure (Atkinson 2015)"
  reference <- paste(
    "Atkinson HC, Stanescu I, Frampton C, Salem II, Beasley CPH, Robson R.",
    "Potential cardiovascular adverse events when phenylephrine is combined",
    "with paracetamol: simulation and narrative review.",
    "Eur J Clin Pharmacol. 2015;71(8):931-938.",
    "doi:10.1007/s00228-015-1876-1.",
    sep = " "
  )
  vignette <- "Atkinson_2015_phenylephrine"
  # Reported concentrations are mcg/L (ug/L, numerically equal to ng/mL).
  units <- list(time = "h", dosing = "mg", concentration = "ug/L")

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix.
  compartmentData <- list(
    depot = list(analyte = "phenylephrine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "phenylephrine", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "phenylephrine", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric scaling to a 70 kg reference (Supplementary Appendix: PWR 0.75 on clearances, 1 on volumes, 0.25 on the absorption half-time).",
      source_name = "WT"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 49,
    n_studies = 3,
    age_range = "mean 34.3 (SD 8.2) years",
    weight_range = "mean 74.4 (SD 3.4) kg",
    disease_state = "Adults undergoing ophthalmic (cataract) surgery and healthy volunteers.",
    dose_range = "oral 10-45 mg; ophthalmic 2.5% / 10% eye drops; intravenous 1 mg",
    notes = paste(
      "PK/PD estimates (Table 2) from a joint NONMEM fit of pooled phenylephrine",
      "data: intravenous (Hengstmann, n = 4), oral 10 mg (n = 28) and ophthalmic",
      "2.5% / 10% eye-drop (Kumar) studies. The PD (concentration-MAP) analysis",
      "used the 49 ophthalmic-surgery subjects with paired plasma concentrations",
      "and blood-pressure measurements (387 observations). This packaged model is",
      "parameterised for the ORAL route (the route the paper simulates); the",
      "shared disposition (CL, Vc, Q, Vp) and the Emax PD are common to the joint",
      "fit. See the vignette for the ophthalmic / IV absorption inputs."
    )
  )

  ini({
    # Structural PK - reference values standardised to 70 kg (Table 2)
    # Absorption parameterised as half-time Tabs; ka = ln(2) / Tabs.
    lka <- log(log(2) / 0.52); label("Oral absorption rate at 70 kg; ka = ln(2)/Tabs, Tabs oral = 0.52 h (1/h)") # Table 2 'Tabs oral' 0.52 h
    lcl <- log(139); label("Clearance at the 70 kg reference (L/h)") # Table 2 'CLstd' 139 L/h/70kg
    lvc <- log(15.3); label("Central volume of distribution at the 70 kg reference (L)") # Table 2 'V1std' 15.3 L/70kg
    lq <- log(30); label("Intercompartmental clearance at the 70 kg reference (L/h)") # Table 2 'Qstd' 30 L/h/70kg
    lvp <- log(235); label("Peripheral volume of distribution at the 70 kg reference (L)") # Table 2 'V2std' 235 L/70kg
    ltlag <- log(0.247); label("Oral absorption lag time (h)") # Table 2 'Lag oral' 0.247 h
    lfdepot <- log(0.014); label("Oral bioavailability relative to intravenous (fraction)") # Table 2 'Bioavailability oral' 0.014

    # Allometric exponents (Supplementary Appendix: PWR 0.75 clearances, 1 volumes, 0.25 half-times)
    cov_wt_cl_q <- fixed(0.75); label("Allometric exponent on CL and Q (unitless)") # Suppl. Appendix allometric model
    cov_wt_vc_vp <- fixed(1); label("Allometric exponent on Vc and Vp (unitless)") # Suppl. Appendix allometric model
    cov_wt_ka <- fixed(-0.25); label("Allometric exponent on ka; Tabs scales (WT/70)^0.25 so ka scales (WT/70)^-0.25 (unitless)") # Suppl. Appendix PWR 0.25 on half-times

    # Pharmacodynamics - direct-effect Emax on mean arterial pressure (Table 2)
    lrbase <- log(86.3); label("Baseline mean arterial pressure E0 (mmHg)") # Table 2 'E0' 86.3 mmHg
    lec50 <- log(11.1); label("Phenylephrine concentration at half-maximal MAP effect (ug/L)") # Table 2 'EC50' 11.1 mcg/L
    lemax <- log(51.2); label("Maximum MAP increase (mmHg)") # Table 2 'Emax' 51.2 mmHg

    # Inter-individual variability (omega^2 = log(CV^2 + 1); exponential IIV per Suppl. Appendix)
    # Correlated PK block in Table-2 / Table-3 order CL, Q, V1, V2, Tabs.
    # ka = ln(2)/Tabs implies etalka = -etalTabs, so every covariance with the
    # absorption eta is the Table-3 Tabs covariance with its SIGN FLIPPED.
    etalcl + etalq + etalvc + etalvp + etalka ~ c(
      0.136879,
      -0.294057, 0.989541,
      -0.262834, 0.563105, 0.756107,
      -0.195448, 0.077575, 0.388635, 0.703147,
      -0.072977, 0.177437, 0.049579, 0.077209, 0.148420
    ) # Table 2 %BSV (CL 38.3, Q 130, V1 106.3, V2 101, Tabs oral 40) x Table 3 correlations
    etalrbase ~ 0.0019341 # Table 2 'E0' %BSV 4.4
    etalec50 ~ 1.094638 # Table 2 'EC50' %BSV 141
    etalemax ~ 0.182908 # Table 2 'Emax' %BSV 44.8

    # Residual error
    propSd <- 0.326; label("Proportional residual error on concentration (fraction)") # Table 2 PK proportional 32.6%
    addSd <- 0.013; label("Additive residual error on concentration (ug/L)") # Table 2 PK additive 0.013 mcg/L
    propSd_map <- 0.616; label("Proportional residual error on MAP (fraction)") # Table 2 PD proportional 61.6%
    addSd_map <- 9.88; label("Additive residual error on MAP (mmHg)") # Table 2 PD additive 9.88 (mmHg; table unit 'mcg/L' is a misprint)
  })

  model({
    # Individual parameters
    ka <- exp(lka + etalka) * (WT / 70)^cov_wt_ka
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl_q
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc_vp
    q <- exp(lq + etalq) * (WT / 70)^cov_wt_cl_q
    vp <- exp(lvp + etalvp) * (WT / 70)^cov_wt_vc_vp
    tlag <- exp(ltlag)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- exp(lfdepot)
    alag(depot) <- tlag

    # Concentration: dose in mg, vc in L -> mg/L; x1000 -> ug/L (mcg/L) to match
    # the reported concentrations and EC50.
    Cc <- central / vc * 1000

    # Direct-effect Emax: MAP rises from baseline E0 with plasma concentration
    rbase <- exp(lrbase + etalrbase)
    emax <- exp(lemax + etalemax)
    ec50 <- exp(lec50 + etalec50)
    map <- rbase + emax * Cc / (Cc + ec50)

    Cc ~ add(addSd) + prop(propSd)
    map ~ add(addSd_map) + prop(propSd_map)
  })
}
