Li_2025_rocuronium_beagle <- function() {
  description <- "Preclinical (beagle dog). Two-compartment intravenous PK with a direct-effect (no effect compartment) inhibitory sigmoid Emax PD model for rocuronium bromide neuromuscular block, fit in Phoenix WinNonlin to four propofol-anesthetized beagles each given a single intravenous 3 x ED50 (0.744 mg/kg) dose, with whole-blood rocuronium measured by a portable mass spectrometer and the effect read as the acceleromyographic train-of-four ratio (TOFR) (Li 2025). The PD is TOFR = E0 * (1 - Imax * Cb^gamma / (IC50^gamma + Cb^gamma)) with Imax fixed at 1 (full block, not estimated). The structural PK parameters are encoded for a typical ~10 kg beagle on a total-body, per-minute basis (volumes in L, clearances in L/min, dose 7.44 mg): Li 2025 Table 2 prints the values with '/kg' and '/h' unit labels, but those labels cannot reproduce the paper's own figures - as printed they give a peak concentration about ten-fold below the observed Cmax and a terminal half-life about fifty-fold too long. Reading the printed values as total-body volumes with per-minute clearances is the single interpretation that reproduces both the observed Cmax (7.44/1.45 = 5.13 ug/mL) and the reported 10.88 min half-life, so the model keeps the printed values and treats the Table 2 unit labels as misprints (see vignette Errata; an author query is warranted). No inter-individual variability or residual error was reported (four individual fits summarized as mean +/- SD), so the model is typical-value only."
  reference <- paste(
    "Li X, Chang P, Liu X, Gong D, Zhang W.",
    "Rapid quantification and PK-PD modeling of rocuronium bromide in beagles using portable mass spectrometer.",
    "Front Vet Sci. 2025 Mar 4;12:1543086.",
    "doi:10.3389/fvets.2025.1543086",
    sep = " "
  )
  vignette <- "Li_2025_rocuronium_beagle"

  units <- list(
    time = "min",
    dosing = "mg",
    concentration = "ug/mL"
  )

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. central/peripheral1 carry rocuronium amount (mg) for a
  # typical ~10 kg beagle, so central/vc is mg/L = ug/mL, the whole-blood unit
  # the portable-MS assay reports. verified = FALSE means not checked against
  # the source paper's own internal bookkeeping.
  compartmentData <- list(
    central = list(analyte = "rocuronium", units = "mg", specimen = "whole blood", verified = FALSE),
    peripheral1 = list(analyte = "rocuronium", units = "mg", specimen = "whole blood", verified = FALSE)
  )

  covariateData <- list()

  population <- list(
    species = "beagle dog",
    n_subjects = 4,
    n_studies = 1,
    age_range = "1-1.5 years",
    weight_range = "8-12 kg",
    sex_female_pct = NA_real_,
    disease_state = "healthy, propofol-anesthetized (induction 3 mg/kg, maintenance 0.17 mg/kg/min infusion)",
    dose_range = "single IV 0.744 mg/kg (3 x ED50; ED50 = 0.248 mg/kg); encoded as 7.44 mg total for a typical ~10 kg beagle, infused over 30 s at 1.5 mg/kg/min",
    notes = paste(
      "Four beagles, single-dose IV. Whole-blood rocuronium quantified with a",
      "Cell portable mass spectrometer (and HPLC-MS for cross-validation); the",
      "PK-PD model was built on the portable-MS concentrations. Effect measured",
      "as the acceleromyographic train-of-four ratio (TOFR, %). Parameters",
      "(Li 2025 Table 2) are the mean of four individual Phoenix WinNonlin fits;",
      "the reported CV% is the estimation precision, not inter-individual",
      "variability. The structural PK parameters are encoded total-body for a",
      "typical ~10 kg beagle (see description and vignette Errata for the unit",
      "re-reading)."
    )
  )

  ini({
    # ---- PK: two-compartment IV (Li 2025 Table 2) --------------------------
    # Values are taken verbatim from Table 2; the unit LABELS are read as
    # misprints (total-body L, per-minute L/min) for a typical ~10 kg beagle,
    # the single reading reproducing the paper's Cmax and half-life. See the
    # file description and the vignette Errata.
    lvc <- log(1.45)
    label("Central volume of distribution V1 (L)") # Li 2025 Table 2: V1 = 1.45 +/- 0.35 (printed 'L/kg'; read total-body, see Errata) (CV 2.63%)
    lvp <- log(2.11)
    label("Peripheral volume of distribution V2 (L)") # Li 2025 Table 2: V2 = 2.11 +/- 0.75 (printed 'L/kg'; read total-body, see Errata) (CV 10.32%)
    lcl <- log(0.37)
    label("Elimination clearance CL1 (L/min)") # Li 2025 Table 2: CL1 = 0.37 +/- 0.10 (printed 'L/h/kg'; read L/min, see Errata) (CV 3.13%)
    lq <- log(0.42)
    label("Inter-compartmental clearance CL2 (L/min)") # Li 2025 Table 2: CL2 = 0.42 +/- 0.13 (printed 'L/h/kg'; read L/min, see Errata) (CV 7.60%)

    # ---- PD: direct-effect inhibitory sigmoid Emax on TOFR -----------------
    le0 <- log(102.47)
    label("Baseline (drug-free) train-of-four ratio E0 (%)") # Li 2025 Table 2: E0 = 102.47 +/- 10.92 % (CV 6.85%)
    limax <- fixed(log(1))
    label("Maximum fractional inhibition of TOFR Imax; full block (fraction)") # Li 2025: inhibitory sigmoid Emax with no Imax reported, so Imax = 1 (full block; TOFR < 5% at Cmax)
    lic50 <- log(0.25)
    label("Whole-blood concentration at half-maximal block IC50 (ug/mL)") # Li 2025 Table 2: IC50 = 0.25 +/- 0.05 ug/mL (CV 7.27%)
    hill <- 8.78
    label("Hill coefficient gamma of the TOFR-concentration curve (unitless)") # Li 2025 Table 2: gamma = 8.78 +/- 2.01 (CV 17.69%)

    # ---- Residual error (not reported) -------------------------------------
    propSd <- fixed(0)
    label("Proportional residual SD on whole-blood rocuronium; not reported (fraction)") # Li 2025: no residual-error model published (typical-value fit)
    addSd_TOFR <- fixed(0)
    label("Additive residual SD on TOFR; not reported (%)") # Li 2025: no residual-error model published (typical-value fit)
  })

  model({
    # ---- Individual PK parameters ------------------------------------------
    vc <- exp(lvc)
    vp <- exp(lvp)
    cl <- exp(lcl)
    q <- exp(lq)

    # ---- Micro-constants ---------------------------------------------------
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # ---- PK ODE system (2-compartment IV) ----------------------------------
    # Dose enters central as an IV infusion (~30 s). central is in mg and vc in
    # L, so central/vc is mg/L = ug/mL, the whole-blood assay unit.
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc

    # ---- PD: direct-effect inhibitory sigmoid Emax -------------------------
    # Li 2025 ('direct connection model', no effect-compartment delay):
    #   TOFR = E0 * (1 - Imax * Cb^gamma / (IC50^gamma + Cb^gamma))
    # with Imax = 1 (full block). At Cb = 0 this is E0; at saturating Cb it is 0.
    e0 <- exp(le0)
    imax <- exp(limax)
    ic50 <- exp(lic50)
    TOFR <- e0 * (1 - imax * Cc^hill / (ic50^hill + Cc^hill))

    # ---- Observations ------------------------------------------------------
    Cc ~ prop(propSd)
    TOFR ~ add(addSd_TOFR)
  })
}
