Camargo_2025_linalool_iv <- function() {
  description <- paste(
    "Preclinical (rat).",
    "Two-compartment population PK model for (-)-linalool (LIN) after a",
    "single 50 mg/kg intravenous bolus into the caudal lateral vein of",
    "healthy Wistar rats. Fitted in Monolix 2019R1 and parameterised in",
    "micro-constant form exactly as the authors report it: a single",
    "central volume V (L/kg), first-order elimination ke from central, and",
    "inter-compartmental rate constants k12 and k21. Because the dose is",
    "weight-normalised (mg/kg) and the volume is per-kilogram (L/kg), the",
    "model is coded on a per-kilogram basis so that central/vc lands",
    "directly in ug/mL, the assay units. All disposition parameters are",
    "true (non-apparent) values because the dose was intravenous. The",
    "Monolix fit used log-normal random effects, but the between-subject",
    "variance (omega) estimates were not reported in the paper or its",
    "supplement, so all IIV is held at fixed(0); see the vignette Errata.",
    "This is the intravenous arm; see Camargo_2025_linalool_oral for the",
    "separately fitted oral arm.",
    sep = " "
  )
  reference <- paste(
    "Camargo S, Medeiros C, Silva L, Jesus RL, Araujo F, Brito D, Alves Q,",
    "Moraes R, Santos V, Azeredo F, Araujo A, Quintans-Junior L, Silva D.",
    "Complexed Linalool with Beta-Cyclodextrin Improve Antihypertensive",
    "Activity: Pharmacokinetic and Pharmacodynamic Insights.",
    "Pharmaceuticals (Basel). 2025;19(1):37.",
    "doi:10.3390/ph19010037.",
    "Intravenous popPK parameters from Table 3; study design from Methods",
    "4.3 ('Pharmacokinetics Analysis').",
    sep = " "
  )
  vignette <- "Camargo_2025_linalool"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ug/mL"
  )

  # Per-kg normalisation: the source reports V in L/kg and dose in mg/kg,
  # so the state amounts are mg/kg and central/vc is mg/L == ug/mL.
  compartmentData <- list(
    central = list(analyte = "linalool", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "linalool", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "rat (Wistar, healthy)",
    n_subjects = 6L,
    n_studies = 1L,
    sex_female_pct = NA_real_,
    disease_state = "Healthy normotensive (no disease model)",
    dose_range = paste(
      "Single 50 mg/kg intravenous bolus via the caudal lateral vein.",
      "(-)-linalool (purity >= 95%) dissolved in cremophor at a 2:1",
      "LIN/cremophor ratio, cremophor 0.003 g/mL in 0.9% NaCl."
    ),
    regions = "Brazil (Federal University of Bahia, Salvador)",
    notes = paste(
      "Serial caudal-vein sampling at 0.083, 0.25, 0.5, 1, 1.5, 2, 4, 6 and",
      "8 h post-dose (n = 6). LIN quantified by HPLC-UV at 210 nm over a",
      "validated 5-100 ng/mL range (C18 reversed phase, water:acetonitrile",
      "70:30). Population PK by Monolix 2019R1 (stochastic approximation);",
      "a two-compartment model with linear elimination and a combined",
      "residual-error model was selected by -2LL / AIC (Table 2). No",
      "covariates were assessed on the intravenous arm. See Camargo 2025",
      "Methods 4.2-4.3 and Tables 2-3."
    )
  )

  ini({
    # ------------------------------------------------------------------
    # Structural parameters -- Camargo 2025 Table 3, intravenous healthy
    # rats. Monolix micro-constant parameterisation (V, ke, k12, k21). The
    # paper's ke is the canonical kel.
    # ------------------------------------------------------------------
    lvc <- log(22.4)
    label("Central volume of distribution V (L/kg)")
    # Table 3: V = 22.4 L (per kg; RSE 19%)
    lkel <- log(0.362)
    label("Elimination rate constant from central ke (1/h)")
    # Table 3: ke = 0.362 /h (RSE 29.2%)
    lk12 <- log(0.461)
    label("Rate constant central -> peripheral1 k12 (1/h)")
    # Table 3: k12 = 0.461 /h (RSE 45.3%)
    lk21 <- log(1.05)
    label("Rate constant peripheral1 -> central k21 (1/h)")
    # Table 3: k21 = 1.05 /h (RSE 63.8%)

    # ------------------------------------------------------------------
    # Between-subject variability -- Methods 4.3 states the parameters were
    # described with a log-normal distribution, so the Monolix fit carried
    # a random effect on each structural parameter, but NO omega estimate
    # is printed in Table 3, the text, any figure or the supplement. Held
    # at fixed(0) as placeholders per the standing policy for unreported
    # IIV with structural values present (operator ruling 2026-12-24,
    # sidecar-001 option D; same encoding as Larsen_2018_factorviii_dog).
    # The IIV magnitudes are an author-closable gap; see vignette Errata
    # and author_queries/Camargo_2025_linalool.yaml.
    # ------------------------------------------------------------------
    etalvc ~ fixed(0) # Table 3: IIV on V not reported
    etalkel ~ fixed(0) # Table 3: IIV on ke not reported
    etalk12 ~ fixed(0) # Table 3: IIV on k12 not reported
    etalk21 ~ fixed(0) # Table 3: IIV on k21 not reported

    # ------------------------------------------------------------------
    # Residual error -- Monolix combined error model (combined1:
    # SD = a + b*Cc), selected over constant and proportional in Table 2.
    # Table 3 'Residual variability' reports a (additive) and b
    # (proportional). The proportional coefficient b = 2.37 implies a very
    # large relative residual; it is transcribed exactly as reported and
    # discussed in the vignette Errata. It does not affect the
    # typical-value reproduction, which carries no residual noise.
    # ------------------------------------------------------------------
    addSd <- 0.0817
    label("Additive residual error a (ug/mL)")
    # Table 3, Residual variability: a = 0.0817 (RSE 7.46%)
    propSd <- 2.37
    label("Proportional residual error b (fraction)")
    # Table 3, Residual variability: b = 2.37 (RSE 4.64%)
  })

  model({
    # 1. Individual parameters (log-normal IIV, Methods 4.3). The eta
    #    variances are held at fixed(0) because the paper reports no omega,
    #    so these reduce to the typical values until a user supplies IIV.
    vc <- exp(lvc + etalvc)
    kel <- exp(lkel + etalkel)
    k12 <- exp(lk12 + etalk12)
    k21 <- exp(lk21 + etalk21)

    # 2. Two-compartment disposition with first-order elimination from the
    #    central compartment (Results 2.1). States carry amount (mg/kg),
    #    which is the micro-constant (V, ke, k12, k21) system Monolix
    #    integrates.
    d/dt(central) <- k21 * peripheral1 - k12 * central - kel * central
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 3. Observation. Amount in mg/kg over volume in L/kg gives mg/L, which
    #    is ug/mL -- the assay units.
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd) + combined1()
  })
}
