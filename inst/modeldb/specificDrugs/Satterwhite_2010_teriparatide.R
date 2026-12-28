Satterwhite_2010_teriparatide <- function() {
  description <- "One-compartment population PK model with first-order absorption and elimination for subcutaneous teriparatide (rhPTH[1-34]), sequentially linked to an indirect-response PK/PD model in which teriparatide concentration stimulates the zero-order production of serum calcium, in postmenopausal women with osteoporosis (Fracture Prevention Trial, 20 ug/day)"
  reference <- "Satterwhite J, Heathman M, Miller PD, Marin F, Glass EV, Dobnig H. Pharmacokinetics of teriparatide (rhPTH[1-34]) and calcium pharmacodynamics in postmenopausal women with osteoporosis. Calcif Tissue Int. 2010 Dec;87(6):485-492. doi:10.1007/s00223-010-9424-6"
  vignette <- "Satterwhite_2010_teriparatide"
  units <- list(
    time = "h",
    dosing = "ug (teriparatide subcutaneous dose, 20 ug/day)",
    concentration = "pg/mL (teriparatide, Cc) and mg/dL (serum calcium, ca)"
  )

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. verified = TRUE where checked against the paper.
  compartmentData <- list(
    depot = list(analyte = "teriparatide", units = "ug", specimen = "administration site", verified = TRUE),
    central = list(analyte = "teriparatide", units = "ug", specimen = "serum", verified = TRUE),
    ca = list(analyte = "calcium", units = "mg/dL", specimen = "serum", verified = TRUE)
  )

  # Body weight and injection site were statistically significant on the
  # teriparatide absorption rate constant (Ka) in the authors' final PK model
  # but are NOT implemented here: the paper prints only qualitative effect sizes
  # (thigh ~21% slower absorption than abdomen; a 26% Cmax reduction and 2.3-min
  # Tmax prolongation across the 10th-90th weight percentiles) and gives neither
  # the functional form nor the fitted coefficients, and the authors judged both
  # effects not clinically meaningful (no effect on systemic exposure or on the
  # calcemic response). See the vignette Assumptions and deviations section.
  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight at study entry",
      units = "kg",
      type = "continuous",
      notes = "statistically significant on Ka in the final PK model but encoded form not reported; authors deem it not clinically meaningful (Results, Teriparatide PK)"
    ),
    INJSITE_THIGH = list(
      description = "Subcutaneous injection site, thigh vs abdomen",
      units = "(binary)",
      type = "binary",
      notes = "statistically significant on Ka (thigh ~21% slower than abdomen) but encoded form and reference-category Ka not reported; authors deem it not clinically meaningful (Results, Teriparatide PK)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 360L,
    sex_female_pct = 100,
    age_range = "49-85 years (10th-90th percentile 60-77)",
    weight_range = "39.5-120 kg (10th-90th percentile 51-80)",
    disease_state = "postmenopausal osteoporosis with prevalent fractures",
    dose_range = "20 ug subcutaneously once daily",
    regions = "Multinational (Fracture Prevention Trial)",
    notes = "PK/PD analysis dataset: 1,282 teriparatide and 3,085 serum calcium concentrations from 360 women; sparse single-sample-per-visit PK sampling. Baseline serum calcium 9.2 mg/dL (SD 0.38), range 8.28-10.6 mg/dL."
  )

  ini({
    # Pharmacokinetics -- Satterwhite 2010 Results (Teriparatide PK). Apparent
    # (CL/F, V/F) parameters from the sequential population PK model, whose final
    # values were fixed during the PK/PD estimation.
    lka <- log(0.63); label("First-order absorption rate constant Ka (1/h)") # Results: 'Ka of 0.63 h-1'
    lcl <- log(62); label("Apparent clearance CL/F (L/h)") # Results: 'CL/F (approximately 62 l/h, 46% CV)'
    lvc <- log(7.8); label("Apparent central volume of distribution V/F (L)") # Results: 'V/F ... approximately 7.8 l (107% CV)'

    # Calcium indirect-response PD -- Satterwhite 2010 Results (Calcium PD) and
    # the indirect-response equation. Teriparatide stimulates zero-order calcium
    # production: dCa/dt = Kin * (1 + Emax * Cc / (EC50 + Cc)) - Kout * Ca.
    lrbase <- log(9.2); label("Baseline serum calcium Ca0 (mg/dL)") # Results: 'baseline serum calcium level ... 9.2 mg/dl (2.3 mmol/l, 3.0% CV)'
    lkout <- log(0.12); label("First-order calcium dissipation rate Kout (1/h)") # Results: 'Kout = 0.12 h-1'
    lemax <- log(0.195); label("Maximum fractional stimulation of calcium production Emax (unitless)") # Results: 'Emax = 19.5% (62% CV)'
    lec50 <- log(54); label("Teriparatide concentration for half-maximal effect EC50 (pg/mL)") # Results: 'EC50 = 54 pg/ml'

    # Interpatient variability (log-normal; omega^2 = log(CV^2 + 1)).
    etalka ~ 0.086178 # Results: Ka interpatient variability 30% CV
    etalcl ~ 0.191982 # Results: 'CL/F (approximately 62 l/h, 46% CV)'
    etalvc ~ 0.763216 # Results: 'V/F ... 7.8 l (107% CV)'
    etalrbase ~ 0.00089960 # Results: baseline serum calcium '3.0% CV'
    etalemax ~ 0.325349 # Results: 'Emax = 19.5% (62% CV)'

    # Residual error.
    propSd <- 0.40; label("Proportional residual error, teriparatide (fraction)") # Results: 'proportional and additive residual error terms were estimated to be 40% and 16 pg/ml'
    addSd <- 16; label("Additive residual error, teriparatide (pg/mL)") # Results: 'additive residual error ... 16 pg/ml (SD)'
    propSd_ca <- 0.040; label("Proportional residual error, serum calcium (fraction)") # Results: 'residual error was estimated to be 4.0%'
  })
  model({
    # Pharmacokinetics: one-compartment, first-order absorption and elimination
    # (a two-compartment model did not improve the fit). Apparent-volume model.
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Teriparatide serum concentration: ug/L * 1000 = ng/L = pg/mL.
    Cc <- 1000 * central / vc

    # Calcium indirect-response model. Baseline (drug-free) steady state fixes
    # the zero-order production rate: Kin = Kout * Ca0 (Satterwhite 2010 reports
    # Kin = 1.1 mg/(dL*h), equal to 0.12 * 9.2 = 1.10).
    rbase <- exp(lrbase + etalrbase)
    kout <- exp(lkout)
    emax <- exp(lemax + etalemax)
    ec50 <- exp(lec50)
    kin <- kout * rbase

    ca(0) <- rbase
    d/dt(ca) <- kin * (1 + emax * Cc / (ec50 + Cc)) - kout * ca

    Cc ~ prop(propSd) + add(addSd)
    ca ~ prop(propSd_ca)
  })
}
