Lin_2027_sc1cmt_competingRisk_s4 <- function() {
  description <- "Methodology reference. Data-generating competing-risks time-to-event model from Lin 2027 (dynamic exposure-response modelling of binary endpoints), Scenario S4: no exposure effect on the event-of-interest hazard (beta1 = 0) and a negative exposure effect on the competing-event hazard (beta2 = -0.20). There is no molecule and there are no patients: a hypothetical subcutaneous drug given every 4 weeks follows a one-compartment model with first-order absorption and elimination, and three cause-specific hazards (event of interest, competing event, censoring) each equal a constant baseline hazard times (1 + Cc)^beta. The binary endpoint is positive when the event of interest occurs first, so its expected value is the cumulative incidence `cuminc_event`, carried as an ODE state with `cuminc_compete`, `cuminc_cens` and the event-free probability `sur_all`. All parameter values are author-chosen simulation constants, not estimates, and are therefore fixed(). Sister models for the other Table 1 scenarios differ only in beta1 and beta2."
  reference <- paste(
    "Lin CW, Chen PW, Lee D, Jajamovich G. Dynamic Exposure-Response Modeling",
    "for Binary Clinical Endpoints With Time-Varying Exposure and Competing",
    "Risks. CPT Pharmacometrics Syst Pharmacol. 2027;16(1):e70399.",
    "doi:10.1002/psp4.70399. PMCID PMC13878802. Open Access under CC BY-NC-ND.",
    "PK and hazard values are in Methods 'Simulation Design', Equations 1-3 and",
    "Table 1; the data-generating rxode2 model is deposited verbatim in",
    "Supporting Information S1 (Part 1, Scenario 1) and S5 (Part 2, Scenario 4),",
    "with the simulated datasets S2 and S6.",
    sep = " "
  )
  vignette <- "Lin_2027_sc1cmt_competingRisk"
  units <- list(time = "day", dosing = "mg", concentration = "mg/L")

  # The authors' event-time construction gives every subject exactly one
  # first outcome; these states are the analytical counterpart of it, so the
  # three cumulative incidences and sur_all sum to 1 at every time.
  paper_specific_compartments <- c("cumhaz_compete", "cuminc_event", "cuminc_compete", "cuminc_cens")

  # Issue #482: what each ODE state holds. verified = FALSE because the source
  # invents the drug and speaks only of "concentration"; "plasma" is the
  # conventional reading of a one-compartment model, not a stated specimen.
  compartmentData <- list(
    depot = list(
      analyte = "hypothetical subcutaneous drug",
      units = "mg",
      specimen = "administration site",
      verified = FALSE
    ),
    central = list(analyte = "hypothetical subcutaneous drug", units = "mg", specimen = "plasma", verified = FALSE),
    cumhaz = list(
      analyte = "cumulative event-of-interest hazard",
      units = NA_character_,
      specimen = "not applicable",
      verified = FALSE
    ),
    cumhaz_compete = list(
      analyte = "cumulative competing-event hazard",
      units = NA_character_,
      specimen = "not applicable",
      verified = FALSE
    ),
    cumhaz_cens = list(
      analyte = "cumulative censoring hazard",
      units = NA_character_,
      specimen = "not applicable",
      verified = FALSE
    ),
    cuminc_event = list(
      analyte = "cumulative incidence of the event of interest as first outcome",
      units = NA_character_,
      specimen = "not applicable",
      verified = FALSE
    ),
    cuminc_compete = list(
      analyte = "cumulative incidence of the competing event as first outcome",
      units = NA_character_,
      specimen = "not applicable",
      verified = FALSE
    ),
    cuminc_cens = list(
      analyte = "cumulative incidence of censoring as first outcome",
      units = NA_character_,
      specimen = "not applicable",
      verified = FALSE
    )
  )

  covariateData <- list()

  population <- list(
    species = "None (methodology paper; simulation-only data-generating model with no drug, no patients, and no fitted estimates).",
    n_subjects = 750L,
    n_studies = 1L,
    disease_state = "N/A (Monte Carlo clinical-trial simulation study; not a fit of any real molecule).",
    dose_range = "Three dose groups given 10, 30 or 100 mg subcutaneously every 4 weeks (28 days) over a 3528-day simulation horizon. Part 1 assumes full compliance; Part 2 omits each post-baseline dose with probability 0.15 and jitters dose times by N(0, 3 days) truncated to +/- 7 days.",
    regions = "N/A",
    scope_note = paste(
      "Filed under inst/modeldb/pharmacodynamics/ (not specificDrugs/) because there is no drug;",
      "the registry's time-to-event / hazard models live in this category, beside the sibling",
      "Lin_2026_sc1cmt_coxTte from the same group. The file stem follows the hypothetical-drug",
      "family <route><n>cmt_<topic> set by inst/modeldb/pharmacokinetics/Beal_2001_iv1cmt_bql.R.",
      "Every value below is a simulation constant the authors chose, so all are fixed()."
    ),
    notes = paste(
      "Part 1 was simulated at 40, 100 and 250 subjects per arm and Part 2 at 250 per arm, 100",
      "replicates each; n_subjects records the largest (3 x 250). The paper's fitted models",
      "(logistic regression and Cox partial-likelihood hazards on ten exposure metrics) are",
      "estimation methods applied to data from this model and are reported only as replicate",
      "distributions in Figures 3-6, so they are not packaged. The Cox models carry no baseline",
      "hazard and cannot be simulated forward."
    )
  )

  ini({
    # ------------------------------------------------------------------
    # PK. Lin 2027 Methods 'Simulation Design': "The absorption rate
    # constant was 0.3 day-1. Apparent clearance and central volume were
    # 0.09 L/day and 3 L, respectively, with 50% log-normal interindividual
    # variability on clearance and volume". S1/S5 code: PK_PAR KA = 0.3,
    # KE = 0.03, VC = 3, CL_i = KE * VC * exp(ETA_CL) = 0.09 * exp(ETA_CL).
    # ------------------------------------------------------------------
    lka <- fixed(log(0.3));  label("Absorption rate constant (1/day)")       # Methods 'Simulation Design' ka = 0.3 1/day; S1 PK_PAR KA = 0.3 (no IIV; S2/S6 column KA constant)
    lcl <- fixed(log(0.09)); label("Apparent clearance CL/F (L/day)")        # Methods 'Simulation Design' CL = 0.09 L/day; S1 CL_i = 0.03 * 3 * exp(ETA_CL)
    lvc <- fixed(log(3));    label("Apparent central volume V/F (L)")       # Methods 'Simulation Design' V = 3 L; S1 VC_i = 3 * exp(ETA_VC)

    # "50% log-normal" is the log-scale SD (S1/S5 omega_CL = omega_VC = 0.5,
    # Sigma diagonal 0.5^2). The text says "assuming no correlation between
    # clearance and volume", but the deposited code that generated every
    # dataset uses rho_CLVC = 0.3, i.e. covariance 0.3 * 0.5 * 0.5 = 0.075,
    # and the deposited S6 dataset shows r = 0.33 (95% CI 0.27-0.39) between
    # log CL and log V. The code as run is encoded; see the vignette Errata.
    etalcl + etalvc ~ fixed(c(0.25, 0.075, 0.25)) # S1/S5 Sigma = matrix(c(0.5^2, 0.3*0.5*0.5, 0.3*0.5*0.5, 0.5^2)); text 'no correlation' contradicted by code and data

    # ------------------------------------------------------------------
    # Constant baseline hazards (Methods 'Simulation Design'): "Baseline
    # hazards for the event of interest, competing event, and censoring
    # were set to 0.001, 0.002, and 0.0001 day-1, respectively."
    # ------------------------------------------------------------------
    lhaz_base_event <- fixed(log(0.001));   label("Baseline hazard of the event of interest h1,0 (1/day)")  # Methods 'Simulation Design' 0.001 1/day; S1/S5 LAM_EVT = 0.001
    lhaz_base_compete <- fixed(log(0.002)); label("Baseline hazard of the competing event h2,0 (1/day)")    # Methods 'Simulation Design' 0.002 1/day; S1/S5 LAM_CPEVT = 0.002
    lhaz_base_cens <- fixed(log(0.0001));   label("Baseline censoring hazard h3,0 (1/day)")                 # Methods 'Simulation Design' 0.0001 1/day; S1/S5 LAM_CNSR = 0.0001

    # ------------------------------------------------------------------
    # Exposure effects, Eqs. 1-3: h_k(t) = h_k,0 * exp(beta_k * log(1 + C(t))).
    # Scenario S4 of Table 1.
    # ------------------------------------------------------------------
    cov_conc_haz_event <- fixed(0);  label("Exposure effect beta1 on the event-of-interest log hazard, per unit log(1 + Cc) (unitless)") # Table 1 S4 beta1 = 0.00; S5 BETA_EVT = 0
    cov_conc_haz_compete <- fixed(-0.20);   label("Exposure effect beta2 on the competing-event log hazard, per unit log(1 + Cc) (unitless)")  # Table 1 S4 beta2 = -0.20; S5 BETA_CPEVT = -0.2
    cov_conc_haz_cens <- fixed(0);      label("Exposure effect beta3 on the censoring log hazard, per unit log(1 + Cc) (unitless)")       # Methods 'Simulation Design' beta3 = 0; S1/S5 BETA_CNSR = 0

    # Placeholder residual error so the nlmixr2 likelihood machinery accepts
    # the model; the source fits use -2 log partial likelihood, which has no
    # observation-error model. Not from the source.
    addSd <- fixed(0.001); label("Placeholder additive residual error on the survivor-function output `sur`; NOT from the source (unitless)")
  })

  model({
    # ---- PK: one compartment, first-order absorption ------------------
    ka <- exp(lka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    Cc <- central / vc

    # ---- Cause-specific hazards, Eqs. 1-3 -----------------------------
    haz_base_event <- exp(lhaz_base_event)
    haz_base_compete <- exp(lhaz_base_compete)
    haz_base_cens <- exp(lhaz_base_cens)

    hazard_event <- haz_base_event * exp(cov_conc_haz_event * log(1 + Cc))
    hazard_compete <- haz_base_compete * exp(cov_conc_haz_compete * log(1 + Cc))
    hazard_cens <- haz_base_cens * exp(cov_conc_haz_cens * log(1 + Cc))

    d/dt(cumhaz) <- hazard_event
    d/dt(cumhaz_compete) <- hazard_compete
    d/dt(cumhaz_cens) <- hazard_cens
    cumhaz(0) <- 0
    cumhaz_compete(0) <- 0
    cumhaz_cens(0) <- 0

    # Latent cause-specific survivor function of the event of interest and
    # the probability of no outcome of any kind yet.
    sur <- exp(-cumhaz)
    sur_all <- exp(-(cumhaz + cumhaz_compete + cumhaz_cens))

    # ---- First-outcome cumulative incidences --------------------------
    # cuminc_event at the end of follow-up is the expected binary endpoint.
    d/dt(cuminc_event) <- hazard_event * sur_all
    d/dt(cuminc_compete) <- hazard_compete * sur_all
    d/dt(cuminc_cens) <- hazard_cens * sur_all
    cuminc_event(0) <- 0
    cuminc_compete(0) <- 0
    cuminc_cens(0) <- 0

    sur ~ add(addSd)
  })
}
