Sessler_2025_bupivacaine_sensory_block <- function() {
  description <- paste(
    "Sequential population PK/PD effect-compartment sigmoidal Emax model for",
    "the probability of sensory nerve block following liposomal bupivacaine",
    "with or without immediate-release bupivacaine hydrochloride via",
    "ultrasound-guided popliteal sciatic nerve block in adults undergoing",
    "bunionectomy (Sessler 2025, NCT04002089). The five-compartment",
    "pharmacokinetic model of modellib('Sessler_2025_bupivacaine') is carried",
    "forward unchanged and drives a massless effect compartment through the",
    "equilibration rate constant ke0 (keq = 3.18 1/h). Effect-site bupivacaine",
    "concentration enters a sigmoidal Emax probability model with Emax fixed",
    "at 1 (EC50 = 32.9 ng/mL, Hill = 1.57), yielding prob_sensory_block in",
    "[0, 1]. Inter-individual variability is log-normal on ke0 and EC50. The",
    "companion motor-block model developed separately on the same study is",
    "modellib('Sessler_2025_bupivacaine_motor_block').",
    sep = " "
  )
  reference <- paste(
    "Sessler DI, Bao X, Leiman D, Song J, Chittenden J, Voelkner A,",
    "Turan A, Gadsden J. A Phase I Study of the Pharmacokinetics,",
    "Pharmacodynamics, and Safety of Liposomal Bupivacaine for Sciatic",
    "Nerve Block in the Popliteal Fossa for Bunionectomy.",
    "J Clin Pharmacol. 2025;65(4):441-451. doi:10.1002/jcph.6159.",
    "PMID: 39520051. PMCID: PMC11937984.",
    "Pharmacokinetic layer: see modellib('Sessler_2025_bupivacaine').",
    sep = " "
  )
  vignette <- "Sessler_2025_bupivacaine"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ng/mL (bupivacaine; PD output prob_sensory_block is probability in 0-1)"
  )

  dosing <- c("depot", "depot2", "depot3")

  compartmentData <- list(
    depot = list(analyte = "bupivacaine", units = "mg", specimen = "administration site", verified = TRUE),
    depot2 = list(analyte = "bupivacaine", units = "mg", specimen = "administration site", verified = TRUE),
    depot3 = list(analyte = "bupivacaine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "bupivacaine", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "bupivacaine", units = "mg", specimen = "plasma", verified = TRUE),
    effect = list(analyte = "bupivacaine", units = "ng/mL", specimen = "not applicable", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 39L,
    n_studies = 1L,
    age_mean_by_cohort = "48 (SD 11) to 51 (SD 12) years across 4 cohorts (enrolled n = 45)",
    bmi_range = "18-40 kg/m^2 (eligibility); cohort means 28-30 kg/m^2",
    sex_female_pct = 80,
    race_ethnicity = c(White = 71.1, Black = 20.0, Asian = 8.9),
    disease_state = "Adults (ASA I-III) undergoing bunionectomy with ultrasound-guided popliteal sciatic nerve block",
    dose_range = paste(
      "Single popliteal sciatic nerve block across 4 cohorts (free-base",
      "equivalent): LB 266 mg + BUPI HCl 50 mg (310 mg), LB 133 mg + BUPI HCl",
      "50 mg (177 mg), LB 266 mg (266 mg), or BUPI HCl 100 mg (89 mg)"
    ),
    regions = "USA (single center: First Surgical Hospital, Bellaire, TX)",
    notes = paste(
      "Demographics from Table 1 (safety set, n = 45). Exposure-response",
      "dataset for sensory block: 556 observations from 39 subjects (loss of",
      "sensation to pinprick along the sciatic nerve distribution). Post hoc",
      "PK parameters from the PK model (Table S1) drove individual plasma",
      "concentrations."
    )
  )

  ini({
    # Pharmacokinetic parameters carried forward from Table S1 (see
    # Sessler_2025_bupivacaine.R for full provenance).
    lrate_weibull <- log(1 / 58.1); label("Weibull liposome dissolution rate-scaling parameter, 1/MDT (1/h)") # Sessler 2025 Table S1: MDT = 58.1 h (RSE 4.7%); ra = 1/MDT
    lshape_weibull <- log(1.85); label("Weibull liposome dissolution shape factor, B (unitless)") # Sessler 2025 Table S1: B = 1.85 (RSE 3.3%)
    logitfrel <- log(0.928 / (1 - 0.928)); label("Logit liposomal retention fraction, Fret (fraction)") # Sessler 2025 Table S1: Fret = 0.928 (RSE 1.8%)
    lka <- fixed(log(3.51)); label("First-order absorption rate constant of free bupivacaine from BUPI HCl 100 mg cohort (1/h)") # Sessler 2025 Results & Table S1: ka = 3.51 h^-1 (held constant in final PK model)
    lcl <- log(13.5); label("Apparent clearance, CL/F (L/h)") # Sessler 2025 Table S1: CL/F = 13.5 L/h (RSE 5.9%)
    lvc <- log(171); label("Apparent central volume of distribution, Vc/F (L)") # Sessler 2025 Table S1: Vc/F = 171 L (RSE 14.8%)
    lvp <- log(91.9); label("Apparent peripheral volume of distribution, Vp/F (L)") # Sessler 2025 Table S1: Vp/F = 91.9 L (RSE 27.1%)
    lq <- log(30); label("Apparent intercompartmental clearance, Q/F (L/h)") # Sessler 2025 Table S1: Q/F = 30 L/h (RSE 59.4%)

    # Sensory block exposure-response parameters (Table S3 & Results).
    # Results: 'The Emax parameter was fixed at 1 due to the constraint of
    # the parameter space (probability cannot exceed 1).'
    lke0 <- log(3.18); label("Effect-compartment equilibration rate constant for sensory block, keq (1/h)") # Sessler 2025 Table S3: keq = 3.18 h^-1 (RSE 19.9%, 95% CI 1.94-4.41)
    lec50 <- log(32.9); label("Half-maximal effect-compartment concentration for sensory block, EC50 (ng/mL)") # Sessler 2025 Table S3: EC50 = 32.9 ng/mL (RSE 9.7%, 95% CI 26.6-39.2)
    lemax <- fixed(log(1)); label("Maximum probability of sensory block, Emax (fraction)") # Sessler 2025 Results (Exposure-Response Analysis): Emax = 1 (constrained by probability space)
    hill <- 1.57; label("Hill coefficient for sensory block sigmoidal Emax curve (unitless)") # Sessler 2025 Table S3: Hill Coefficient = 1.57 (RSE 9.0%, 95% CI 1.29-1.85; symmetric on linear scale)

    # Inter-individual variability variances: PK layer (Table S1)
    etalrate_weibull ~ 0.0609 # Sessler 2025 Table S1: 'omega^2 MDT' = 0.0609 (RSE 23.7%)
    etalvc ~ 0.321 # Sessler 2025 Table S1: 'omega^2 Vc' = 0.321 (RSE 36.1%)
    etalcl ~ 0.115 # Sessler 2025 Table S1: 'omega^2 CL' = 0.115 (RSE 33.9%)
    etalogitfrel ~ 1.23 # Sessler 2025 Table S1: 'omega^2 Fret' = 1.23 (RSE 44.6%)

    # Inter-individual variability variances: sensory block PD layer (Table S3)
    etalke0 ~ 1.99 # Sessler 2025 Table S3: 'omega^2 keq' = 1.99 (RSE 20.3%, 95% CI 1.20-2.78)
    etalec50 ~ 1.30 # Sessler 2025 Table S3: 'omega^2 EC50' = 1.30 (RSE 24.8%, 95% CI 0.666-1.93)

    # Placeholder residual error for Bernoulli binary endpoint (not from paper).
    addSd_prob_sensory_block <- fixed(0.001); label("Placeholder additive residual SD on sensory block probability; source likelihood is Bernoulli, not published (fraction)") # placeholder, not paper-derived; see vignette Assumptions and deviations
  })

  model({
    # 1. Individual PK parameters
    rate_weibull <- exp(lrate_weibull + etalrate_weibull)
    shape_weibull <- exp(lshape_weibull)
    logitfrel_ind <- logitfrel + etalogitfrel
    frel <- expit(logitfrel_ind)
    ka <- exp(lka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    vp <- exp(lvp)
    q <- exp(lq)

    # 2. Individual PD parameters (sensory block)
    ke0 <- exp(lke0 + etalke0)
    ec50 <- exp(lec50 + etalec50)
    emax <- exp(lemax)

    # 3. Micro-constants and Weibull dissolution hazard
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    kd <- 0
    if (t > 0) {
      kd <- shape_weibull * rate_weibull * (rate_weibull * t)^(shape_weibull - 1)
    }

    # 4. PK ODE system
    d/dt(depot) <- -kd * depot
    d/dt(depot2) <- kd * depot - ka * depot2
    d/dt(depot3) <- -ka * depot3
    d/dt(central) <- ka * (depot3 + depot2) - (k12 + kel) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- frel
    f(depot2) <- 1 - frel

    # Plasma concentration (ng/mL)
    Cc <- 1000 * central / vc

    # 5. Massless effect compartment (ng/mL) and sigmoidal Emax probability
    d/dt(effect) <- ke0 * (Cc - effect)
    effect_pos <- max(effect, 0)
    prob_sensory_block <- emax * effect_pos^hill / (ec50^hill + effect_pos^hill)

    prob_sensory_block ~ add(addSd_prob_sensory_block)
  })
}
