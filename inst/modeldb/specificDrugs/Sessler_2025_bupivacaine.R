Sessler_2025_bupivacaine <- function() {
  description <- paste(
    "Two-compartment population pharmacokinetic model with dual-phase",
    "Weibull-dissolution liposomal release and rapid first-order free-drug",
    "absorption for liposomal bupivacaine administered alone or admixed with",
    "immediate-release bupivacaine hydrochloride via ultrasound-guided",
    "popliteal sciatic nerve block in adults undergoing bunionectomy",
    "(Sessler 2025, NCT04002089). A liposomal bupivacaine dose splits at",
    "administration into a retained liposome fraction frel (dosed into",
    "depot, dissolving via a Weibull hazard into depot2) and an immediate",
    "burst fraction 1 - frel (dosed into depot2); co-administered or",
    "standalone bupivacaine hydrochloride (expressed as bupivacaine free-base",
    "mg, 88.8% of the HCl salt) is dosed into depot3. Free bupivacaine in",
    "depot2 and depot3 is absorbed into central at the same first-order rate",
    "constant ka (fixed from the bupivacaine HCl 100 mg cohort). No formal",
    "covariate analysis was conducted. Inter-individual variability is",
    "log-normal on the Weibull dissolution rate scale (1/MDT), CL/F, and",
    "Vc/F, and logit-normal on frel; residual error is proportional. This is",
    "the pharmacokinetic layer of a sequential PK/PD analysis; the motor and",
    "sensory nerve block models are modellib('Sessler_2025_bupivacaine_motor_block')",
    "and modellib('Sessler_2025_bupivacaine_sensory_block').",
    sep = " "
  )
  reference <- paste(
    "Sessler DI, Bao X, Leiman D, Song J, Chittenden J, Voelkner A,",
    "Turan A, Gadsden J. A Phase I Study of the Pharmacokinetics,",
    "Pharmacodynamics, and Safety of Liposomal Bupivacaine for Sciatic",
    "Nerve Block in the Popliteal Fossa for Bunionectomy.",
    "J Clin Pharmacol. 2025;65(4):441-451. doi:10.1002/jcph.6159.",
    "PMID: 39520051. PMCID: PMC11937984.",
    sep = " "
  )
  vignette <- "Sessler_2025_bupivacaine"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  # Liposomal bupivacaine dose (mg free base) is split across depot (retained
  # fraction frel) and depot2 (immediate burst fraction 1 - frel) by entering
  # the full liposomal dose into both compartments at t = 0. Immediate-release
  # bupivacaine HCl (mg free base: 50 mg HCl = 44.4 mg, 100 mg HCl = 88.8 mg)
  # is entered into depot3.
  dosing <- c("depot", "depot2", "depot3")

  compartmentData <- list(
    depot = list(analyte = "bupivacaine", units = "mg", specimen = "administration site", verified = TRUE),
    depot2 = list(analyte = "bupivacaine", units = "mg", specimen = "administration site", verified = TRUE),
    depot3 = list(analyte = "bupivacaine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "bupivacaine", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "bupivacaine", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 40L,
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
      "Demographics from Table 1 (safety set, n = 45; ASA I 67%, ASA II 33%).",
      "PK model dataset: 456 observations from 40 subjects (5 subjects in",
      "Cohort 1 excluded for incomplete PK data; 1 subject in Cohort 4",
      "excluded during model building for an inconsistent concentration-time",
      "profile, leaving 39 subjects in the final fit and exposure-response set)."
    )
  )

  ini({
    # Liposomal dissolution and burst release (Table S1).
    # The paper parameterizes Weibull dissolution by mean dissolution time
    # MDT = 58.1 h and shape factor B = 1.85; canonical lra = log(1/MDT) and
    # lgam1 = log(B) reproduce kd = (B/MDT) * (t/MDT)^(B - 1) identically.
    lrate_weibull <- log(1 / 58.1); label("Weibull liposome dissolution rate-scaling parameter, 1/MDT (1/h)") # Sessler 2025 Table S1: MDT = 58.1 h (RSE 4.7%, 95% CI 53-63.7); ra = 1/MDT
    lshape_weibull <- log(1.85); label("Weibull liposome dissolution shape factor, B (unitless)") # Sessler 2025 Table S1: B = 1.85 (RSE 3.3%, 95% CI 1.74-1.98)
    logitfrel <- log(0.928 / (1 - 0.928)); label("Logit liposomal retention fraction, Fret (fraction)") # Sessler 2025 Table S1: Fret = 0.928 (RSE 1.8%, 95% CI 0.889-0.954; symmetric on logit scale)

    # Free bupivacaine absorption and two-compartment disposition (Table S1).
    # Results (Population Pharmacokinetic Analysis): 'the bupivacaine
    # absorption rate constant was fixed to a value from the bupivacaine HCl
    # 100 mg cohort data to stabilize the pharmacokinetic model.'
    lka <- fixed(log(3.51)); label("First-order absorption rate constant of free bupivacaine from BUPI HCl 100 mg cohort (1/h)") # Sessler 2025 Results & Table S1: ka = 3.51 h^-1 (RSE 40.9%, 95% CI 1.68-7.31 in BUPI HCl 100 mg fit; held constant in final model)
    lcl <- log(13.5); label("Apparent clearance, CL/F (L/h)") # Sessler 2025 Table S1: CL/F = 13.5 L/h (RSE 5.9%, 95% CI 12.1-15.2)
    lvc <- log(171); label("Apparent central volume of distribution, Vc/F (L)") # Sessler 2025 Table S1: Vc/F = 171 L (RSE 14.8%, 95% CI 129-228)
    lvp <- log(91.9); label("Apparent peripheral volume of distribution, Vp/F (L)") # Sessler 2025 Table S1: Vp/F = 91.9 L (RSE 27.1%, 95% CI 55.2-153)
    lq <- log(30); label("Apparent intercompartmental clearance, Q/F (L/h)") # Sessler 2025 Table S1: Q/F = 30 L/h (RSE 59.4%, 95% CI 11.1-81)

    # Inter-individual variability variances (Table S1).
    # Since ra = 1/MDT and etalra is independent of other etas,
    # Var(log(1/MDT)) = Var(-log(MDT)) = omega^2_MDT = 0.0609.
    etalrate_weibull ~ 0.0609 # Sessler 2025 Table S1: 'omega^2 MDT' = 0.0609 (RSE 23.7%, 95% CI 0.0326-0.0892)
    etalvc ~ 0.321 # Sessler 2025 Table S1: 'omega^2 Vc' = 0.321 (RSE 36.1%, 95% CI 0.0934-0.548)
    etalcl ~ 0.115 # Sessler 2025 Table S1: 'omega^2 CL' = 0.115 (RSE 33.9%, 95% CI 0.0387-0.191)
    etalogitfrel ~ 1.23 # Sessler 2025 Table S1: 'omega^2 Fret' = 1.23 (RSE 44.6%, 95% CI 0.154-2.3; logit-normal variance)

    # Residual unexplained variability (Table S1).
    # Table S1 footnote: 'sigma_prop, variance of the proportional residual error'.
    propSd <- sqrt(0.0652); label("Proportional residual error SD (fraction)") # Sessler 2025 Table S1: sigma_prop variance = 0.0652 (RSE 12.7%, 95% CI 0.049-0.0815); SD = sqrt(0.0652) = 0.2553
  })

  model({
    # 1. Individual parameters
    rate_weibull <- exp(lrate_weibull + etalrate_weibull)
    shape_weibull <- exp(lshape_weibull)
    logitfrel_ind <- logitfrel + etalogitfrel
    frel <- expit(logitfrel_ind)
    ka <- exp(lka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    vp <- exp(lvp)
    q <- exp(lq)

    # 2. Micro-constants and Weibull dissolution hazard (Eq. 2)
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    kd <- 0
    if (t > 0) {
      kd <- shape_weibull * rate_weibull * (rate_weibull * t)^(shape_weibull - 1)
    }

    # 3. ODE system (Eq. 1): depot = LB, depot2 = FB, depot3 = B, central = C, peripheral1 = P
    d/dt(depot) <- -kd * depot
    d/dt(depot2) <- kd * depot - ka * depot2
    d/dt(depot3) <- -ka * depot3
    d/dt(central) <- ka * (depot3 + depot2) - (k12 + kel) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 4. Liposomal dose split: retained fraction into depot, burst fraction into depot2
    f(depot) <- frel
    f(depot2) <- 1 - frel

    # 5. Plasma concentration (dose in mg, Vc in L -> mg/L; x 1000 -> ng/mL)
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
