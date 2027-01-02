Yamaguchi_2024_ensitrelvir_highEC50 <- function() {
  description <- paste(
    "QSP (within-host antiviral drug-effect model, high-EC50 variant). Couples",
    "the SARS-CoV-2 viral-dynamic model of Yamaguchi et al. (2024, Ref 17;",
    "modellib('Yamaguchi_2024_covid19_viral_dynamics')) to the two-compartment",
    "population PK model of ensitrelvir (Ishibashi 2024, Ref 18;",
    "modellib('Ishibashi_2024_ensitrelvir')) through an Emax effect on viral",
    "clearance, fitted by Yamaguchi et al. (2024) to 10,477 viral-load samples",
    "from 1447 COVID-19 patients in the 125-mg and 250-mg arms of the phase",
    "II/III ensitrelvir programme. Ensitrelvir is assumed to promote the",
    "clearance c of both the infectious and non-infectious virus in proportion",
    "to the free plasma concentration: the clearance becomes c' = c * (1 +",
    "Emax * fu * Cp / (EC50 + fu * Cp) * exp(Teff * Tot)), where fu is the",
    "unbound fraction, Cp the plasma ensitrelvir concentration from the PK",
    "model, EC50 the free-concentration potency and Tot the time from symptom",
    "onset to treatment start (the maximum effect Emax applies at Tot = 0 and",
    "decays exponentially as treatment is delayed, Teff < 0). Nine ODE states:",
    "three apparent ensitrelvir PK compartments (depot, central, peripheral1)",
    "drive Cp, which modulates the six viral-dynamic states (target T, eclipse",
    "I1, infected I2, infectious virus Vi, non-infectious virus Vni, immune",
    "effector F). The observation is viral load log10(Vi + Vni). This is the",
    "HIGH-EC50 variant (EC50 = 0.127 umol/L, the least-antiviral in-vitro",
    "potency) and is the conservative model the authors used for the",
    "transmission-mitigation simulations; the companion low-EC50 variant",
    "(most-antiviral, modellib('Yamaguchi_2024_ensitrelvir_lowEC50')) uses the",
    "minimum in-vitro EC50. The viral-dynamic and",
    "PK parameters are fixed from Refs 17 and 18; only Emax, Teff, the IIV on",
    "Emax and the viral-load residual SD were estimated here (Table 2)."
  )
  reference <- paste(
    "Yamaguchi D, Saito MM, Hata A, Shimizu R, Miyazawa S, Baba T, Kubota R,",
    "Kitanishi Y. Modeling the Impact of Ensitrelvir on SARS-CoV-2 Dynamics",
    "and Its Application for Assessment of Transmission Mitigation of Patients",
    "with COVID-19. Infect Dis Ther. 2024;13(11):2377-2393.",
    "doi:10.1007/s40121-024-01046-6.",
    "Viral-dynamic backbone: Yamaguchi D, Shimizu R, Kubota R.",
    "CPT Pharmacometrics Syst Pharmacol. 2024;13(8):1354-1365;",
    "doi:10.1002/psp4.13164 (see Yamaguchi_2024_covid19_viral_dynamics).",
    "PK backbone: Ishibashi T, Shimizu R, Kubota R.",
    "Clin Pharmacokinet. 2024;63(12):1723-1734; doi:10.1007/s40262-024-01446-4",
    "(see Ishibashi_2024_ensitrelvir)."
  )
  vignette <- "Yamaguchi_2024_ensitrelvir"

  # depot, central, peripheral1, target and infected are canonical; eclipse,
  # virus_inf, virus_noninf and immune are paper-specific (carried from the
  # Yamaguchi_2024_covid19_viral_dynamics backbone, where the canonical
  # 'virus' pool is split into infectious and non-infectious species).
  paper_specific_compartments <- c(
    "eclipse",
    "virus_inf",
    "virus_noninf",
    "immune"
  )
  # etaltinf, etalp, etalimmpow are the viral-dynamic IIVs (fixed from Ref 17);
  # etalEmax is the drug-effect IIV (estimated here). etalka, etalcl, etalvc
  # are canonical PK IIVs.
  paper_specific_etas <- c("etaltime_infection_to_symptom_onset", "etalprod_virus", "etalimmpow", "etalEmax")

  paper_specific_parameters <- c(
    "limmpow",
    "limmpow_vaccinated",
    "lkinactivate_virus",
    "ltime_infection_to_symptom_onset",
    "ltinf_vaccinated"
  )
  units <- list(
    time = "day",
    dosing = "mg (oral ensitrelvir fumaric acid)",
    concentration = paste(
      "ug/mL for plasma ensitrelvir (Cp); cells/mL for target, eclipse and",
      "infected cells; virus/mL for the two virus species (observed as log10",
      "copies/mL viral load); arbitrary units for the immune effector"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "ensitrelvir", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "ensitrelvir", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "ensitrelvir", units = "mg", specimen = "plasma", verified = TRUE),
    target = list(
      analyte = "uninfected upper-respiratory-tract epithelial target cells",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    eclipse = list(
      analyte = "eclipse-phase (non-productively infected) epithelial cells",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    infected = list(
      analyte = "productively infected epithelial cells",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    virus_inf = list(analyte = "infectious SARS-CoV-2 virus", units = "virus/mL", specimen = "tissue", verified = TRUE),
    virus_noninf = list(
      analyte = "non-infectious SARS-CoV-2 virus",
      units = "virus/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    immune = list(
      analyte = "immune effector promoting loss of productively infected cells (latent, unitless level)",
      units = "arbitrary units",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric-style power covariate on CL/F and Vc/F of the ensitrelvir",
        "PK model, normalized to the 62.6 kg median (Table S2):",
        "CL/F = 0.211 * (WT/62.6)^0.521, Vc/F = 14.7 * (WT/62.6)^1.04.",
        "Transmission-mitigation simulations used a uniform 35-125 kg body",
        "weight (Methods)."
      ),
      source_name = "body weight"
    ),
    FED = list(
      description = "Fed-state indicator at the time of dosing",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (fasted / any other prandial state)",
      notes = paste(
        "Ka = 1.50 * (0.594 for food) * (0.362 for formulation) in the",
        "ensitrelvir PK model (Table S2); FED = 1 for administration within",
        "2 h after a meal. Same definition as Ishibashi_2024_ensitrelvir."
      ),
      source_name = "Food"
    ),
    FORM_TABLET = list(
      description = "Tablet-formulation indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (oral suspension)",
      notes = paste(
        "FORM_TABLET = 1 for the tablet, 0 for suspension (Table S2 Ka",
        "equation). Tablet is the clinical formulation. Same definition as",
        "Ishibashi_2024_ensitrelvir."
      ),
      source_name = "Formulation"
    ),
    SARS_VACCINATED = list(
      description = paste(
        "SARS-CoV-2 vaccination status: 1 = vaccinated, 0 = unvaccinated.",
        "Selects the unvaccinated vs vaccinated typical values of the",
        "infection-to-symptom-onset time (tinf) and the immune-effect power",
        "exponent (immpow) in the viral-dynamic backbone. 91.2% of the",
        "drug-effect analysis population was vaccinated (Table 1)."
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (unvaccinated)",
      notes = paste(
        "Vaccination history, not an antibody assay; see the",
        "Yamaguchi_2024_covid19_viral_dynamics backbone. Distinct from",
        "SARS_SEROPOS."
      ),
      source_name = "VAC"
    ),
    T_SYMPTOM_ONSET = list(
      description = paste(
        "Time from COVID-19 symptom onset to the first ensitrelvir dose (Tot).",
        "Scales the maximum drug effect through exp(Teff * Tot): the effect is",
        "maximal (Emax) when treatment starts at symptom onset and decays as",
        "it is delayed."
      ),
      units = "h",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Reported in the trial as 24-h categories; the median of each category",
        "was used as Tot, capped at 120 h for patients randomized > 120 h",
        "after onset (Methods). Supplied as a time-fixed per-subject covariate",
        "in hours; Teff carries the per-hour units so exp(Teff * Tot) is",
        "dimensionless."
      ),
      source_name = "Tot"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1447L,
    n_observations = 10477L,
    n_studies = 1L,
    age_range = "12.0-69.0 years (median 34.0).",
    weight_range = "35.0-156.0 kg (median 61.7).",
    sex_female_pct = 46.6,
    race_ethnicity = "Asian 1442 (99.7%), Other 5 (0.3%).",
    disease_state = paste(
      "Mild-to-moderate COVID-19 (125-mg and 250-mg ensitrelvir arms of the",
      "phase IIa/IIb/III programme). Variants: 1.7% Delta, 88.5% Omicron.",
      "Vaccinated 1320 (91.2%), unvaccinated 127 (8.8%)."
    ),
    dose_range = paste(
      "Ensitrelvir fumaric acid orally once daily for 5 days; 125-mg arm",
      "375 mg day 1 then 125 mg days 2-5, 250-mg arm 750 mg day 1 then 250 mg",
      "days 2-5. The plasma concentration Cp is simulated from the PK model."
    ),
    regions = "Japan and other Asian countries (phase II/III SCORPIO-SR programme).",
    notes = paste(
      "Viral load measured by RT-PCR (log10 copies/mL) from nasopharyngeal /",
      "nasal swab or saliva; data below the part-specific LLOQ (27.2%) were",
      "excluded. At randomization the mean (range) viral load was 6.79",
      "(2.21-8.81) log10 copies/mL. Fitted with NONMEM 7.4.4 (SAEM). This is",
      "the high-EC50 variant; the drug-effect parameters differ between the",
      "low- and high-EC50 fits (Table 2)."
    )
  )

  ini({
    # ---- Ensitrelvir PK model (Ishibashi 2024, Table S2; all FIXED) ----
    # Structural parameters in native per-hour units; converted to per-day in
    # model() to share the viral-dynamic time axis.
    lka <- fixed(log(1.50))
    label("Absorption rate constant, suspension/fasted reference (1/h)") # Table S2: Ka = 1.50 /h (fixed from Ishibashi 2024)
    lcl <- fixed(log(0.211))
    label("Apparent clearance CL/F at 62.6 kg (L/h)") # Table S2: CL/F = 0.211 /h (fixed)
    lvc <- fixed(log(14.7))
    label("Apparent central volume Vc/F at 62.6 kg (L)") # Table S2: Vc/F = 14.7 L (fixed)
    lq <- fixed(log(0.539))
    label("Apparent intercompartmental clearance Q/F (L/h)") # Table S2: Q/F = 0.539 /h (fixed)
    lvp <- fixed(log(2.50))
    label("Apparent peripheral volume Vp/F (L)") # Table S2: Vp/F = 2.50 L (fixed)
    cov_fed_ka <- fixed(0.594)
    label("Fed-state multiplicative factor on ka; power-form base (unitless)") # Table S2: effect of food on Ka = 0.594 (fixed)
    cov_form_tablet_ka <- fixed(0.362)
    label("Tablet-formulation multiplicative factor on ka; power-form base (unitless)") # Table S2: effect of formulation on Ka = 0.362 (fixed)
    cov_wt_cl <- fixed(0.521)
    label("Body-weight power exponent on CL/F (unitless)") # Table S2: effect of body weight on CL/F = 0.521 (fixed)
    cov_wt_vc <- fixed(1.04)
    label("Body-weight power exponent on Vc/F (unitless)") # Table S2: effect of body weight on Vc/F = 1.04 (fixed)

    # ---- Viral-dynamic model (Ref 17, Table S1; all FIXED) ----
    # tinf in days (Table S1 reports hours: 73 h unvaccinated, 86 h vaccinated).
    ltime_infection_to_symptom_onset <- fixed(log(3.0416667))
    label("Time from infection to symptom onset, unvaccinated (day)") # Table S1: tinf_unvaccinated = 73 h (fixed from Ref 17)
    ltinf_vaccinated <- fixed(log(3.5833333))
    label("Time from infection to symptom onset, vaccinated (day)") # Table S1: tinf_vaccinated = 86 h (fixed)
    lkinfect <- fixed(log(1.78e-3))
    label("Infection rate of target cells by infectious virus beta (mL/virion/day)") # Table S1: beta = 1.78e-3 /day (fixed)
    lprod_virus <- fixed(log(2.89e3))
    label("Production rate of infectious virus per infected cell p (virions/cell/day)") # Table S1: p = 2.89e3 /day (fixed)
    lkdeath_infected <- fixed(log(0.0266))
    label("Loss rate of productively infected cells delta (1/day)") # Table S1: delta = 0.0266 /day (fixed)
    lkinactivate_virus <- fixed(log(9.32e4))
    label("In-activation rate of infectious virus kia (1/day)") # Table S1 prints 0.0932; resolved to 9.32e4 /day via Ref 17 NONMEM code (see Yamaguchi_2024_covid19_viral_dynamics)
    lkel_virus <- fixed(log(3.92))
    label("Clearance rate of infectious and non-infectious virus c (1/day)") # Table S1: c = 3.92 /day (fixed; promoted by the drug effect below)
    limmpow <- fixed(log(0.295))
    label("Immune-effect power exponent, unvaccinated (unitless)") # Table S1: theta_unvaccinated = 0.295 (fixed)
    limmpow_vaccinated <- fixed(log(0.318))
    label("Immune-effect power exponent, vaccinated (unitless)") # Table S1: theta_vaccinated = 0.318 (fixed)
    lktr_eclipse <- fixed(log(3))
    label("Eclipse-to-productive transition rate k (1/day)") # Table S1: k = 3 /day (fixed)
    lkdeath_effector <- fixed(log(0.4))
    label("Loss rate of the immune effector dF (1/day)") # Table S1: df = 0.4 /day (fixed)
    ltarget0 <- fixed(log(1.33e5))
    label("Target cells at infection T(0) (cells/mL)") # Ref 17 Methods: T0 = 1.33e5 cells/mL (fixed initial condition)

    # ---- Drug effect (Table 2, low-EC50 model) ----
    # EC50 reported as 0.127 umol/L; converted to ug/mL with MW 647.95 g/mol
    # (ensitrelvir fumaric acid): 0.127 * 647.95 / 1000 = 0.08228965 ug/mL.
    lec50 <- fixed(log(0.08228965))
    label("Free-plasma EC50 for promotion of viral clearance (ug/mL)") # Table 2 high model: EC50 = 0.127 umol/L fixed; MW 647.95 g/mol
    lfu <- fixed(log(0.023))
    label("Unbound fraction of ensitrelvir fu (unitless)") # Methods: fu = 0.023 fixed from an in-vitro protein-binding study
    emax <- 12.9
    label("Maximum fractional promotion of viral clearance Emax (unitless)") # Table 2 high model: Emax = 12.9 (RSE 14.2%)
    slope_emax_symptom_onset_delay <- -0.0233
    label("Time effect on Emax per hour of treatment delay Teff (1/h)") # Table 2 high model: Teff = -0.0233 (RSE 9.1%)

    # ---- IIV ----
    # Viral-dynamic IIV (FIXED from Ref 17 Table S1), reported as CV% and
    # converted to log-normal variance omega^2 = log(1 + CV^2): tinf 19.3%,
    # p 15.9%, theta 9.5%.
    etaltime_infection_to_symptom_onset ~ fixed(0.03657202)
    etalprod_virus ~ fixed(0.02496672)
    etalimmpow ~ fixed(0.008984518)
    # PK IIV (FIXED from Ishibashi 2024 / Table S2), reported as SD on the log
    # scale: Ka 72.9% (0.729^2), CL/F 21.3%, Vc/F 14.7%, cov(CL,Vc) 0.0216.
    etalka ~ fixed(0.531441)
    etalcl + etalvc ~ fixed(
      0.045369,
      0.0216, 0.021609
    )
    # Drug-effect IIV (ESTIMATED), Emax CV 54.7% -> log(1 + 0.547^2).
    etalEmax ~ 0.261744

    addSd_viral_load <- 0.734
    label("Additive residual SD on log10 viral load (log10 copies/mL)") # Table 2 high model: viral-load RUV = 0.734 (RSE 1.1%)
  })

  model({
    # ---- Ensitrelvir PK (per-day axis; x24 converts the per-hour THETAs) ----
    ka <- (exp(lka + etalka) * cov_fed_ka^FED * cov_form_tablet_ka^FORM_TABLET) * 24
    cl <- exp(lcl + etalcl) * (WT / 62.6)^cov_wt_cl * 24
    vc <- exp(lvc + etalvc) * (WT / 62.6)^cov_wt_vc
    q <- exp(lq) * 24
    vp <- exp(lvp)
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Plasma ensitrelvir concentration Cc (mg / L = ug/mL; all PK params apparent).
    Cc <- central / vc

    # ---- Viral-dynamic parameters ----
    # Vaccination selects the unvaccinated / vaccinated typical values.
    time_infection_to_symptom_onset <- exp(
      ltime_infection_to_symptom_onset * (1 - SARS_VACCINATED) + ltinf_vaccinated * SARS_VACCINATED +
        etaltime_infection_to_symptom_onset
    )
    immpow <- exp(
      limmpow * (1 - SARS_VACCINATED) + limmpow_vaccinated * SARS_VACCINATED +
        etalimmpow
    )
    kinfect <- exp(lkinfect)
    prod_virus <- exp(lprod_virus + etalprod_virus)
    kdeath_infected <- exp(lkdeath_infected)
    kinactivate_virus <- exp(lkinactivate_virus)
    kel_virus <- exp(lkel_virus)
    ktr_eclipse <- exp(lktr_eclipse)
    kdeath_effector <- exp(lkdeath_effector)
    target0 <- exp(ltarget0)
    ec50 <- exp(lec50)
    fu <- exp(lfu)
    emaxi <- emax * exp(etalEmax)

    # Drug effect: free-concentration Emax promotion of viral clearance, scaled
    # by the exponential time effect of treatment delay (Eq. for c'). The
    # maximum effect emaxi applies at T_SYMPTOM_ONSET = 0 and decays with delay.
    drugeff <- emaxi * (fu * Cc) / (ec50 + fu * Cc) *
      exp(slope_emax_symptom_onset_delay * T_SYMPTOM_ONSET)
    ceff <- kel_virus * (1 + drugeff)

    # Equations 1-6 (per day); c is replaced by the drug-promoted clearance
    # ceff for both virus species. The immune-effector production coefficient
    # is 24/day, as in the viral-dynamic backbone (Ref 17 NONMEM code).
    d/dt(target) <- -kinfect * virus_inf * target
    d/dt(eclipse) <- kinfect * virus_inf * target - ktr_eclipse * eclipse
    d/dt(infected) <- ktr_eclipse * eclipse - kdeath_infected * (1 + immune^immpow) * infected
    d/dt(virus_inf) <- prod_virus * infected - kinactivate_virus * virus_inf - ceff * virus_inf
    d/dt(virus_noninf) <- kinactivate_virus * virus_inf - ceff * virus_noninf
    d/dt(immune) <- 24 * infected - kdeath_effector * immune

    target(0) <- target0
    eclipse(0) <- 0
    infected(0) <- 1 / 30
    virus_inf(0) <- 0
    virus_noninf(0) <- 0
    immune(0) <- 0

    # Observation: viral load is log10(Vi + Vni) (Eq. b). The 1e-10 guard
    # mirrors the NONMEM DEL constant for log10(0) at t = 0.
    viral_load <- log10(virus_inf + virus_noninf + 1e-10)
    viral_load ~ add(addSd_viral_load)
  })
}
