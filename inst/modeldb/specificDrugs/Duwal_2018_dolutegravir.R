Duwal_2018_dolutegravir <- function() {
  description <- paste(
    "QSP (systems-pharmacology PK-PD with HIV-1 viral dynamics). Dolutegravir",
    "(DTG) for HIV-1 pre- and post-exposure prophylaxis, from Duwal et al.",
    "2018. Two-compartment oral popPK model fitted to 17 healthy volunteers",
    "and 39 HIV-infected patients switching from efavirenz (parameterised here",
    "for healthy individuals, as used for prophylaxis: ka fixed 2.24 1/h;",
    "CL/F 0.85 L/h, Vc/F 17.7 L, Q/F 0.0082 L/h, Vp/F 0.73 L for a 70 kg",
    "subject; allometric weight scaling centred on 70 kg; correlated IIV on",
    "CL/F and Vc/F; combined proportional-additive residual error). Plasma",
    "DTG drives a sigmoid Emax inhibition of proviral integration",
    "(protein-binding-adjusted ex vivo IC50 = 89 nM, Hill coefficient 1.3,",
    "with log-normal parameter variability). Carries the expected-value",
    "(mean-field) ODEs of the three-state HIV-1 viral-replication reactions",
    "(free virus, early and productively infected T cells; uninfected T cells",
    "constant) and the closed-form prophylactic efficacy against a single",
    "transmitted virion at constant DTG concentration (Eqs. 1, 19-21;",
    "Figure 4A). The stochastic EXTRANDE simulations behind Figures 2 and",
    "4B-D are not reproduced."
  )
  reference <- paste(
    "Duwal S, Dickinson L, Khoo S, von Kleist M. Hybrid stochastic framework",
    "predicts efficacy of prophylaxis against HIV: An example with different",
    "dolutegravir prophylaxis schemes. PLoS Comput Biol.",
    "2018;14(6):e1006155. doi:10.1371/journal.pcbi.1006155. PMID 29902179.",
    "PMCID PMC6001963. PK structure from Eqs. (10)-(15), Figure 3A and",
    "Table 2 (ka fixed from Zhang et al., Br J Clin Pharmacol.",
    "2015;80:502-514, doi:10.1111/bcp.12639); direct effect from Eq. (9) and",
    "Methods 'Pharmacodynamic parameters'; viral dynamics from Eqs. (3)-(8)",
    "and Table 1 (adapted from von Kleist et al., PLoS Comput Biol.",
    "2010;6:e1000720, doi:10.1371/journal.pcbi.1000720); prophylactic",
    "efficacy from Eqs. (1) and (19)-(21)."
  )
  vignette <- "Duwal_2018_dolutegravir"

  # Dose in mg and volumes in L, so Cc is in mg/L (matching addSd = 0.0019 mg/L
  # in Table 2). Viral states are counts (virions, cells); an inoculum is dosed
  # into `virus` as a number of virions.
  paper_specific_parameters <- c("k_tcell_early_tcell_infected", "prod_virus_tcell")
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  dosing <- c("depot", "central", "virus")

  paper_specific_compartments <- c("tcell_early", "tcell_infected")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Results ('Pharmacokinetics of oral dolutegravir') states that",
        "allometric scaling centred on 70 kg was included as a fixed effect,",
        "without printing the exponents; standard allometric exponents (0.75",
        "on CL/F and Q/F, 1 on Vc/F and Vp/F) are used. Pooled cohort median",
        "76 kg (range 51-105 kg)."
      ),
      source_name = "weight"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in forward inclusion / backward elimination (Methods) and not retained. Pooled cohort median 47 years (range 26-68).",
      source_name = "age"
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in forward inclusion / backward elimination (Methods) and not retained. Pooled cohort median 26 kg/m^2.",
      source_name = "BMI"
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Screened in forward inclusion / backward elimination (Methods) and not retained. Pooled cohort: 14/56 (25%) female (12/17 healthy volunteers, 2/39 HIV patients).",
      source_name = "sex"
    ),
    RACE_WHITE = list(
      description = "Caucasian / White race indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-Caucasian)",
      notes = "Ethnicity was screened in forward inclusion / backward elimination (Methods) and not retained. Pooled cohort: 35/56 (62.5%) Caucasian (8/17 healthy volunteers, 27/39 HIV patients).",
      source_name = "ethnicity"
    ),
    HIV_POS = list(
      description = "HIV-1 infection status",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (HIV-negative healthy volunteer)",
      notes = paste(
        "Screened in covariate analysis (Methods) and not retained as a",
        "separate effect; five distinct CL/F values were estimated for healthy",
        "volunteers and weeks 1-4 post-efavirenz switch in HIV patients, with",
        "a separate proportional residual error (0.402, RSE 24.2%) for HIV",
        "patients, but only the healthy-volunteer CL/F is reported in Table 2."
      ),
      source_name = "HIV status"
    ),
    FED = list(
      description = "Food consumption within 3 hours of drug intake",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no food within 3 h)",
      notes = "Screened in forward inclusion / backward elimination (Methods) and not retained.",
      source_name = "food consumption within 3 hours of drug intake"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "dolutegravir", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "dolutegravir", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "dolutegravir", units = "mg", specimen = "plasma", verified = TRUE),
    virus = list(
      analyte = "free infectious HIV-1 virions",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    tcell_early = list(
      analyte = "early infected T cells, pre-integration",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tcell_infected = list(
      analyte = "productively infected T cells",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 56,
    n_studies = 2,
    age_range = "26-68 years",
    age_median = "47 years",
    weight_range = "51-105 kg",
    weight_median = "76 kg",
    bmi_median = "26 kg/m^2",
    sex_female_pct = 25,
    race_ethnicity = c(Caucasian = 62.5, `Non-Caucasian` = 37.5),
    disease_state = paste(
      "Pooled PK fit from 17 HIV-negative healthy volunteers (12 female, 8",
      "Caucasian) and 39 virologically suppressed HIV-1-infected adults",
      "(viral load < 40 copies/mL; 2 female, 27 Caucasian) switched from",
      "efavirenz-based therapy; Table 2 and all prophylaxis simulations use",
      "the healthy-volunteer PK parameter set"
    ),
    dose_range = "Dolutegravir 50 mg orally once daily (fitted); 2, 10 and 50 mg simulated for prophylaxis",
    n_observations = "354 plasma concentrations (270 from 17 healthy volunteers 0-216 h post-final dose after 10 days of 50 mg OD; 84 sparse samples 1-25.75 h post-dose at weeks 1-4 post-switch from 39 HIV patients)",
    notes = paste(
      "Study 1: Elliot et al., J Antimicrob Chemother 2016;71:1031-1036",
      "(17 healthy volunteers). Study 2: Bracchi et al., HIV Drug Therapy",
      "Glasgow 2016 Abstract P209 (39 HIV patients switched from efavirenz).",
      "Demographics from Methods ('Parameter and model inference') and",
      "Results ('Pharmacokinetics of oral dolutegravir'). Post-switch week",
      "1-4 CL/F estimates for HIV patients were not published in the article;",
      "the viral-dynamics and PD parameters come from the literature",
      "(Table 1; Methods 'Pharmacodynamic parameters')."
    )
  )

  ini({
    # ---- PK (Methods 'Final PK model', Table 2; 70 kg healthy individual) --
    lka <- fixed(log(2.24)); label("Absorption rate constant ka, from Zhang 2015 (1/h)") # Table 2 legend, ka fixed to 2.24 h-1 (ref 88)
    lcl <- log(0.85); label("Apparent oral clearance CL/F for a 70 kg healthy individual (L/h)") # Table 2, CL/Fbio = 0.85 L/h
    lvc <- log(17.7); label("Apparent central volume of distribution Vc/F for a 70 kg healthy individual (L)") # Table 2, Vc/Fbio = 17.7 L
    lq <- log(0.0082); label("Apparent intercompartmental clearance Q/F for a 70 kg healthy individual (L/h)") # Table 2, Q/Fbio = 0.0082 L/h
    lvp <- log(0.73); label("Apparent peripheral volume of distribution Vp/F for a 70 kg healthy individual (L)") # Table 2, Vp/Fbio = 0.73 L
    cov_wt_cl_q <- fixed(0.75); label("Allometric exponent of WT/70 on CL/F and Q/F; assumed standard (unitless)") # Results 'Pharmacokinetics of oral dolutegravir', allometric scaling centred on 70 kg
    cov_wt_vc_vp <- fixed(1); label("Allometric exponent of WT/70 on Vc/F and Vp/F; assumed standard (unitless)") # Results 'Pharmacokinetics of oral dolutegravir', allometric scaling centred on 70 kg

    # ---- Direct PD effect (Methods 'Pharmacodynamic parameters', Eq. 9) ----
    lic50 <- fixed(log(89)); label("Protein-binding-adjusted plasma IC50 for integrase inhibition (nM)") # Methods 'Pharmacodynamic parameters', IC50 = 89 nM (CV 25.3%, ref 23)
    hill <- fixed(1.3); label("Hill coefficient m for dolutegravir direct effect (unitless)") # Methods 'Pharmacodynamic parameters', m = 1.3 (CV 15.3%, ref 23)

    # ---- Viral dynamics (Methods 'Viral dynamics', Table 1; rates in 1/day) -
    kprod_tcell_uninfected <- fixed(2e9); label("Production of uninfected T cells lambdaT (cells/day)") # Table 1, lambdaT = 2e9 (ref 82)
    kdeath_tcell_uninfected <- fixed(0.02); label("Death rate of uninfected T cells deltaT (1/day)") # Table 1, deltaT = 0.02 (ref 83)
    kdeath_tcell_early <- fixed(0.02); label("Death rate of early infected T cells deltaT1 (1/day)") # Table 1, deltaT1 = 0.02 (ref 83)
    kdeath_tcell_infected <- fixed(1); label("Death rate of productively infected T cells deltaT2 (1/day)") # Table 1, deltaT2 = 1 (ref 84)
    kdeg_pic_tcell <- fixed(0.35); label("Intracellular destruction of pre-integration complex deltaPIC (1/day)") # Table 1, deltaPIC = 0.35 (refs 35, 85)
    k_tcell_early_tcell_infected <- fixed(0.35); label("Proviral integration rate k (1/day)") # Table 1, k = 0.35 (ref 35)
    kinfect_tcell <- fixed(8e-12); label("Infection rate of T cells beta (1/(day*virion))") # Table 1, beta = 8e-12 (ref 86)
    prod_virus_tcell <- fixed(670); label("Infectious virions released per productively infected T cell NT (1/day)") # Table 1, NT = 670 (refs 24, 83)
    cl_virus_naive <- fixed(2.3); label("Clearance rate of free virus in a virus-naive individual CL(naive) (1/day)") # Table 1, CL(naive) = 2.3 (refs 10, 28)
    prob_reverse_transcription <- fixed(0.5); label("Probability of completing reverse transcription without drug rho_rev (unitless)") # Methods 'Viral dynamics', rho_rev = 0.5 (refs 34, 35)

    # ---- Between-subject variability (Table 2; Methods 'Pharmacodynamic parameters')
    # Log-normal, CV = 100 * sqrt(exp(sigma^2) - 1) (Table 2 legend), so
    # sigma^2 = log(1 + CV^2):
    #   CL/Fbio CV 16.9%: log(1 + 0.169^2) = 0.028161
    #   Vc/Fbio CV 16.4%: log(1 + 0.164^2) = 0.026541
    #   cov(CL/Fbio, Vc/Fbio) 11.3%: log(1 + 0.113^2) = 0.012688 (r = 0.464)
    etalcl + etalvc ~ c(0.028161, 0.012688, 0.026541) # Table 2, CL/Fbio CV 16.9%, Vc/Fbio CV 16.4%, covariance 11.3%
    # Ex vivo PD variability from Methods 'Pharmacodynamic parameters':
    #   IC50 CV 25.3%: log(1 + 0.253^2) = 0.062044
    #   m CV 15.3%: log(1 + 0.153^2) = 0.023139
    etalic50 ~ fixed(0.062044) # Methods 'Pharmacodynamic parameters', IC50 CV = 25.3%
    etahill ~ fixed(0.023139) # Methods 'Pharmacodynamic parameters', m CV = 15.3%

    # ---- Residual error (Table 2 legend, healthy volunteers, Eq. 10) --------
    propSd <- 0.213; label("Proportional residual error, healthy volunteers (fraction)") # Table 2 legend, sigma = 0.213 (RSE 37.2%)
    addSd <- 0.0019; label("Additive residual error, healthy volunteers (mg/L)") # Table 2 legend, sigma_tilde = 0.0019 mg/L (RSE 40.9%)
  })

  model({
    # ---- 1. Individual PK parameters ----------------------------------------
    wt_cl <- (WT / 70)^cov_wt_cl_q
    wt_v <- (WT / 70)^cov_wt_vc_vp
    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * wt_cl
    vc <- exp(lvc + etalvc) * wt_v
    q <- exp(lq) * wt_cl
    vp <- exp(lvp) * wt_v

    # ---- 2. Micro-constants -------------------------------------------------
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # ---- 3. PK ODEs (Eqs. 12-15, Figure 3A) ---------------------------------
    # Eqs. 13-14 write Z2 = central / vc and Z3 = peripheral1 / vc, which are
    # algebraically identical to the standard mass-balance amount ODEs below.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    Cc <- central / vc

    # ---- 4. Direct PD effect on proviral integration (Eq. 9) ----------------
    # Dolutegravir free-acid molar mass (419.38 g/mol) converts IC50 from nM to
    # mg/L so it matches Cc: nM * (g/mol) * 1e-6 = mg/L.
    mw_dtg <- 419.38
    ic50 <- exp(lic50 + etalic50) * mw_dtg * 1e-6
    hill_i <- hill * exp(etahill)
    cpos <- max(Cc, 0)
    eta_d <- cpos^hill_i / (ic50^hill_i + cpos^hill_i)

    # ---- 5. Viral dynamics (Eqs. 3-8, Table 1; rates in 1/day, divided by 24)
    # Expected values of the six stochastic reactions, linear in the viral
    # states because uninfected T cells are held at Tu = lambdaT / deltaT.
    # Dolutegravir inhibits proviral integration (a5: T1 -> T2) by (1 - eta_d).
    tu <- kprod_tcell_uninfected / kdeath_tcell_uninfected
    cl_t <- (1 / prob_reverse_transcription - 1) * kinfect_tcell
    r_clr <- cl_virus_naive + cl_t * tu
    r_inf <- kinfect_tcell * tu
    r_int <- (1 - eta_d) * k_tcell_early_tcell_infected
    d/dt(virus) <- (prod_virus_tcell * tcell_infected - (r_clr + r_inf) * virus) / 24
    d/dt(tcell_early) <- (r_inf * virus - (kdeg_pic_tcell + kdeath_tcell_early + r_int) * tcell_early) / 24
    d/dt(tcell_infected) <- (r_int * tcell_early - kdeath_tcell_infected * tcell_infected) / 24

    # ---- 6. Prophylactic efficacy at constant concentration (Eqs. 1, 19-21) -
    # For a single transmitted virion (Y0 = [1, 0, 0]) under constant drug D:
    #   R0 = (a4 / (a1 + a4)) * (a5(D) / (a2 + a5(D))) * (a6 / a3)
    #   1 - PE(V^, D) = max(0, (a4/(a1+a4)) * (a5(D)/(a2+a5(D))) - a3/a6)
    # Written in the difference form so it stays finite as r_int -> 0.
    p_v_t1 <- r_inf / (r_clr + r_inf)
    p_inf_0 <- max(0, p_v_t1 * (k_tcell_early_tcell_infected / (kdeg_pic_tcell + kdeath_tcell_early + k_tcell_early_tcell_infected)) - kdeath_tcell_infected / prod_virus_tcell)
    p_inf_d <- max(0, p_v_t1 * (r_int / (kdeg_pic_tcell + kdeath_tcell_early + r_int)) - kdeath_tcell_infected / prod_virus_tcell)
    phi <- 1 - p_inf_d / p_inf_0

    # ---- 7. Observation -----------------------------------------------------
    Cc ~ prop(propSd) + add(addSd)
  })
}
