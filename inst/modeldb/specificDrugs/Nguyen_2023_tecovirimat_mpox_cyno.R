Nguyen_2023_tecovirimat_mpox_cyno <- function() {
  description <- paste(
    "Preclinical (cynomolgus macaque). Mechanistic PK/PD model of oral",
    "tecovirimat against intravenous mpox (Zaire 79) infection in cynomolgus",
    "macaques (Nguyen 2023). Tecovirimat plasma PK is the infected-macaque",
    "two-compartment model of Leeds 2013 as reprinted in Nguyen 2023 S2 Table",
    "(first-order absorption after a lag time, allometric weight scaling about",
    "3.105 kg and power effects of the mg/kg dose level on ka, CL/F and Vc/F);",
    "an effect compartment (ke0) drives a Emax model (Emax = 1, Hill = 1) that",
    "inhibits viral production. Blood viral dynamics follow a",
    "target-cell-limited model with an eclipse phase and an inoculum",
    "compartment: target cells ('target') are infected by infectious virus",
    "('virus') or by the inoculum ('virus_inoculum', cleared at rate cI) into",
    "eclipse-phase cells ('eclipse'), which become productively infected cells",
    "('infected') at rate k and die at rate delta; produced virions are",
    "infectious with proportion mu ('virus') or non-infectious ('virus_ni'),",
    "both cleared at rate c. beta is derived from R0 = beta * p * T0 * mu /",
    "(c * delta). Time is days since inoculation; the observed blood viral load",
    "(log10 copies/mL) is the sum of the three virion pools. The human",
    "projection that reuses ke0 and EC50 is",
    "modellib('Nguyen_2023_tecovirimat_mpox_human')."
  )
  reference <- paste(
    "Nguyen BT, Marc A, Suner C, Marks M, Ubals M, Hernandez-Rodriguez A,",
    "Melendez MA, The Movie Group, Hruby DE, Russo AT, Mentre F, Mitja O,",
    "Grosenbach DW, Guedj J. (2023). Early administration of tecovirimat",
    "shortens the time to mpox clearance in a model of human infection.",
    "PLoS Biol 21(12):e3002249. doi:10.1371/journal.pbio.3002249.",
    "PK model from Leeds JM et al. (2013) Antimicrob Agents Chemother",
    "57(3):1136-1143, doi:10.1128/AAC.00959-12; see",
    "modellib('Leeds_2013_tecovirimat_cyno').",
    sep = " "
  )
  vignette <- "Nguyen_2023_tecovirimat_mpox"

  paper_specific_compartments <- c("eclipse", "virus_ni", "virus_inoculum")
  paper_specific_parameters <- c("lcinoc", "lprod_virus_rbase_target", "vinoc0", "f_virus_infectious")

  units <- list(
    time = "day",
    dosing = "mg",
    concentration = paste(
      "ng/mL (tecovirimat Cc and effect compartment); blood viral load in",
      "copies/mL, observed as log10 copies/mL; target, eclipse and infected",
      "in cells/mL"
    )
  )

  dosing <- "depot"

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric scaling of the tecovirimat PK (exponent 0.75 on CL/F and Q/F, 1 on Vc/F and Vp/F) about 3.105 kg, exactly as printed in Nguyen 2023 S2 Table (infected NHP column). Study animals weighed 2.8-4.0 kg.",
      source_name = "wt"
    ),
    DOSE_TECOVIRIMAT_MGKG = list(
      description = "Administered tecovirimat dose level, expressed per kg body weight.",
      units = "mg/kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed within a dosing regimen; the study arms received 3, 10 or 20 mg/kg/day. Enters as power functions normalised to 10 mg/kg on ka, CL/F and Vc/F (Nguyen 2023 S2 Table footnote: 'dose: dose level in mg/kg'). The amount actually administered is the event-table `amt` in mg (dose level x body weight).",
      source_name = "dose"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "tecovirimat", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "tecovirimat", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "tecovirimat", units = "mg", specimen = "plasma", verified = TRUE),
    effect = list(
      analyte = "tecovirimat (effect-site concentration)",
      units = "ng/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    target = list(
      analyte = "uninfected target cells susceptible to mpox infection",
      units = "cells/mL",
      specimen = "whole blood",
      verified = TRUE
    ),
    eclipse = list(
      analyte = "eclipse-phase (non-productively) mpox-infected cells",
      units = "cells/mL",
      specimen = "whole blood",
      verified = TRUE
    ),
    infected = list(
      analyte = "productively mpox-infected cells",
      units = "cells/mL",
      specimen = "whole blood",
      verified = TRUE
    ),
    virus = list(
      analyte = "infectious mpox virions produced de novo (DNA copies)",
      units = "copies/mL",
      specimen = "whole blood",
      verified = TRUE
    ),
    virus_ni = list(
      analyte = "non-infectious mpox virions produced de novo (DNA copies)",
      units = "copies/mL",
      specimen = "whole blood",
      verified = TRUE
    ),
    virus_inoculum = list(
      analyte = "mpox virions of the intravenous inoculum (DNA copies)",
      units = "copies/mL",
      specimen = "whole blood",
      verified = TRUE
    )
  )

  population <- list(
    species = "cynomolgus macaque (Macaca fascicularis)",
    n_subjects = 24L,
    n_studies = 1L,
    age_range = "2-4 years",
    weight_range = "2.8-4.0 kg",
    sex_female_pct = 50,
    disease_state = "Lethal intravenous mpox infection (5 x 10^7 pfu of the Zaire 79 strain on day 0); all untreated animals were euthanised between days 12 and 16.",
    dose_range = "Vehicle or oral tecovirimat 3, 10 or 20 mg/kg/day for 14 days from day 4 post-infection (4 groups of 3 males and 3 females).",
    notes = paste(
      "Blood viral loads on days 0 (just after inoculation), 3, 6, 9, 12,",
      "15, 18, 21, 24 and 28; plasma tecovirimat before dosing and 0.5-24 h",
      "after dosing on days 4, 10 and 17. PK and viral dynamics were fitted",
      "simultaneously with SAEM in Monolix. Study described in Jordan 2009",
      "(Antimicrob Agents Chemother 53:1817-1822); design from Nguyen 2023",
      "Materials and methods 'Study design' and 'Blood sampling'."
    )
  )

  ini({
    # Tecovirimat plasma PK, mpox-infected macaques -- Nguyen 2023 S2 Table,
    # infected NHP column (the Leeds 2013 infected-animal values). Typical
    # values at WT = 3.105 kg and a 10 mg/kg dose level; rates printed per
    # hour and converted to per day in model().
    lka <- log(0.868); label("Absorption rate constant ka at 10 mg/kg (1/h)") # S2 Table infected NHP 'ka (per hour)' = 0.868 x (dose/10)^0.160
    ltlag <- log(0.302); label("Absorption lag time Tlag (h)") # S2 Table infected NHP 'Tlag (hours)' = 0.302 (IIV NA)
    lcl <- log(2.809); label("Apparent clearance CL/F at WT = 3.105 kg and 10 mg/kg (L/h)") # S2 Table infected NHP 'CL/F (liters/hour)' = 2.809 x (wt/3.105)^0.75 x (dose/10)^0.093
    lvc <- log(20.054); label("Apparent central volume Vc/F at WT = 3.105 kg and 10 mg/kg (L)") # S2 Table infected NHP 'Vc/F (liters)' = 20.054 x (wt/3.105)^1 x (dose/10)^0.623
    lq <- log(3.244); label("Apparent intercompartmental clearance Q/F at WT = 3.105 kg (L/h)") # S2 Table infected NHP 'Q/F (liters/hour)' = 3.244 x (wt/3.105)^0.75
    lvp <- log(13.34); label("Apparent peripheral volume Vp/F at WT = 3.105 kg (L)") # S2 Table infected NHP 'Vp/F (liters)' = 13.34 x (wt/3.105)^1
    cov_wt_cl_q <- fixed(0.75); label("Allometric exponent on CL/F and Q/F (unitless)") # S2 Table infected NHP CL/F and Q/F formulae, exponent 0.75
    cov_wt_vc_vp <- fixed(1); label("Allometric exponent on Vc/F and Vp/F (unitless)") # S2 Table infected NHP Vc/F and Vp/F formulae, exponent 1
    cov_dose_tecovirimat_mgkg_ka <- 0.160; label("Power exponent on (dose / 10 mg/kg) for ka (unitless)") # S2 Table infected NHP 'ka': (dose/10)^0.160
    cov_dose_tecovirimat_mgkg_cl <- 0.093; label("Power exponent on (dose / 10 mg/kg) for CL/F (unitless)") # S2 Table infected NHP 'CL/F': (dose/10)^0.093
    cov_dose_tecovirimat_mgkg_vc <- 0.623; label("Power exponent on (dose / 10 mg/kg) for Vc/F (unitless)") # S2 Table infected NHP 'Vc/F': (dose/10)^0.623

    # Concentration-effect relationship -- S1 Table.
    lke0 <- log(4.0e-3); label("Plasma-to-effect-compartment rate constant ke0 (1/day)") # S1 Table 'ke0 (per day)' = 4.0 x 10^-3 (RSE 61.2%)
    lec50 <- log(1.6); label("Effect-site tecovirimat concentration inhibiting 50% of viral production EC50 (ng/mL)") # S1 Table 'EC50 (ng/mL)' = 1.6 (RSE 43.7%)
    hill <- fixed(1); label("Hill coefficient of the tecovirimat effect (unitless)") # Materials and methods 'Assumptions on parameter values': h fixed to 1

    # Blood viral dynamics -- S1 Table and 'Assumptions on parameter values'.
    lreproduction_basic <- log(3.94); label("Within-host basic reproduction number R0 (unitless)") # S1 Table 'R0' = 3.94 (RSE 16.3%)
    lprod_virus_rbase_target <- log(2.5e8); label("Product p x T0 of production rate and target cells (copies/mL/day)") # S1 Table 'pT0 (copies/mL/day)' = 2.5 x 10^8 (RSE 95.4%)
    lkdeath_infected <- log(0.3); label("Loss rate of productively infected cells delta (1/day)") # S1 Table 'delta (cells/day)' = 0.3 (RSE 16.2%)
    f_virus_infectious <- 0.09; label("Proportion of produced virions that are infectious mu (fraction)") # S1 Table 'mu' = 0.09 (RSE 24.7%)
    lktr_eclipse <- fixed(log(4 / 3)); label("Eclipse-to-productive transition rate k (1/day)") # back-solved from the deposited predictions (S1 Data, Data E); the text states k = 4 per day, see vignette
    lkel_virus <- fixed(log(10)); label("Clearance rate of virions produced de novo c (1/day)") # Materials and methods 'Assumptions on parameter values': c fixed to 10 virions/day
    lcinoc <- fixed(log(20)); label("Clearance rate of inoculum virions cI (1/day)") # Materials and methods 'Assumptions on parameter values': ci fixed to 20 virions/day
    target0 <- fixed(1e5); label("Target cells at infection T0 (cells/mL)") # Materials and methods 'Assumptions on parameter values': T0 fixed to 10^5 cells/mL
    vinoc0 <- fixed(10^6.27152); label("Inoculum viral load at infection VS(0) (copies/mL)") # S1 Data, Data A and Data E: every predicted curve starts at 6.27152 log10 copies/mL

    # Inter-individual variability. Tecovirimat PK: S2 Table infected NHP
    # 'IIV (%)' read as the SD of the log-normal random effect, as for
    # Leeds_2013_tecovirimat_cyno. Viral dynamics and ke0: Monolix omegas
    # are SDs of the log-normal random effects (S1 Table), so variance =
    # omega^2. R0, mu and EC50 carry no IIV (S1 Table).
    etalka ~ 0.0121 # S2 Table infected NHP 'ka' IIV = 11%; 0.11^2
    etalcl ~ 0.0961 # S2 Table infected NHP 'CL/F' IIV = 31%; 0.31^2
    etalvc ~ 0.2209 # S2 Table infected NHP 'Vc/F' IIV = 47%; 0.47^2
    etalq ~ 0.5625 # S2 Table infected NHP 'Q/F' IIV = 75%; 0.75^2
    etalvp ~ 0.3025 # S2 Table infected NHP 'Vp/F' IIV = 55%; 0.55^2
    etalprod_virus_rbase_target ~ 2.6244 # S1 Table 'omega p' = 1.62; 1.62^2
    etalkdeath_infected ~ 0.1681 # S1 Table 'omega delta' = 0.41; 0.41^2
    etalke0 ~ 0.5476 # S1 Table 'omega ke0' = 0.74; 0.74^2

    # Residual error. Tecovirimat plasma: S2 Table infected NHP, additive
    # printed in ug/L (= ng/mL). Blood viral load: additive on log10.
    addSd <- 0.133; label("Additive residual error on tecovirimat plasma concentration (ng/mL)") # S2 Table infected NHP 'Additive error' = 0.133 ug/L
    propSd <- 0.30; label("Proportional residual error on tecovirimat plasma concentration (fraction)") # S2 Table infected NHP 'Proportional error (%)' = 30
    addSd_log10_viral_load <- 0.52; label("Additive residual error on blood viral load (log10 copies/mL)") # S1 Table 'sigma add (log10 copies/mL)' = 0.52 (RSE 6.0%)
  })

  model({
    # Tecovirimat PK; per-hour rates and the lag time converted to days.
    dose_term <- DOSE_TECOVIRIMAT_MGKG / 10
    ka <- 24 * exp(lka + etalka) * dose_term^cov_dose_tecovirimat_mgkg_ka
    tlag <- exp(ltlag) / 24
    cl <- 24 * exp(lcl + etalcl) * (WT / 3.105)^cov_wt_cl_q * dose_term^cov_dose_tecovirimat_mgkg_cl
    vc <- exp(lvc + etalvc) * (WT / 3.105)^cov_wt_vc_vp * dose_term^cov_dose_tecovirimat_mgkg_vc
    q <- 24 * exp(lq + etalq) * (WT / 3.105)^cov_wt_cl_q
    vp <- exp(lvp + etalvp) * (WT / 3.105)^cov_wt_vc_vp

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    ke0 <- exp(lke0 + etalke0)
    ec50 <- exp(lec50)

    # Viral dynamics. beta follows from R0 = beta * p * T0 * mu / (c * delta)
    # (Materials and methods, Equation 1 block); R0 carries no IIV, so beta
    # varies with p and delta.
    R0 <- exp(lreproduction_basic)
    prod_virus_rbase_target <- exp(lprod_virus_rbase_target + etalprod_virus_rbase_target)
    kdeath_infected <- exp(lkdeath_infected + etalkdeath_infected)
    ktr_eclipse <- exp(lktr_eclipse)
    kel_virus <- exp(lkel_virus)
    cinoc <- exp(lcinoc)
    p <- prod_virus_rbase_target / target0
    beta <- R0 * kel_virus * kdeath_infected / (p * target0 * f_virus_infectious)

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    alag(depot) <- tlag

    # Dose in mg and volume in L give mg/L; x 1000 for ng/mL, the unit of EC50.
    Cc <- 1000 * central / vc

    # Effect compartment and inhibition of viral production (Equations 2).
    d/dt(effect) <- ke0 * (Cc - effect)
    eps <- effect^hill / (effect^hill + ec50^hill)

    # Target-cell-limited model with an eclipse phase and an inoculum
    # compartment (Equations 1 and 2).
    d/dt(target) <- -beta * virus * target - f_virus_infectious * beta * virus_inoculum * target
    d/dt(eclipse) <- beta * virus * target + f_virus_infectious * beta * virus_inoculum * target - ktr_eclipse * eclipse
    d/dt(infected) <- ktr_eclipse * eclipse - kdeath_infected * infected
    d/dt(virus) <- f_virus_infectious * p * (1 - eps) * infected - kel_virus * virus
    d/dt(virus_ni) <- (1 - f_virus_infectious) * p * (1 - eps) * infected - kel_virus * virus_ni
    d/dt(virus_inoculum) <- -cinoc * virus_inoculum - f_virus_infectious * beta * virus_inoculum * target
    target(0) <- target0
    virus_inoculum(0) <- vinoc0

    # Measured blood viral load: all three virion pools, in copies/mL.
    viral_load <- virus + virus_ni + virus_inoculum
    log10_viral_load <- log10(viral_load)

    Cc ~ add(addSd) + prop(propSd)
    log10_viral_load ~ add(addSd_log10_viral_load)
  })
}
