Lingas_2021_lassa_viraldynamics <- function() {
  description <- paste(
    "QSP (within-host viral dynamics). Preclinical (cynomolgus macaque).",
    "Target-cell-limited model with an eclipse phase and an innate",
    "immune-response ('refractory') mechanism, the first mathematical model",
    "of Lassa virus (LASV) dynamics and antiviral treatment, fitted by Lingas",
    "et al. (2021) to RNA viral load and infectious-titer kinetics in 24",
    "female cynomolgus macaques (Macaca fascicularis) infected with LASV",
    "strain Josiah and left untreated or treated with favipiravir (FPV) or",
    "ribavirin (RBV). Six ODE states: uninfected target cells 'target' (T,",
    "cells/mL) are infected by infectious virus at rate beta and enter the",
    "eclipse phase 'eclipse' (I1), convert at rate k to productively infected",
    "cells 'infected' (I2) that die at rate delta and produce p RNA copies per",
    "cell per day; a fraction mu of produced virus is infectious 'virus_inf'",
    "(Vi, TCID50/mL) and the remainder 'virus_non' (Vni) is non-infectious,",
    "both cleared at rate c. RNA viral load is Vi + Vni; viral titer is Vi.",
    "An innate immune effector 'immune' (F, produced by I2, eliminated at rate",
    "df) renders target cells refractory to infection at maximal rate phi with",
    "half-maximal level theta. The initial inoculum (D TCID50 diluted in a",
    "plasmatic volume vol) reaches the infection site via the Best et al.",
    "arrival term (a/vol)*D*exp(-(a+ct)*t). The paper reports R0 rather than",
    "beta; beta is derived in model() from R0 = beta*mu*p*T0/(c*delta). Both",
    "drugs act by making newly produced virus non-infectious (Eq 10b): the",
    "infectious fraction becomes mu*(1-epsFPV)*(1-epsRBV), with an Emax",
    "concentration-effect, sigmoid (Hill kappa) for FPV and kappa=1 for RBV,",
    "driven by the plasma-concentration covariates CP_FPV_UGML and CP_RBV_UGML",
    "(both 0 = untreated, the default). Time is days since infection.",
    "Fixed-effect values are the model-averaging medians of Table 2 (best",
    "single model kappa=5); drug PK was fixed from the literature and is",
    "supplied here as the concentration covariates rather than solved."
  )
  reference <- paste(
    "Lingas G, Rosenke K, Safronetz D, Guedj J.",
    "Lassa viral dynamics in non-human primates treated with favipiravir or",
    "ribavirin.",
    "PLoS Comput Biol. 2021;17(1):e1008535.",
    "doi:10.1371/journal.pcbi.1008535"
  )
  vignette <- "Lingas_2021_lassa_viraldynamics"

  paper_specific_compartments <- c(
    "eclipse",
    "infected",
    "virus_inf",
    "virus_non",
    "immune"
  )

  paper_specific_parameters <- c(
    "lbasic_reproduction_number",
    "lEC50FPV",
    "lEC50RBV",
    "lk_inoculum_transport",
    "ldose_inoculum",
    "lk_target_refractory",
    "lf_virus_infectious",
    "lk_eclipse_infected"
  )

  units <- list(
    time = "day",
    dosing = paste(
      "no dosing events; infection is seeded by the Best et al. inoculum",
      "source term (a/vol)*D*exp(-(a+ct)*t) at t=0, and the antiviral effect",
      "enters through the plasma-concentration covariates CP_FPV_UGML /",
      "CP_RBV_UGML"
    ),
    concentration = paste(
      "virus in TCID50/mL (infectious) and RNA copies/mL (total), observed as",
      "log10; cells/mL for target, eclipse and infected cells; arbitrary units",
      "for the immune response"
    )
  )

  covariateData <- list(
    CP_FPV_UGML = list(
      description = "Favipiravir plasma concentration driving the antiviral effect",
      units = "ug/mL",
      source_name = "CFPV",
      type = "continuous",
      notes = paste(
        "Time-varying covariate; 0 = untreated (default). In the NHP fits it",
        "is the literature-fixed favipiravir PK prediction (S1 Text, S1",
        "Table); in the human-dosing simulations (Fig 4) it is a constant",
        "residual concentration."
      )
    ),
    CP_RBV_UGML = list(
      description = "Ribavirin plasma concentration driving the antiviral effect",
      units = "ug/mL",
      source_name = "CRBV",
      type = "continuous",
      notes = paste(
        "Time-varying covariate; 0 = untreated (default). In the NHP fits it",
        "is the literature-fixed ribavirin one-compartment PK prediction (S1",
        "Table; average 3.6 ug/mL); in the human-dosing simulations (Fig 4D)",
        "it is a constant 15 ug/mL."
      )
    )
  )

  compartmentData <- list(
    target = list(
      analyte = "uninfected target cells susceptible to LASV infection",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    eclipse = list(
      analyte = "eclipse-phase (infected, not yet virus-producing) cells",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    infected = list(
      analyte = "productively infected cells",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    virus_inf = list(
      analyte = "infectious virus (TCID50; measured as viral titer)",
      units = "TCID50/mL",
      specimen = "plasma",
      verified = TRUE
    ),
    virus_non = list(
      analyte = "non-infectious virus (contributes to RNA viral load only)",
      units = "RNA copies/mL",
      specimen = "plasma",
      verified = TRUE
    ),
    immune = list(
      analyte = "innate immune effector rendering target cells refractory",
      units = "arbitrary units",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "cynomolgus macaque (Macaca fascicularis)",
    n_subjects = 24L,
    n_studies = 1L,
    age_range = "Not reported.",
    weight_range = "Not reported.",
    sex_female_pct = 100,
    race_ethnicity = "Not applicable (non-human primate).",
    disease_state = paste(
      "Experimental Lassa fever: each animal injected intramuscularly with a",
      "lethal dose of LASV strain Josiah (10^4 TCID50). N = 8 untreated",
      "controls, N = 8 ribavirin (loading 30 mg/kg then 10 mg/kg TID [N=4] or",
      "30 mg/kg QD [N=4]), N = 8 favipiravir (loading 300 mg/kg IV then 50",
      "mg/kg SC every 8 h [150 mg/kg/day TID, N=4] or 300 mg/kg QD [N=4]).",
      "Treatment started at D4 post-infection for 14 days."
    ),
    dose_range = paste(
      "Favipiravir 150 or 300 mg/kg/day; ribavirin 30 mg/kg/day; data",
      "reanalysed from Rosenke et al."
    ),
    regions = "Not applicable (preclinical).",
    notes = paste(
      "RNA viral load (copies/mL) and TCID50 titers sampled at days 0, 3, 6,",
      "9, 12, 15, 18, 24, 31, 42, 49, 56 and at death. qPCR LOQ 2.75 or 3.26",
      "log10 RNA copies/mL; titer LOD 2 log10 TCID50/mL. Fitted by SAEM in",
      "Monolix with BLQ handling; model averaging over the favipiravir Hill",
      "coefficient kappa (1-5). Only the product p*T0 is identifiable, so T0",
      "was fixed to 10^7 cells/mL (liver size proxy)."
    )
  )

  ini({
    lbasic_reproduction_number <- log(38.6)
    label("Basic reproduction number R0 (unitless)") # Table 2 (model averaging): R0 = 38.6 (95% CI 37.9-39.3)
    lk_target_refractory <- log(0.43)
    label("Maximal rate of conversion to refractory cells phi (1/day)") # Table 2: phi = 0.43 (0.31-0.54) 1/day
    lkdeath_infected <- log(0.11)
    label("Loss rate of productively infected cells delta (1/day)") # Table 2: delta = 1.1 x 10^-1 = 0.11 (0.105-0.112) 1/day
    lprod_virus <- log(58600)
    label("Viral production rate per infected cell p (copies/cell/day)") # Table 2: p = 5.86 x 10^4 (2.01-12.4 x 10^4) RNA copies/cell/day
    lec50_refractory_immune <- log(121.8)
    label("Immune-effector level for half-maximal refractory effect theta (unitless)") # Table 2: theta = 121.8 (0-393.7)
    lf_virus_infectious <- log(0.005)
    label("Proportion of produced virus that is infectious mu (fraction)") # Table 2: mu = 0.005 (0.004-0.006)
    lEC50FPV <- log(2.89)
    label("Favipiravir EC50 (ug/mL)") # Table 2: EC50_FPV = 2.89 (1.44-4.55) ug/mL
    lEC50RBV <- log(2.97)
    label("Ribavirin EC50 (ug/mL)") # Table 2: EC50_RBV = 2.97 (2.46-3.51) ug/mL

    hill_favipiravir <- fixed(5)
    label("Favipiravir concentration-effect Hill coefficient kappa (unitless)") # Methods / Table 2: kappa varied 1-5, best single model kappa = 5 (Fig 3)
    lk_inoculum_transport <- fixed(log(0.05))
    label("Inoculum transport rate to the infection site a (1/day)") # Table 2 (fixed): a = 0.05 1/day
    lk_eclipse_infected <- fixed(log(4))
    label("Eclipse-to-productive transition rate k (1/day)") # Table 2 (fixed): k = 4 1/day
    lkel_virus <- fixed(log(20))
    label("Virus clearance rate in plasma c (1/day)") # Table 2 (fixed): c = 20 1/day
    lkel_virus_transport <- fixed(log(20))
    label("Virus clearance rate during tissue transport ct (1/day)") # Methods 'Assumptions on fixed parameter values': ct fixed to same value as c = 20 1/day
    lv_plasma <- fixed(log(300))
    label("Plasmatic volume vol (mL)") # Table 2 (fixed): vol = 300 mL (macaque)
    ltarget0 <- fixed(log(1e7))
    label("Target cells at infection T(0) (cells/mL)") # Table 2 (fixed): T0 = 10^7 cells/mL (liver-size proxy; only p*T0 identifiable)
    lkdeath_immune <- fixed(log(0.4))
    label("Elimination rate of the immune effector df (1/day)") # Table 2 (fixed): df = 0.4 1/day
    ldose_inoculum <- fixed(log(1e4))
    label("Inoculum dose D (TCID50)") # Methods / study design: lethal inoculum D = 10^4 TCID50

    # Table 2 'Standard deviation of the random effect' column: only delta, p
    # and EC50_FPV retained a random effect (R0, phi, theta, mu and EC50_RBV
    # have SD 0). SD values are on the log scale, so variance = SD^2.
    etalkdeath_infected ~ 0.0169
    etalprod_virus ~ 0.1089
    etalEC50FPV ~ 0.9025

    addSd_log10_rna <- 0.642
    label("Additive residual SD on log10 RNA viral load (log10 copies/mL)") # Table 2: sigma_RNA = 0.642
    addSd_log10_titer <- 0.571
    label("Additive residual SD on log10 viral titer (log10 TCID50/mL)") # Table 2: sigma_TCID50 = 0.571
  })

  model({
    R0 <- exp(lbasic_reproduction_number)
    k_target_refractory <- exp(lk_target_refractory)
    kdeath_infected <- exp(lkdeath_infected + etalkdeath_infected)
    prod_virus <- exp(lprod_virus + etalprod_virus)
    ec50_refractory_immune <- exp(lec50_refractory_immune)
    f_virus_infectious <- exp(lf_virus_infectious)
    EC50FPV <- exp(lEC50FPV + etalEC50FPV)
    EC50RBV <- exp(lEC50RBV)
    a <- exp(lk_inoculum_transport)
    k_eclipse_infected <- exp(lk_eclipse_infected)
    kel_virus <- exp(lkel_virus)
    kel_virus_transport <- exp(lkel_virus_transport)
    v_plasma <- exp(lv_plasma)
    target0 <- exp(ltarget0)
    kdeath_immune <- exp(lkdeath_immune)
    D <- exp(ldose_inoculum)

    # R0 = beta*mu*p*T0 / (c*delta) (Eq 7), solved for the infection rate beta.
    # delta and p carry IIV, so beta is individual.
    beta <- R0 * kel_virus * kdeath_infected / (f_virus_infectious * prod_virus * target0)

    # Emax concentration-effect on infectivity (Eq 7-8); sigmoid for FPV,
    # kappa=1 for RBV. Covariates default to 0 (untreated) -> efficacy 0.
    epsFPV <- CP_FPV_UGML^hill_favipiravir / (CP_FPV_UGML^hill_favipiravir + EC50FPV^hill_favipiravir)
    epsRBV <- CP_RBV_UGML / (CP_RBV_UGML + EC50RBV)
    # Eq 10b: treatment makes produced virus non-infectious; the effective
    # infectious fraction is mu*(1-eps). With one drug per animal the other
    # covariate is 0, so this reduces to mu*(1-eps_active); untreated -> mu.
    infFrac <- f_virus_infectious * (1 - epsFPV) * (1 - epsRBV)

    # Eqs 1-6 / 9 / 10b. Immune effector renders target cells refractory at
    # rate phi*F/(F+theta).
    d/dt(target) <- -beta * virus_inf * target - k_target_refractory * target * immune / (immune + ec50_refractory_immune)
    d/dt(eclipse) <- beta * virus_inf * target - k_eclipse_infected * eclipse
    d/dt(infected) <- k_eclipse_infected * eclipse - kdeath_infected * infected
    d/dt(virus_inf) <- (a / v_plasma) * D * exp(-(a + kel_virus_transport) * t) +
      prod_virus * infFrac * infected - kel_virus * virus_inf
    d/dt(virus_non) <- prod_virus * (1 - infFrac) * infected - kel_virus * virus_non
    d/dt(immune) <- infected - kdeath_immune * immune

    # Methods 'Biological model': infection seeded only by the inoculum source
    # term, so every state starts at 0 except the target-cell pool.
    target(0) <- target0
    eclipse(0) <- 0
    infected(0) <- 0
    virus_inf(0) <- 0
    virus_non(0) <- 0
    immune(0) <- 0

    # RNA viral load = infectious + non-infectious virus; titer = infectious
    # virus. Fitted on the log10 scale with additive error.
    log10_rna <- log10(virus_inf + virus_non)
    log10_titer <- log10(virus_inf)
    log10_rna ~ add(addSd_log10_rna)
    log10_titer ~ add(addSd_log10_titer)
  })
}
