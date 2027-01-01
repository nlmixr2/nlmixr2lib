Mestareehi_2026_cefquinome_MS <- function() {
  description <- paste0(
    "Veterinary (piglet) serum PK driving an ex vivo semi-mechanistic time-kill PD. ",
    "Integrated PK/PD model of the fourth-generation cephalosporin cefquinome against ",
    "Streptococcus suis serotype 2 under the MUTANT-STRAIN (MS) condition (cefquinome-resistant ",
    "mutant M1 derived from ATCC 43765, MIC 0.24 ug/mL, ex vivo serum time-kill at about ",
    "1e5 CFU/mL), as built by Mestareehi 2026. PK: a two-compartment model with first-order ",
    "intramuscular absorption, fitted in WinNonlin to serum concentrations after IM cefquinome ",
    "at 2 and 4 mg/kg in eight crossbred piglets (Table 1, 2 mg/kg column: CL = 0.14 L/h/kg, ",
    "K10 = 0.51, K12 = 0.89, K21 = 1.87 1/h, Cmax 5.70 ug/mL at Tmax 0.20 h, AUC 14.53 ",
    "ug*h/mL). PD: a logistic bacterial-growth term coupled to a sigmoidal Emax killing term ",
    "with an empirical onset-delay factor (Section 2.8): ",
    "dN/dt = k0*(1 - N/Nmax)*N - kmax*C^h/(EC50^h + C^h)*(1 - exp(-gamma*t))*N, driven by the ",
    "serum concentration C = Cc. Table 2 MS estimates: k0 = 0.55 1/h, kmax = 0.99 1/h, ",
    "EC50 = 0.15 ug/mL, h = 1.54, Nmax = 2.15e7 CFU/mL, gamma = 2.308 1/h. The Table 2 SD ",
    "values describe variability across the eight serum replicates / parameter uncertainty, ",
    "not estimated variance components, so there are no eta parameters and addSd is fixed at 0; ",
    "the model is for typical-value simulation. The absorption rate ka (1/h) was not tabulated; ",
    "it is back-calculated from the reported Tmax and the disposition constants ",
    "(near-instantaneous absorption, immaterial to the PD outcome). M1 was not genetically ",
    "characterised, so it is described only by its reduced-susceptibility phenotype. Siblings ",
    "from the same paper: Mestareehi_2026_cefquinome_NI (normal inoculum) and ",
    "Mestareehi_2026_cefquinome_HI (high inoculum)."
  )
  reference <- paste(
    "Mestareehi A.",
    "Mechanism-Base Pharmacokinetic-Pharmacodynamic Modeling of Cefquinome Against",
    "Streptococcus suis Serotype 2 Under Different Inoculum and Susceptibility Conditions.",
    "Med Sci (Basel). 2026;14(4):505. doi:10.3390/medsci14040505. PMID: 42646639.",
    "PMCID: PMC13515438.",
    "PK parameters: Table 1 (2 mg/kg column). PD equation: Section 2.8.",
    "PD parameters: Table 2, MS column. Inoculum: Section 2.7.",
    sep = " "
  )
  vignette <- "Mestareehi_2026_cefquinome"

  units <- list(
    time = "h",
    dosing = "mg/kg",
    concentration = "ug/mL (serum cefquinome, Cc); log10 CFU/mL (log_cfu observation)"
  )

  # IM dose enters the depot (absorption) compartment.
  dosing <- c("depot")

  # Single logistic-growth bacterial state; `bact` follows the convention of
  # the Nielsen-lineage time-kill models already in the library.
  paper_specific_compartments <- c("bact")

  compartmentData <- list(
    depot = list(analyte = "cefquinome", units = "mg/kg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "cefquinome", units = "mg/kg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "cefquinome", units = "mg/kg", specimen = "tissue", verified = TRUE),
    bact = list(
      analyte = "Streptococcus suis serotype 2, cefquinome-resistant mutant M1 (mutant strain)",
      units = "CFU/mL",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "pig (piglet, PK) + ex vivo piglet serum (PD, S. suis serotype 2 mutant M1)",
    n_subjects = 8L,
    n_studies = 1L,
    age_range = NA_character_,
    weight_range = "19.62-22.82 kg body weight",
    sex_female_pct = 50,
    disease_state = "healthy piglets (PK); ex vivo serum infection model with cefquinome-resistant S. suis serotype 2 mutant M1 (PD)",
    dose_range = "2 and 4 mg/kg single intramuscular doses (crossover); PK/PD simulated at 2 mg/kg q24h, 4 mg/kg q24h and 2 mg/kg q12h",
    regions = "Jordan (Isra University)",
    organism = "Streptococcus suis serotype 2 cefquinome-resistant mutant M1 (derived from ATCC 43765 by serial passage, about eight-fold MIC increase); cefquinome MIC 0.24 ug/mL in serum and medium (mutant-strain condition); not genetically characterised",
    notes = paste0(
      "PK: randomized two-period two-sequence crossover, eight crossbred piglets (four male, ",
      "four female), IM cefquinome, serum sampling to 24 h, LC-ESI-MS/MS (LLOQ 0.001 ug/mL), ",
      "two-compartment fit in WinNonlin 5.2. PD: ex vivo serum time-kill at an initial density ",
      "of about 1e5 CFU/mL, viable counts at 0, 2, 4, 6, 8, 10 and 12 h, model fitted by ",
      "nonlinear least-squares in Scientist v2.0 (R2 > 0.99, MSC 1.57)."
    )
  )

  ini({
    # ================================================================
    # PK: two-compartment with first-order IM absorption (Table 1, 2 mg/kg)
    # ================================================================
    # ka was not tabulated. It is back-calculated from the reported
    # Tmax = 0.20 h (Table 1) together with the disposition constants
    # below: the value that makes the two-compartment absorption model
    # peak at 0.20 h also reproduces Cmax = 5.69 (Table 1: 5.70) and
    # AUC0-24 = 14.28 (Table 1: 14.53). Absorption is near-instantaneous
    # (t1/2,abs ~ 3 min) relative to the >=12 h PD horizon, so the exact
    # value is immaterial to the bacterial outcome. See vignette Errata.
    lka <- log(13.36)
    label("Absorption rate constant after IM dosing ka (1/h)") # back-calculated from Tmax = 0.20 h (Mestareehi 2026 Table 1); see Errata
    lcl <- log(0.14)
    label("Apparent clearance CL/F (L/h/kg)") # Mestareehi 2026 Table 1, 2 mg/kg: CL = 0.14 L/h/kg (reproduces AUC 14.53)
    # vc, q and vp are derived from the reported micro-rate constants and
    # clearance: vc = CL/K10, q = K12*vc, vp = q/K21 (Table 1, 2 mg/kg:
    # K10 = 0.51, K12 = 0.89, K21 = 1.87 1/h).
    lvc <- log(0.14 / 0.51)
    label("Apparent central volume Vc/F (L/kg)") # Mestareehi 2026 Table 1, 2 mg/kg: CL/K10 = 0.14/0.51
    lq <- log(0.89 * (0.14 / 0.51))
    label("Apparent intercompartmental clearance Q/F (L/h/kg)") # Mestareehi 2026 Table 1, 2 mg/kg: K12*Vc = 0.89*(0.14/0.51)
    lvp <- log(0.89 * (0.14 / 0.51) / 1.87)
    label("Apparent peripheral volume Vp/F (L/kg)") # Mestareehi 2026 Table 1, 2 mg/kg: Q/K21 = (0.89*0.14/0.51)/1.87

    # ================================================================
    # PD: logistic growth + sigmoid Emax killing with onset delay
    # (Section 2.8; Table 2, MS)
    # ================================================================
    lkgrow <- log(0.55)
    label("Intrinsic bacterial growth rate constant k0 (1/h)") # Mestareehi 2026 Table 2, MS: k0 = 0.55 1/h (SD 0.03)
    lkkill <- log(0.99)
    label("Maximum cefquinome-induced bacterial killing rate kmax (1/h)") # Mestareehi 2026 Table 2, MS: kmax = 0.99 1/h (SD 0.18)
    lec50 <- log(0.15)
    label("Cefquinome concentration giving half-maximal killing EC50 (ug/mL)") # Mestareehi 2026 Table 2, MS: EC50 = 0.15 ug/mL (SD 0.03)
    hill <- 1.54
    label("Hill coefficient h of the concentration-killing relationship (unitless)") # Mestareehi 2026 Table 2, MS: h = 1.54 (SD 0.32)
    lpopmax <- log(2.15e7)
    label("Carrying capacity (maximum bacterial density) Nmax (CFU/mL)") # Mestareehi 2026 Table 2, MS: Nmax = 2.15e7 CFU/mL
    lkdelay <- log(2.308)
    label("Onset-delay rate constant gamma of cefquinome killing (1/h)") # Mestareehi 2026 Table 2, MS: gamma = 2.308 1/h (SD 0.15)
    linoculum <- fixed(log(1e5))
    label("Initial bacterial inoculum N0 (CFU/mL)") # Mestareehi 2026 Section 2.7: mutant-strain inoculum about 1e5 CFU/mL

    # ================================================================
    # Residual error
    # ================================================================
    addSd <- fixed(0)
    label("Additive residual SD on log10 CFU/mL; 0; not reported (log10 CFU/mL)") # Mestareehi 2026 reports no residual error magnitude for the Scientist fit
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)
    kgrow <- exp(lkgrow)
    kmax <- exp(lkkill)
    ec50 <- exp(lec50)
    popmax <- exp(lpopmax)
    kdelay <- exp(lkdelay)
    inoculum <- exp(linoculum)

    # ---- PK: two-compartment with first-order IM absorption ----------
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    # Serum cefquinome concentration (ug/mL): amount in mg/kg over Vc in L/kg.
    Cc <- central / vc
    # Past washout, integration noise can take Cc slightly negative, where
    # the non-integer Hill power would be NaN.
    cc_pos <- max(Cc, 0)

    # ---- PD: logistic growth + sigmoid Emax killing (Section 2.8) -----
    # Empirical onset-delay factor (1 - exp(-gamma*t)) ramps the killing
    # effect from 0 at t = 0 to its full value, modelling the delayed
    # bactericidal activity of the reduced-susceptibility mutant.
    delay <- 1 - exp(-kdelay * t)
    kill <- kmax * cc_pos^hill / (ec50^hill + cc_pos^hill) * delay
    d/dt(bact) <- kgrow * (1 - bact / popmax) * bact - kill * bact
    bact(0) <- inoculum

    log_cfu <- log10(bact + 1e-6)
    log_cfu ~ add(addSd)
  })
}
