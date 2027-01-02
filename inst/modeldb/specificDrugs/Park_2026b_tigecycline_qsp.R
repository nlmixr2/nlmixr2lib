Park_2026b_tigecycline_qsp <- function() {
  description <- "QSP (in vitro, Mycobacterium abscessus ATCC 19977 in Middlebrook 7H9 broth with OADC, hollow fiber infection model (HFIM) at 37 C). Mechanistic in vitro PK/PD model of tigecycline (TGC) against M. abscessus that couples a three-compartment PK of the HFIM apparatus (a central media reservoir, the cartridge/peripheral compartment where bacteria reside and TGC is dosed, and a biofilm compartment) with a four-population bacterial model: susceptible (Ns) and less-susceptible (Nls) M. abscessus in both the cartridge media and the biofilm. TGC degrades chemically in 7H9 (kdeg), is eliminated by media exchange in the central reservoir (kel), and is absorbed into the biofilm with a Weibull-shaped, time-dependent rate constant ka,BF. Bacteria grow logistically at net rate k0 toward Nmax, are killed by an Emax term driven by the local TGC concentration, transition from susceptible to less-susceptible only under TGC exposure, and relocate reversibly between cartridge and biofilm (kCtoB, kBtoC). The biofilm matures as a logistic function of cartridge bacterial density (kBF,form), and its volume Vbf expands with maturity, diluting the cartridge volume and creating the concentration gradient that shields biofilm-embedded bacteria. Random effects on k0, Nmax and Kkill,max describe between-experiment variation. The sibling Park 2026a models (Park_2026_tigecycline_invitro and _invitro_media) are the microscale time-kill / MIC-assay PK/PD models from which the TGC degradation kinetics are inherited."
  reference <- paste(
    "Park H, Maloney Norcross SE, Hickey AJ, Gonzalez-Juarrero M, Meibohm B.",
    "Effect of biofilm formation on the antimicrobial activity of tigecycline",
    "against Mycobacterium abscessus in the hollow fiber infection model.",
    "Front Microbiol. 2026;17:1799565. doi:10.3389/fmicb.2026.1799565.",
    "PMID: 42131200. PMCID: PMC13161170.",
    "Structural model: Equations 1-23 and Figures 1-4; parameter estimates: Table 1.",
    "(Article corrected with minor changes not affecting the scientific content.)"
  )
  vignette <- "Park_2026b_tigecycline_qsp"
  units <- list(time = "h", dosing = "ug", concentration = "ug/mL")
  dosing <- c("central", "cartridge")

  # States beyond the canonical `central` reservoir are paper-specific to the
  # HFIM apparatus and its four bacterial populations (precedent for a
  # single bacterial state: Park_2026_tigecycline_invitro.R `bact`).
  paper_specific_compartments <- c(
    "cartridge",
    "biofilm",
    "Ns_cart",
    "Nls_cart",
    "Ns_bf",
    "Nls_bf",
    "bfmat"
  )
  paper_specific_parameters <- c(
    "lsf_kgrow_biofilm",
    "ladjnmax",
    "lkbfform",
    "lkbtoc",
    "lkc50s",
    "lkctob",
    "lvbfmax",
    "lvcart",
    "lvcent",
    "micls",
    "ltime_weibull_bf"
  )

  compartmentData <- list(
    central = list(
      analyte = "tigecycline",
      units = "ug",
      specimen = "not applicable",
      verified = TRUE
    ),
    cartridge = list(
      analyte = "tigecycline",
      units = "ug",
      specimen = "not applicable",
      verified = TRUE
    ),
    biofilm = list(
      analyte = "tigecycline",
      units = "ug",
      specimen = "not applicable",
      verified = TRUE
    ),
    Ns_cart = list(
      analyte = "Mycobacterium abscessus ATCC 19977, susceptible population in cartridge media",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    Nls_cart = list(
      analyte = "Mycobacterium abscessus ATCC 19977, less-susceptible population in cartridge media",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    Ns_bf = list(
      analyte = "Mycobacterium abscessus ATCC 19977, susceptible population in biofilm",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    Nls_bf = list(
      analyte = "Mycobacterium abscessus ATCC 19977, less-susceptible population in biofilm",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    bfmat = list(
      analyte = "biofilm maturity (crystal-violet A570 relative to plateau)",
      units = "percent",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "in vitro (Mycobacterium abscessus ATCC 19977, hollow fiber infection model)",
    n_studies = 3L,
    disease_state = "Mycobacterium abscessus reference strain ATCC 19977 grown in Middlebrook 7H9 broth with OADC; naive MIC 3.13 mg/L, regrown less-susceptible MIC 50 mg/L (without biofilm) and >100 mg/L (with biofilm) by broth microdilution",
    dose_range = "Tigecycline injected into the HFIM cartridge compartment at 0, 180, 600, 1800, 6000 and 18000 ug/injection once daily for 7 days (equivalent to unbound exposures after 0, 3, 10, 30, 100 and 300 mg/kg intrapulmonary aerosol doses in mice)",
    regions = "University of Tennessee Health Science Center, Memphis, TN, USA; Colorado State University, Fort Collins, CO, USA",
    notes = paste(
      "Dynamic in vitro time-kill assay in a hollow fiber infection model (HFIM, FiberCell C3008) that reproduces mouse lung tigecycline exposure after intrapulmonary aerosol administration. Cartridge inoculated with ~5e5 CFU/mL of early-log-phase M. abscessus; bacterial counts (planktonic and biofilm-embedded) enumerated every 24 h for up to ~168 h; triplicate experiments, CFU counted in duplicate; limit of counting 1e2 CFU/mL.",
      "Biofilm formation kinetics (kBF,form) were calibrated from digitized M. abscessus biofilm growth data of Li et al. 2022; biofilm permeability (Weibull ka,BF) was characterized in a separate Transwell diffusion assay. kBF,el was fixed to a negligible value (sustained biofilm once formed) and kdeg was fixed to the 7H9 degradation rate constant of Park 2026a.",
      "Fitted in MonolixSuite 2024R1 by SAEM; global sensitivity analysis (Sobol, PRCC) in R with mrgsolve. Random effects reported as CV%; residual error was not tabulated so the packaged model exposes the structural (typical and between-experiment) predictions only."
    )
  )

  ini({
    # ---- HFIM apparatus PK (Table 1) --------------------------------------
    lvcent <- log(295.99)
    label("Log volume of the central media reservoir, Vcent (mL)") # Table 1: Vcent = 295.99 mL (RSE 4.44%)
    lvcart <- log(11.63)
    label("Log physical volume of the HFIM cartridge compartment, VCART (mL)") # Table 1: VCART = 11.63 mL (RSE 6.59%)
    lk12 <- log(0.08)
    label("Log first-order transfer rate constant, central to cartridge, k12 (1/h)") # Table 1: k12 = 0.08 1/h (RSE 9.16%)
    lk21 <- log(3.05)
    label("Log first-order transfer rate constant, cartridge to central, k21 (1/h)") # Table 1: k21 = 3.05 1/h (RSE 5.29%)
    lkel <- log(0.12)
    label("Log first-order elimination rate constant from the central reservoir (media exchange), kel (1/h)") # Table 1: kel = 0.12 1/h (RSE 4.87%)
    lkdeg <- fixed(log(0.046))
    label("Log first-order chemical degradation rate constant of tigecycline in 7H9, kdeg (1/h)") # Table 1: kdeg = 0.046 1/h, 'Fixed' (Park 2026a stability study)

    # ---- Tigecycline absorption into biofilm: Weibull ka,BF (Table 1) ------
    ltime_weibull_bf <- fixed(log(518.12))
    label("Log Weibull scale parameter for biofilm absorption, alpha (h)") # Table 1: alpha = 518.12, 'Fixed'
    lshape_weibull_bf <- fixed(log(0.78))
    label("Log Weibull shape parameter for biofilm absorption, beta (unitless)") # Table 1: beta = 0.78, 'Fixed'

    # ---- Biofilm formation (Table 1) --------------------------------------
    lvbfmax <- log(11.24)
    label("Log maximum biofilm volume in the cartridge, Vbf,max (mL)") # Table 1: VBF = 11.24 mL (RSE 12.1%)
    lkbfform <- fixed(log(8.7e-10))
    label("Log first-order biofilm formation rate constant per bacterium, kBF,form (%/CFU/h)") # Table 1: kBF.form = 8.7e-10 %/CFU/h, 'Fixed' (calibrated from Li 2022)

    # ---- Bacterial growth, killing and relocation (Table 1) ---------------
    linoculum <- log(10^5.68)
    label("Log initial M. abscessus density in the cartridge, N0 (CFU/mL)") # Table 1: N0 = 5.68 log10(CFU/mL) (RSE 13.2%)
    lkgrow <- log(0.12)
    label("Log net bacterial growth rate constant, k0 (1/h)") # Table 1: K0 = 0.12 1/h (RSE 9.56%)
    lpopmax <- log(10^9.43)
    label("Log maximum M. abscessus density in cartridge media, Nmax (CFU/mL)") # Table 1: Nmax = 9.43 log10(CFU/mL) (RSE 81.5%)
    lkkill_max <- log(0.26)
    label("Log maximum bacterial killing rate constant, Kkill,max (1/h)") # Table 1: Kkill.max = 0.26 1/h (RSE 4.99%)
    lkc50s <- log(0.23)
    label("Log tigecycline concentration for half-maximal killing of susceptible M. abscessus, KC50,s (ug/mL)") # Table 1: KC50.s = 0.23 ug/mL (RSE 29.8%)
    lkctob <- log(0.027)
    label("Log first-order migration rate constant, cartridge media to biofilm, kCtoB (1/h)") # Table 1: kCtoB = 0.027 1/h (RSE 17.0%)
    lkbtoc <- log(0.00032)
    label("Log first-order migration rate constant, biofilm to cartridge media, kBtoC (1/h)") # Table 1: kBtoC = 0.00032 1/h (RSE 93.2%)
    ladjnmax <- log(4.13)
    label("Log adjustment factor for maximum density of biofilm-embedded M. abscessus, ADJNmax (unitless)") # Table 1: ADJNmax = 4.13 (RSE 37.9%)
    lsf_kgrow_biofilm <- log(0.96)
    label("Log adjustment factor for growth rate of biofilm-embedded M. abscessus, ADJk0 (unitless)") # Table 1: ADJk0 = 0.96 (RSE 4.11%)

    # ---- MIC ratio for the less-susceptible KC50 (Eq 20) ------------------
    # KC50,ls = (MICls / MICs) * KC50,s. MICs and MICls are fixed inputs so
    # the framework can be extended to isolates of other susceptibilities.
    mic_susceptible <- fixed(3.13)
    label("Tigecycline MIC of the susceptible (naive) population, MICs (mg/L)") # Results: naive M. abscessus MIC 3.13 mg/L (Ferro 2016 / Pearce 2020, cited)
    micls <- fixed(50)
    label("Tigecycline MIC of the less-susceptible population, MICls (mg/L)") # Supplementary Figure 2: regrown (without biofilm) MIC 50 mg/L

    # ---- Between-experiment variability (Table 1, CV%) --------------------
    # Monolix log-normal random effects reported as CV%; omega^2 = log(1 + CV^2).
    etalkgrow ~ 0.008050 # Table 1: [K0] 8.99 CV% -> log(1 + 0.0899^2)
    etalpopmax ~ 0.010030 # Table 1: [Nmax] 10.04 CV% -> log(1 + 0.1004^2)
    etalkkill_max ~ 0.009174 # Table 1: [Kkill.max] 9.60 CV% -> log(1 + 0.0960^2)
  })

  model({
    # ---- Individual parameters --------------------------------------------
    vcent <- exp(lvcent)
    vcartmax <- exp(lvcart) # VCART, the physical cartridge volume
    k12 <- exp(lk12)
    k21 <- exp(lk21)
    kel <- exp(lkel)
    kdeg <- exp(lkdeg)
    time_weibull_bf <- exp(ltime_weibull_bf)
    shape_weibull_bf <- exp(lshape_weibull_bf)
    vbfmax <- exp(lvbfmax)
    kbfform <- exp(lkbfform)
    kbfel <- 0 # fixed to a negligible value (biofilm persists once formed; Methods, Biofilm formation)
    n0 <- exp(linoculum)
    kgrow <- exp(lkgrow + etalkgrow)
    popmax <- exp(lpopmax + etalpopmax)
    kkill_max <- exp(lkkill_max + etalkkill_max)
    kc50s <- exp(lkc50s)
    kctob <- exp(lkctob)
    kbtoc <- exp(lkbtoc)
    adjnmax <- exp(ladjnmax)
    sf_kgrow_biofilm <- exp(lsf_kgrow_biofilm)
    kc50ls <- kc50s * micls / mic_susceptible # Eq 20

    # ---- Time-dependent biofilm absorption rate: Weibull density (Eq 4) ----
    # beta < 1 makes the Weibull hazard infinite at t = 0; `teps` floors the
    # time only in an infinitesimal neighbourhood of 0 (the cumulative uptake
    # is unchanged). `veps` keeps the biofilm volume positive in denominators
    # before any biofilm has formed. Both are numerical regularizations.
    teps <- 1e-6
    veps <- 1e-8
    ka_bf <- (shape_weibull_bf / time_weibull_bf) * ((t + teps) / time_weibull_bf)^(shape_weibull_bf - 1)

    # ---- Biofilm volume and compartment concentrations (Eq 6, 8, 10, 11) ---
    vbf <- vbfmax * bfmat / 100
    vbfd <- vbf + veps
    vcart <- vcartmax - vbf
    Ccent <- central / vcent
    Ccart <- cartridge / vcart
    Cbf <- biofilm / vbfd

    # ---- HFIM apparatus PK (Eq 5, 7, 9); dose enters the cartridge ---------
    d/dt(central) <- cartridge * k21 - central * k12 - central * kel
    d/dt(cartridge) <- central * k12 - cartridge * k21 -
      cartridge * ka_bf - cartridge * kdeg
    d/dt(biofilm) <- cartridge * ka_bf - biofilm * kdeg

    # ---- Biofilm formation (Eq 3) -----------------------------------------
    # In the integrated model, biofilm maturity is driven by the cartridge
    # bacterial density (the planktonic population that seeds and sustains the
    # biofilm); this reproduces the dose-dependent, density-threshold biofilm
    # formation reported for the HFIM (visible only in the lowest-dose arm).
    Ncart <- Ns_cart + Nls_cart
    Nbf <- Ns_bf + Nls_bf
    d/dt(bfmat) <- Ncart * kbfform * (1 - bfmat / 100) - bfmat * kbfel

    # ---- Bacterial growth, killing, transition and relocation (Eq 12-19) ---
    nmaxbf <- popmax * adjnmax # Eq 14
    kgrow_biofilm <- kgrow * sf_kgrow_biofilm # Eq 15
    # Susceptible -> less-susceptible transition occurs only under local TGC
    # exposure (Eq 12, 13).
    ktr_cart <- kgrow * (Ncart / popmax) * (Ccart > 1e-8)
    ktr_bf <- kgrow_biofilm * (Nbf / nmaxbf) * (Cbf > 1e-8)
    kill_s_cart <- kkill_max * Ccart / (kc50s + Ccart)
    kill_ls_cart <- kkill_max * Ccart / (kc50ls + Ccart)
    kill_s_bf <- kkill_max * Cbf / (kc50s + Cbf)
    kill_ls_bf <- kkill_max * Cbf / (kc50ls + Cbf)

    d/dt(Ns_cart) <- Ns_cart *
      (kgrow * (1 - Ncart / popmax) - kill_s_cart - ktr_cart) -
      Ns_cart * kctob + Ns_bf * kbtoc * vbf / vcart
    d/dt(Nls_cart) <- Ns_cart * ktr_cart +
      Nls_cart * (kgrow * (1 - Ncart / popmax) - kill_ls_cart) -
      Nls_cart * kctob + Nls_bf * kbtoc * vbf / vcart
    d/dt(Ns_bf) <- Ns_bf *
      (kgrow_biofilm * (1 - Nbf / nmaxbf) - kill_s_bf - ktr_bf) -
      Ns_bf * kbtoc + Ns_cart * kctob * vcart / vbfd
    d/dt(Nls_bf) <- Ns_bf * ktr_bf +
      Nls_bf * (kgrow_biofilm * (1 - Nbf / nmaxbf) - kill_ls_bf) -
      Nls_bf * kbtoc + Nls_cart * kctob * vcart / vbfd

    Ns_cart(0) <- n0

    # ---- Observable total viable count in the HFIM (Eq 21-23) --------------
    Ntot <- Ncart * (vcart / vcartmax) + Nbf * (vbf / vcartmax)
  })
}
