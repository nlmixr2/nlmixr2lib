Ahmad_2015_cefquinome <- function() {
  description <- paste(
    "Preclinical (cattle calves; Staphylococcus aureus septicemia).",
    "Mechanism-based PK/PD model of intravenous cefquinome against S. aureus",
    "ATCC 12598 from Ahmad 2015. A two-compartment model in micro-constants",
    "(V1, K10, K12, K21; Ahmad 2015 Table 1, WinNonlin compartmental fit of",
    "the mean serum profile after 1 mg/kg IV) gives the serum concentration",
    "Cc. Bacteria (bact, CFU/mL) grow logistically at the net rate knet",
    "toward Bmax and are killed at a rate given by a sigmoid Emax function of",
    "Cc (Ahmad 2015 Materials and methods, first time-kill equation). The PD",
    "parameters were fitted by the authors to ex vivo time-kill curves in",
    "serum sampled from the treated calves (Ahmad 2015 Results, In vitro and",
    "ex-vivo antimicrobial activity; Figure 3), and the authors combined the",
    "PD model with the PK model in mlxplore to simulate dosing regimens",
    "(Figures 4 and 5). Dosing is in mg/kg into central and Cc is in ug/mL.",
    "log_cfu is log10(bact) and has no floor at 1 CFU/mL, as in the",
    "authors' simulations. The inoculum is the paper's nominal 10^6 CFU/mL.",
    "Ahmad 2015 reports no between-animal variability or residual error, so",
    "the model is typical-value only and both residual SDs are fixed at 0.",
    "The paper's own simulated regimens (Figures 4 and 5) are much weaker",
    "than this model predicts; see the vignette. The companion",
    "Ahmad_2015_cefquinome_pkpd_index encodes the AUC24h/MIC sigmoid Emax",
    "model of Table 5."
  )
  reference <- paste(
    "Ahmad I, Hao H, Huang L, Sanders P, Wang X, Chen D, Tao Y, Xie S,",
    "Xiuhua K, Li J, Dan W, Yuan Z. (2015). Integration of PK/PD for dose",
    "optimization of cefquinome against Staphylococcus aureus causing",
    "septicemia in cattle. Frontiers in Microbiology 6:588.",
    "doi:10.3389/fmicb.2015.00588. PMID: 26136730. PMCID: PMC4470083.",
    sep = " "
  )
  vignette <- "Ahmad_2015_cefquinome"
  paper_specific_parameters <- c("lkmax")
  units <- list(
    time = "h",
    dosing = "mg/kg",
    concentration = "ug/mL (serum cefquinome, Cc); log10 CFU/mL (log_cfu)"
  )

  paper_specific_compartments <- c("bact")

  compartmentData <- list(
    central = list(
      analyte = "cefquinome",
      units = "mg/kg",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "cefquinome",
      units = "mg/kg",
      specimen = "not applicable",
      verified = TRUE
    ),
    bact = list(
      analyte = "Staphylococcus aureus ATCC 12598, viable count",
      units = "CFU/mL",
      specimen = "serum",
      verified = TRUE
    )
  )

  population <- list(
    species = "cattle (calves)",
    n_subjects = 6L,
    n_studies = 1L,
    age_range = "6-10 months",
    weight_range = "185 +/- 10 kg (mean +/- SD)",
    disease_state = "Healthy calves (PK and ex vivo serum); the PD target is Staphylococcus aureus ATCC 12598, a septic-arthritis isolate with cefquinome MIC 0.25 ug/mL and MBC 0.5 ug/mL in both Mueller-Hinton broth and serum",
    dose_range = "Single 1 mg/kg intravenous bolus into the jugular vein (PK and ex vivo samples); 0.5-7.5 mg/kg single doses and 1-5 mg/kg every 12 or 24 h for 3 days in the authors' simulations",
    regions = "China (Hubei; Huazhong Agricultural University, Wuhan)",
    notes = paste(
      "Serum sampled at 0.25, 0.5, 1, 2, 3, 4, 6, 8, 12 and 24 h; cefquinome by HPLC-UV (LOQ 0.04 ug/mL).",
      "PK fitted in WinNonlin 5.2.1 (two-compartment chosen by AIC); Table 1 gives the mean +/- SD of the per-calf parameters.",
      "Ex vivo time kill: about 10^6 CFU/mL of S. aureus ATCC 12598 incubated at 37 C in serum sampled before and 0.25-24 h after dosing, counted at 0, 2, 5, 8 and 24 h; the PD model was fitted with Matlab lsqnonlin with the incubated cefquinome concentration assumed to fall at 0.15 1/h.",
      "MIC90 of 30 bovine S. aureus isolates 0.25 ug/mL; MPC 2 ug/mL."
    )
  )

  ini({
    # -----------------------------------------------------------------
    # Serum PK: two compartments, micro-constant parameterisation
    # (Ahmad 2015 Table 1, WinNonlin fit of serum after 1 mg/kg IV).
    # Secondary values in Table 1 follow from these four to rounding:
    # CL = K10 * V1 = 0.1206 L/h/kg (Table 1 0.12), Vss = V1 * (1 +
    # K12/K21) = 0.2817 L/kg (0.28), T1/2alpha 0.486 h (0.48), T1/2beta
    # 2.138 h (2.10), MRT = Vss/CL = 2.34 h (2.30).
    # -----------------------------------------------------------------
    lvc <- log(0.18)
    label("Central volume of distribution V1 (L/kg)") # Table 1, 'V1 (L/kg)' = 0.18 +/- 0.00
    lkel <- log(0.67)
    label("Elimination rate constant from the central compartment K10 (1/h)") # Table 1, 'K10 (l/h)' = 0.67 +/- 0.03 (unit misprinted 'l/h'; a rate constant, 1/h)
    lk12 <- log(0.39)
    label("Central-to-peripheral rate constant K12 (1/h)") # Table 1, 'K12 (1/h)' = 0.39 +/- 0.09
    lk21 <- log(0.69)
    label("Peripheral-to-central rate constant K21 (1/h)") # Table 1, 'K21 (1/h)' = 0.69 +/- 0.24

    # -----------------------------------------------------------------
    # Bacterial growth and cefquinome kill (Materials and methods, first
    # time-kill equation; estimates in Results, 'In vitro and ex-vivo
    # antimicrobial activity'):
    #   dB/dt = knet * (1 - B/Bmax) * B - Emax * C^g / (EC50^g + C^g) * B
    # -----------------------------------------------------------------
    lkgrow <- log(0.6915)
    label("Net bacterial growth rate knet (1/h)") # Results, ex vivo fit: 'the net growth rate was knet = 0.6915 h-1'
    lbmax <- log(10^9.25)
    label("Maximum bacterial density Bmax (CFU/mL)") # Results, ex vivo fit: 'the maximum number of bacteria Bmax was (10E9.25)'
    lkmax <- log(1.67)
    label("Maximum cefquinome kill rate Emax (1/h)") # Results, ex vivo fit: 'the maximum killing rate was Emax = 1.67 h-1'
    lec50 <- log(0.06)
    label("Serum cefquinome concentration giving half the maximum kill rate EC50 (ug/mL)") # Results, ex vivo fit: 'EC50 = 0.06 ug/mL'
    lhill <- log(0.70)
    label("Steepness of the concentration-kill relationship gamma (unitless)") # Results, ex vivo fit: 'gamma = 0.70'
    linoc <- fixed(log(1e6))
    label("Initial bacterial density (CFU/mL)") # Materials and methods, ex vivo killing curves: 'final suspension of approximately 10^6 cfu/mL'; Figures 4 and 5 start at Log(B) = 6

    # Not reported: the PK was fitted to mean data per calf and the PD to
    # the ex vivo curves by least squares, with no residual error printed.
    addSd <- fixed(0)
    label("Additive residual SD on serum cefquinome (ug/mL)") # not reported in Ahmad 2015
    addSd_log_cfu <- fixed(0)
    label("Additive residual SD on log10 bacterial count (log10 CFU/mL)") # not reported in Ahmad 2015
  })

  model({
    vc <- exp(lvc)
    kel <- exp(lkel)
    k12 <- exp(lk12)
    k21 <- exp(lk21)
    kgrow <- exp(lkgrow)
    bmax <- exp(lbmax)
    kmax <- exp(lkmax)
    ec50 <- exp(lec50)
    hill <- exp(lhill)
    inoc <- exp(linoc)

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    # Serum cefquinome (mg/L = ug/mL): mg/kg over L/kg.
    Cc <- central / vc

    # max(Cc, 0): after washout the solver can return a slightly negative
    # concentration, where the non-integer power is undefined.
    cc_pos <- max(Cc, 0)
    kill <- kmax * cc_pos^hill / (ec50^hill + cc_pos^hill)
    d/dt(bact) <- kgrow * (1 - bact / bmax) * bact - kill * bact
    bact(0) <- inoc

    # log10 CFU/mL. No floor at 1 CFU/mL: the authors' regimen simulations
    # (Figure 5) go below 0 on this scale. The 1e-12 offset only keeps the
    # logarithm finite if the solver drives bact to zero.
    log_cfu <- log10(max(bact, 0) + 1e-12)

    Cc ~ add(addSd)
    log_cfu ~ add(addSd_log_cfu)
  })
}
