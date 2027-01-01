Ngara_2025_btz043_mouse <- function() {
  description <- "Preclinical (mouse, BALB/c). Two-compartment oral population PK and mechanistic Mycobacterium tuberculosis H37Rv lung bacterial dynamics PKPD model for BTZ-043 monotherapy in BALB/c mice. PK features saturable Michaelis-Menten oral absorption (Vmax, Km), linear clearance, peripheral distribution, interindividual variability on relative bioavailability F, and combined additive plus proportional residual error. PD couples plasma concentration via a direct Emax bactericidal kill term to the Zhang 2020 murine baseline bacterial growth, natural death, and CFU- and incubation-time-dependent adaptive immune inhibition model, with study-specific baseline bacterial growth rates for the Tyagi 170922 and KW115 experiments and additive residual error on natural-log lung CFU."
  reference <- paste(
    "Ngara B, Flori L, van Wijk RC, Ernest JP, Tyagi S, Soni H, Holscher C,",
    "Walter K, Dreisbach J, Hoelscher M, Nuermberger EL, Savic RM.",
    "Translational Modeling of BTZ-043 to Predict Phase 2A Efficacy and",
    "Evaluate Drug-Drug Interactions With Bedaquiline, Pretomanid, and",
    "Linezolid in Murine Models. J Infect Dis. 2025;231(5):1252-1261.",
    "doi:10.1093/infdis/jiaf088. PMID: 39957252. PMCID: PMC12128049.",
    "PK and PKPD parameter estimates from Table 1; structural ODEs from",
    "Supplementary Equations S4, S5, S7, S8, S9, S10, and S12.",
    "Baseline murine bacterial dynamics parameters inherited from Zhang N,",
    "Strydom N, Tyagi S, et al. Antimicrob Agents Chemother. 2020;64:e01727-19.",
    "doi:10.1128/AAC.01727-19, with study-specific Kg re-estimated in Ngara 2025.",
    sep = " "
  )
  vignette <- "Ngara_2025_btz043_bpal_mouse"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  paper_specific_parameters <- c(
    "gammab_imm",
    "gammat_imm",
    "kb_imm",
    "kt_imm",
    "lb50_imm",
    "lt50_imm"
  )

  compartmentData <- list(
    depot = list(
      analyte = "BTZ-043",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "BTZ-043",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "BTZ-043",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    bacteria = list(
      analyte = "Mycobacterium tuberculosis H37Rv",
      units = "CFU/lung",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    STUDY_KW115 = list(
      description = "Binary experiment indicator selecting the study-specific baseline bacterial growth rate constant Kg.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Tyagi 170922 experiment at Johns Hopkins University, Kg = 1.27 1/day)",
      notes = "Ngara 2025 Results: 'The baseline empirical adjusted estimates of the bacterial growth parameters were 1.27 day-1 and 1.20 day-1 for the Tyagi 170922 and KW115 experiments, respectively.' Table 1 reports 'Kg for study 1, d-1 = 1.27' and 'Kg for study 2, d-1 = 1.20'. Set STUDY_KW115 = 0 for Tyagi 170922 and STUDY_KW115 = 1 for KW115. Time-fixed per animal.",
      source_name = "STUDY"
    )
  )

  population <- list(
    species = "mouse (BALB/c)",
    n_subjects = NA_integer_,
    n_studies = 4L,
    sex_female_pct = 100,
    disease_state = "Healthy BALB/c mice (ATRC 832 PK) and female BALB/c mice aerosol-infected with Mycobacterium tuberculosis H37Rv (JHU2d2 PK; Tyagi 170922 and KW115 PD).",
    dose_range = "Oral gavage BTZ-043 2.5 to 250 mg/kg/day for PK (5 days in healthy mice, 4 weeks in infected mice) and 2.5 to 1000 mg/kg (5 days/week, QD or BID 7-8 h apart, for 4-8 weeks) for PD. Model doses are entered in mg per mouse (0.02 kg standard BALB/c body weight: dose_mg = dose_mgkg * 0.02).",
    regions = "Aurigon Toxicological Research Center (ATRC 832), Johns Hopkins University (JHU2d2, Tyagi 170922), and Research Center Borstel, Germany (KW115)",
    notes = "Total mouse count across all cohorts is not tabulated in Ngara 2025; Methods reports n = 3 to 5 mice per sampling timepoint for PK, n = 3 to 5 for baseline lung CFU, n = 3 to 4 per treatment group in Tyagi 170922, and n = 5 to 6 per group per timepoint in KW115. Treatment begins 3 weeks (21 days = 504 h) after aerosol infection (time = 0 is infection/implantation)."
  )

  ini({
    # -----------------------------------------------------------------------
    # BTZ-043 Monotherapy Mouse-PK parameters (Ngara 2025 Table 1)
    # Doses in mg per mouse (20 g mouse: mg = mg/kg * 0.02); time in hours.
    # Table 1 prints units of mg/L and mg/L/h for Km and Vmax, but Eq. S4/S7
    # act on depot amount A1 (mg), so effective units are mg and mg/h;
    # verified numerically against Supplementary Figure S2 across 2.5-250 mg/kg.
    # -----------------------------------------------------------------------
    lcl       <- log(0.119)      ; label("Apparent clearance CL/F (L/h)")                                                # Table 1 'CL/F, Lh-1 = 0.119 (9% RSE)'
    lvc       <- log(0.041)      ; label("Apparent central volume of distribution Vc/F (L)")                             # Table 1 'Vc/F, L = 0.041 (21% RSE)'
    lvp       <- log(0.203)      ; label("Apparent peripheral volume of distribution Vp/F (L)")                          # Table 1 'Vp/F, L = 0.203 (15% RSE)'
    lq        <- log(0.042)      ; label("Apparent intercompartmental clearance Q/F (L/h)")                              # Table 1 'Q/F, Lh-1 = 0.042 (23% RSE)'
    ltmax_abs <- log(1.9)        ; label("Maximum saturable Michaelis-Menten oral absorption rate Vmax (mg/h)")          # Table 1 'Vmax, mgL-1h-1 = 1.9 (12% RSE)'; effective unit mg/h on A1 (mg)
    lkt_abs   <- log(0.948)      ; label("Michaelis-Menten half-saturation absorption amount Km (mg)")                   # Table 1 'Km, mgL-1 = 0.948 (15% RSE)'; effective unit mg on A1 (mg)
    lfdepot   <- fixed(log(1))   ; label("Relative oral bioavailability F, structural anchor (fraction)")                # Structural anchor F = 1 carrying IIV F (Table 1)

    # -----------------------------------------------------------------------
    # BTZ-043 Monotherapy Mouse-PD parameters (Ngara 2025 Table 1)
    # Direct Emax model (Eq. S10 and S12 with gamma = 1 and no delay).
    # -----------------------------------------------------------------------
    lemax <- log(0.181)          ; label("Maximum BTZ-043 bactericidal kill rate Emax (1/day)")                          # Table 1 'Emax, d-1 = 0.181 (3% RSE)'
    lec50 <- log(0.005135)       ; label("BTZ-043 plasma concentration for half-maximal bactericidal kill EC50 (mg/L)")  # Table 1 'EC50, mgL-1 = 0.005135 (22% RSE)'

    # -----------------------------------------------------------------------
    # Baseline murine M. tuberculosis H37Rv bacterial dynamics (Table 1;
    # Zhang 2020 [Ref 19], Eq. S9). Kg was re-estimated for Tyagi 170922 and
    # KW115; all other baseline bacterial dynamics parameters were inherited
    # without re-estimation from Zhang 2020.
    # -----------------------------------------------------------------------
    lkgrow              <- log(1.27)          ; label("Baseline bacterial growth rate constant Kg in Tyagi 170922 (1/day)")                                 # Table 1 'Kg for study 1, d-1 = 1.27' (re-estimated); Results prose: Tyagi 170922
    cov_study_kw115_kgrow <- log(1.20 / 1.27)   ; label("Log-ratio shift in baseline bacterial growth rate constant Kg for KW115 versus Tyagi 170922 (unitless)") # Table 1 'Kg for study 2, d-1 = 1.20' (re-estimated); Results prose: KW115; exp(log(1.27) + log(1.20/1.27)) = 1.20
    lkdeath             <- fixed(log(0.41))   ; label("Natural bacterial death rate constant Kd, taken from Zhang 2020 (1/day)")                            # Table 1 'Kd, d-1 = 0.41' (Zhang 2020 [Ref 19])
    kb_imm              <- fixed(0.203)       ; label("Maximal CFU-dependent adaptive immune inhibition KB, taken from Zhang 2020 (fraction)")              # Table 1 'KB, % = 20.3' (Zhang 2020 [Ref 19]); 20.3% = 0.203
    lb50_imm            <- fixed(log(10^7.86)); label("Bacterial burden for half-maximal CFU-dependent immune inhibition B50, taken from Zhang 2020 (CFU)") # Table 1 'B50, log10 CFU = 7.86' (Zhang 2020 [Ref 19]); 10^7.86 CFU/lung
    gammab_imm          <- fixed(3.11)        ; label("Hill steepness of CFU-dependent adaptive immune inhibition, taken from Zhang 2020 (unitless)")       # Table 1 'gamma_B = 3.11' (Zhang 2020 [Ref 19])
    kt_imm              <- fixed(0.702)       ; label("Maximal incubation-time-dependent adaptive immune inhibition KT, taken from Zhang 2020 (fraction)")  # Table 1 'KT, % = 70.2' (Zhang 2020 [Ref 19]); 70.2% = 0.702
    lt50_imm            <- fixed(log(17.4))   ; label("Incubation time for half-maximal time-dependent immune inhibition T50, taken from Zhang 2020 (day)") # Table 1 'T50, d = 17.4' (Zhang 2020 [Ref 19])
    gammat_imm          <- fixed(5)           ; label("Hill steepness of time-dependent adaptive immune inhibition, taken from Zhang 2020 (unitless)")      # Table 1 'gamma_T = 5' (Zhang 2020 [Ref 19])

    # Initial pulmonary bacterial load at infection (t = 0) is not tabulated
    # in Table 1; digitised from Supplementary Figure S3 at day 0:
    # observed ln(CFU/lung) ~= 3.3 (exp(3.3) ~= 27.1 CFU/lung).
    lrbase <- fixed(3.3) ; label("Initial pulmonary bacterial load at inoculation; digitised from Figure S3 (CFU)") # Digitised from Supplementary Figure S3 (day 0 observed ln CFU/lung ~= 3.3); not paper-tabulated

    # -----------------------------------------------------------------------
    # Interindividual variability (Ngara 2025 Table 1)
    # Table 1 footnote: CV = sqrt(exp(omega^2) - 1) => omega^2 = log(CV^2 + 1).
    # IIV F = 17.4% (26% RSE) => log(0.174^2 + 1) = 0.029826.
    # -----------------------------------------------------------------------
    etalfdepot ~ 0.029826  # Table 1 'IIV F, CV% = 17.4 (26% RSE)'; omega^2 = log(0.174^2 + 1)

    # -----------------------------------------------------------------------
    # Residual unexplained variability (Ngara 2025 Table 1)
    # PK: combined additive + proportional error.
    # PD: additive error on natural-log CFU/lung (Supplementary Figure S3
    # caption: 'Model development and validation were performed on a natural
    # logarithmic scale').
    # -----------------------------------------------------------------------
    addSd         <- 0.105 ; label("Additive residual error on BTZ-043 plasma concentration (mg/L)")          # Table 1 'Additive error, mgL-1 = 0.105 (57% RSE)'
    propSd        <- 0.141 ; label("Proportional residual error on BTZ-043 plasma concentration (fraction)")  # Table 1 'Proportional error, CV% = 14.1 (19% RSE)'
    addSd_log_cfu <- 1.416 ; label("Additive residual error on natural-log lung bacterial burden (unitless)") # Table 1 'Additive error, log CFU lung-1 = 1.416 (5% RSE)'
  })

  model({
    # 1. Individual PK parameters
    cl       <- exp(lcl)
    vc       <- exp(lvc)
    vp       <- exp(lvp)
    q        <- exp(lq)
    tmax_abs <- exp(ltmax_abs)
    kt_abs   <- exp(lkt_abs)

    # 2. Micro-constants (1/h)
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 3. PK ODEs (Supplementary Equations S4, S5, S7, S8)
    # Note: Supplement prints Km * A1 in the denominator of Eq. S2/S4/S7,
    # a typographical error for the Michaelis-Menten sum Km + A1.
    abs_rate <- tmax_abs * depot / (kt_abs + depot)
    d/dt(depot)       <- -abs_rate
    d/dt(central)     <-  abs_rate - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # 4. Bioavailability with IIV
    f(depot) <- exp(lfdepot + etalfdepot)

    # 5. Plasma concentration (mg/L)
    Cc <- central / vc

    # 6. Murine M. tuberculosis H37Rv bacterial dynamics and BTZ-043 Emax kill
    # (Supplementary Equations S9, S10, and S12 with gamma = 1, no delay).
    # Time in model is hours; convert to days (t_day) for T50 (days) and
    # divide daily bacterial rates (1/day) by 24 to obtain hourly rates (1/h).
    kgrow  <- exp(lkgrow + cov_study_kw115_kgrow * STUDY_KW115)
    kdeath <- exp(lkdeath)
    b50    <- exp(lb50_imm)
    t50    <- exp(lt50_imm)
    emax   <- exp(lemax)
    ec50   <- exp(lec50)

    t_day <- t / 24
    b_pos <- max(bacteria, 1e-12)
    rb    <- (b_pos / b50)^gammab_imm
    rt    <- (t_day / t50)^gammat_imm
    f_b   <- 1 - kb_imm * rb / (1 + rb)
    f_t   <- 1 - kt_imm * rt / (1 + rt)
    eff   <- emax * max(Cc, 0) / (ec50 + max(Cc, 0))

    d/dt(bacteria) <- ((kgrow * f_b * f_t - kdeath - eff) / 24) * bacteria
    bacteria(0)    <- exp(lrbase)

    # 7. Observations and residual error
    log_cfu <- log(max(bacteria, 1e-6))

    Cc      ~ add(addSd) + prop(propSd)
    log_cfu ~ add(addSd_log_cfu)
  })
}
