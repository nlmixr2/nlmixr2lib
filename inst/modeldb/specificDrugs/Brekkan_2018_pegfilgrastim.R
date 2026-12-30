Brekkan_2018_pegfilgrastim <- function() {
  description <- "Bidirectional population PK/PD model for pegfilgrastim (PG) and absolute neutrophil count (ANC) in healthy volunteers after single 6 mg subcutaneous doses. PK is one-compartment with sequential zero- and first-order absorption (zero-order input rate R1 into a depot, then first-order Ka into central) and parallel elimination by a linear ANC-dependent pathway (CL/F * ANC) and a saturable non-specific Michaelis-Menten pathway (Vmax/F, Km). PD is a maturation chain of four transit compartments and a circulating compartment, with production set by the baseline ANC, a fixed 120 h mean maturation time and a fixed 7 h circulating-neutrophil half-life, plus three Emax drug effects: proliferation (on production), maturation (on the transit rate) and margination (an apparent expansion of the ANC distribution volume that produces the early post-dose ANC dip)."
  reference <- paste(
    "Brekkan A, Lopez-Lazaro L, Yngman G, Plan EL, Acharya C, Hooker AC,",
    "Kankanwadi S, Karlsson MO. A Population Pharmacokinetic-Pharmacodynamic",
    "Model of Pegfilgrastim. AAPS J. 2018;20(5):91.",
    "doi:10.1208/s12248-018-0249-y"
  )
  vignette <- "Brekkan_2018_pegfilgrastim"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL", ANC = "10^9 cells/L")
  dosing <- "depot"

  # The final model (Table I) has no covariate effects; covariates were
  # characterised afterwards with a full random effects model (FREM).
  covariateData <- list()

  # FREM-screened covariates (Methods page 3; Appendix 1 Figs 8-9; Appendix 2
  # Tables II-III). None is used in model(): the paper reports that no single
  # covariate explained more than 2% of the variability in AUC or Cmax
  # (Results page 5; Discussion page 9), and the FREM forest-plot effects are
  # graphical only.
  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-constant covariate tested in the FREM analysis (Methods page 3). Effects shown only graphically (Appendix 1 Figs 8-9); not part of the Table I model. Reference value not tabulated.",
      source_name = "WT"
    ),
    LBM = list(
      description = "Lean body mass (Janmahasatian et al.)",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Brekkan 2018 uses the alias 'LBW' (lean body weight), computed with the Janmahasatian formula (Methods page 3, ref 20); the canonical nlmixr2lib column is LBM. Second most influential FREM covariate after sex (Discussion page 9), still explaining a minority of the variability. Reference value not tabulated.",
      source_name = "LBW"
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-constant covariate tested in the FREM analysis (Methods page 3). Not part of the Table I model.",
      source_name = "BMI"
    ),
    AGE = list(
      description = "Subject age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-constant covariate tested in the FREM analysis (Methods page 3). Not part of the Table I model.",
      source_name = "AGE"
    ),
    SEXF = list(
      description = "Sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "43% female (Results, Data, page 3). Most influential FREM covariate (Discussion page 9) but explains a minority of parameter variability. Not part of the Table I model.",
      source_name = "SEX"
    ),
    RACE_WHITE = list(
      description = "Race indicator (1 = White / Caucasian, 0 = other)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-Caucasian)",
      notes = "86% Caucasian (Results, Data, page 3). Tested via FREM as a time-constant covariate. Not part of the Table I model.",
      source_name = "RACE"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 174L,
    n_studies = 1L,
    n_occasions = 445L,
    age_range = NA_character_,
    weight_range = NA_character_,
    sex_female_pct = 43,
    race_ethnicity = c(Caucasian = 86, Other = 14),
    disease_state = "Healthy adult volunteers, drug-naive (no measurable baseline PG); occasions with anti-PEG or anti-drug antibody positivity excluded.",
    dose_range = "Single 6 mg subcutaneous pegfilgrastim per period in a double-blind three-way crossover of a proposed biosimilar (BIOS_PG) and US- and EU-sourced Neulasta (US_PG, EU_PG), with at least 5 weeks washout. Individual doses were the median assayed syringe contents per batch: 6.6 and 6.7 mg (two BIOS_PG batches), 6.3 mg (US_PG) and 6.2 mg (EU_PG).",
    regions = "USA",
    notes = "Study PG-01-003. 192 subjects enrolled; 174 analysed after excluding 15 subjects with measurable baseline PG and ADA-positive occasions; 445 dosing occasions (Methods, Data, page 2; Results, Data, page 3; Discussion page 7). The paper tabulates no age or weight ranges."
  )

  compartmentData <- list(
    depot = list(analyte = "pegfilgrastim", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "pegfilgrastim", units = "mg", specimen = "plasma", verified = TRUE),
    precursor1 = list(
      analyte = "maturing neutrophils",
      units = "10^9 cells/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    precursor2 = list(
      analyte = "maturing neutrophils",
      units = "10^9 cells/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    precursor3 = list(
      analyte = "maturing neutrophils",
      units = "10^9 cells/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    precursor4 = list(
      analyte = "maturing neutrophils",
      units = "10^9 cells/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    circ = list(
      analyte = "circulating neutrophils (before the margination volume scaling)",
      units = "10^9 cells/L",
      specimen = "whole blood",
      verified = TRUE
    )
  )

  paper_specific_parameters <- c("lmmt")

  ini({
    # Structural PK -- Brekkan 2018 Table I (page 5), the combined PKPD model
    # before covariate inclusion. Frel is fixed to 1 because no intravenous
    # data were available (Methods page 2).
    lka     <- log(0.0114)  ; label("First-order absorption rate constant Ka (1/h)")             # Table I page 5: Ka 0.0114 1/h, RSE 2.78%
    lr_depot     <- log(2.84)    ; label("Zero-order input rate R1 into the depot (mg/h)")            # Table I page 5: R1 2.84 mg/h, RSE 23.8%
    lfdepot <- fixed(log(1)); label("Relative bioavailability Frel (fraction)")                  # Table I page 5: Frel 1, Fixed; Methods page 2
    lvc     <- log(1.81)    ; label("Apparent central volume Vc/F (L)")                          # Table I page 5: Vc/F 1.81 L, RSE 7.31%
    lvmax   <- log(0.0467)  ; label("Maximum saturable elimination rate Vmax/F (mg/h)")          # Table I page 5: Vmax/F 0.0467 mg/h, RSE 0.726%
    lkm     <- log(2.05)    ; label("Michaelis-Menten constant Km (ng/mL)")                      # Table I page 5: Km 2.05 ng/mL, RSE 3.38%
    # Table I prints the unit as '10^6 cells L/h'. model() divides by 1000, so
    # the coefficient acts as mL/h per 10^9 cells/L; see the comment there.
    lcl_anc <- log(2.80)    ; label("Baseline ANC-dependent clearance CL/F (mL/h/(10^9 cells/L))") # Table I page 5: CL/F 2.80 '10^6 cells L/h', RSE 13.0%

    # Structural PD -- Brekkan 2018 Table I (page 5). MMT and T1/2 were fixed
    # to literature values (Results page 3: 'The typical value of circulating
    # neutrophil elimination was fixed to the frequently reported half-life
    # (~7 h)'; 'MMT was fixed to 120 h'). BASE is the only estimated turnover
    # parameter (Discussion page 9).
    lrbase  <- log(2.70)       ; label("Baseline neutrophil count BASE (10^9 cells/L)")           # Table I page 5: BASE 2.70, RSE 3.75%
    lthalf <- fixed(log(7))   ; label("Circulating neutrophil half-life T1/2 (h)")               # Table I page 5: T1/2 7 h, Fixed
    lmmt   <- fixed(log(120)) ; label("Mean maturation time MMT (h)")                            # Table I page 5: MMT 120 h, Fixed

    # Drug effects -- Eqs 2-4 (page 4). One EC50 is shared by the proliferation
    # and maturation effects; the margination effect scales Emax,prol and EC50
    # by Emax,Scale and EC50Scale (Results page 4).
    lec50       <- log(9.24)   ; label("EC50 for the proliferation and maturation effects (ng/mL)")     # Table I page 5: EC50 9.24 ng/mL, RSE 7.57%
    lemax_mat   <- log(102)    ; label("Emax,mat: maximum proportional effect on maturation rate (unitless)")    # Table I page 5: Emax,mat 102, RSE 8.78%
    lemax_prol  <- log(109)    ; label("Emax,prol: maximum proportional effect on production rate (unitless)")   # Table I page 5: Emax,prol 109, RSE 7.64%
    lec50_scale <- log(0.477)  ; label("EC50Scale: EC50 scaling for the margination effect (unitless)")          # Table I page 5: EC50Scale 0.477, RSE 5.78%
    lemax_scale <- log(0.0622) ; label("Emax,Scale: Emax,prol scaling for the margination effect (unitless)")    # Table I page 5: Emax,Scale 0.0622, RSE 1.23%

    # Inter-individual variability -- Table I (page 5) reports IIV as SD
    # (footnote b), so each variance is SD^2. IIV is log-normal on every PK
    # parameter except Vmax ('unsupported', Results page 4). The PK parameters
    # had a full Omega block whose correlations Table I does not print; they
    # are left uncorrelated here. IOV (Table I: Ka 0.113, R1 0.537, Frel
    # 0.0897, T1/2 0.0883) is not encoded.
    etalka     ~ 0.053361 # Table I page 5: IIV Ka SD 0.231
    etalvc     ~ 0.281961 # Table I page 5: IIV Vc SD 0.531
    etalcl_anc ~ 0.255025 # Table I page 5: IIV CL SD 0.505
    etalkm     ~ 0.271441 # Table I page 5: IIV Km SD 0.521
    etalr_depot     ~ 0.104329 # Table I page 5: IIV R1 SD 0.323
    etalfdepot ~ 0.045796 # Table I page 5: IIV Frel SD 0.214
    etalrbase   ~ 0.063504 # Table I page 5: IIV BASE SD 0.252
    etalthalf  ~ 0.075076 # Table I page 5: IIV T1/2 SD 0.274

    # EC50, Emax,mat and Emax,prol share an Omega block (Results page 4).
    # Variances are the Table I SDs squared (0.817, 0.417, 0.892). Table I
    # prints no correlations, so the off-diagonals are taken from the FREM IIV
    # correlations of Appendix 2 Table III (page 12): r(EC50, Emax,mat) 0.27,
    # r(EC50, Emax,prol) 0.58, r(Emax,mat, Emax,prol) 0.24.
    #   cov = r * SD_i * SD_j: 0.27*0.817*0.417 = 0.09199,
    #   0.58*0.817*0.892 = 0.42269, 0.24*0.417*0.892 = 0.08927
    etalec50 + etalemax_mat + etalemax_prol ~ c(
      0.667489,
      0.091986, 0.173889,
      0.422691, 0.089273, 0.795664
    ) # Table I page 5 (IIV SDs) and Table III page 12 (FREM correlations)

    # Residual error -- Table I (page 5), SD on the log scale; 'Residual errors
    # in the PK and PD models were additive on the log scale, resulting in
    # proportional residual errors on a normal scale' (Methods page 2).
    expSd      <- 0.272 ; label("Residual SD on the log scale, PG concentration (unitless)") # Table I page 5: RUV PK SD 0.272, RSE 3.98%
    expSd_ANC <- 0.255 ; label("Residual SD on the log scale, ANC (unitless)")              # Table I page 5: RUV PD SD 0.255, RSE 2.75%
  })

  model({
    # Individual PK parameters
    ka     <- exp(lka + etalka)
    r_depot     <- exp(lr_depot + etalr_depot)
    frel   <- exp(lfdepot + etalfdepot)
    vc     <- exp(lvc + etalvc)
    vmax   <- exp(lvmax)
    km     <- exp(lkm + etalkm)
    cl_anc <- exp(lcl_anc + etalcl_anc)

    # Individual PD parameters
    base_anc   <- exp(lrbase + etalrbase)
    thalf_anc  <- exp(lthalf + etalthalf)
    mmt        <- exp(lmmt)
    ec50       <- exp(lec50 + etalec50)
    emax_mat   <- exp(lemax_mat + etalemax_mat)
    emax_prol  <- exp(lemax_prol + etalemax_prol)
    ec50_scale <- exp(lec50_scale)
    emax_scale <- exp(lemax_scale)

    # Four transit compartments, each with rate ktr = 4 / MMT, so the chain's
    # mean transit time equals MMT (Results page 3; Fig 2). Circulating
    # neutrophils are eliminated at ln(2) / T1/2 (Fig 2).
    ktr   <- 4 / mmt
    kcirc <- log(2) / thalf_anc
    kin   <- kcirc * base_anc

    # PG concentration: central (mg) / vc (L) is mg/L; x 1000 gives ng/mL, the
    # unit of Km and EC50 in Table I.
    Cc <- central / vc * 1000

    # Drug effects, Eqs 2-4 (page 4). Each multiplies its rate by (1 + effect)
    # (Methods page 2).
    mat_eff  <- emax_mat * Cc / (ec50 + Cc)
    prol_eff <- emax_prol * Cc / (ec50 + Cc)
    marg_eff <- emax_prol * emax_scale * Cc / (ec50 * ec50_scale + Cc)

    # Margination 'increased the apparent volume of distribution of the ANC
    # compartment' (Fig 2 caption, page 5; Results page 3; Discussion page 8),
    # giving the early post-dose drop in ANC. The circulating pool circ is
    # therefore divided by (1 + margination effect) to give the observed ANC,
    # and circ itself is eliminated at the unmodified kcirc.
    ANC <- circ / (1 + marg_eff)

    # ANC-dependent PG elimination uses the observed ANC (10^9 cells/L).
    # Table I prints CL/F = 2.80 in '10^6 cells L/h'. Read against ANC in
    # 10^9 cells/L the coefficient is divided by 1000 (mL/h -> L/h per
    # 10^9 cells/L): only this scaling reproduces the paper's PK AUC (observed
    # 4359, simulated 4523 ng*h/mL, Results page 4) and the ~50% PK AUC
    # increase for a 10% dose increase (Abstract; Fig 5). Without it PK AUC
    # is about 34-fold lower.
    cl_anc_t <- cl_anc / 1000 * ANC

    # PK: zero-order input into the depot (rate R1, see rate(depot) below),
    # first-order absorption, then linear ANC-dependent plus saturable
    # non-specific elimination (Eq 1, page 2; Fig 2).
    d/dt(depot)   <- -ka * depot
    d/dt(central) <- ka * depot - cl_anc_t * central / vc - vmax * Cc / (km + Cc)

    # PD: four transit compartments and the circulating pool (Fig 2). PG
    # stimulates production (prol_eff) and the transit rate (mat_eff).
    d/dt(precursor1) <- kin * (1 + prol_eff) - ktr * (1 + mat_eff) * precursor1
    d/dt(precursor2) <- ktr * (1 + mat_eff) * (precursor1 - precursor2)
    d/dt(precursor3) <- ktr * (1 + mat_eff) * (precursor2 - precursor3)
    d/dt(precursor4) <- ktr * (1 + mat_eff) * (precursor3 - precursor4)
    d/dt(circ)       <- ktr * (1 + mat_eff) * precursor4 - kcirc * circ

    # Steady state before dosing: production kin = kcirc * BASE flows through
    # each transit pool at rate ktr, so each holds kin / ktr; circ holds BASE.
    precursor1(0) <- kin / ktr
    precursor2(0) <- kin / ktr
    precursor3(0) <- kin / ktr
    precursor4(0) <- kin / ktr
    circ(0)       <- base_anc

    # Zero-order input of the dose into the depot at rate R1 (mg/h). Dose
    # records need rate = -1 so that rxode2 uses this modelled rate; the input
    # then lasts frel * amt / r_depot hours.
    f(depot)    <- frel
    rate(depot) <- r_depot

    Cc  ~ lnorm(expSd)
    ANC ~ lnorm(expSd_ANC)
  })
}
