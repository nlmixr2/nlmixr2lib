Cazer_2017_chlortetracycline_cattle_qsp <- function() {
  description <- paste(
    "Veterinary (cattle). QSP. Nine-compartment mechanistic PK/PD and enteric",
    "Escherichia coli antimicrobial-resistance population-dynamics model for",
    "oral chlortetracycline (CTC) in feedlot beef steers (Cazer et al. 2017,",
    "Front Microbiol 8:1753; Corrigendum 2018, Front Microbiol 9:949). Six",
    "linear PK compartments track CTC amounts (mg) through the stomachs,",
    "upper one-third small intestine (duodenum), remaining two-thirds small",
    "intestine, systemic plasma (central), peripheral tissues (peripheral1),",
    "and large intestine, with abiotic degradation in all compartments,",
    "first-order absorption from the upper small intestine into plasma, and",
    "biliary recirculation back to the upper small intestine. Active",
    "(unadsorbed) large-intestine CTC concentration inhibits the logistic",
    "growth of three E. coli subpopulations (susceptible, intermediate, and",
    "resistant; CFU/g digesta) via subpopulation-specific sigmoid Emax PD",
    "models parameterized from anaerobic MICs and Hill coefficients, coupled",
    "with bacterial inflow, outflow, resistance fitness cost, and",
    "frequency-dependent horizontal plasmid/transposon transfer. Between-animal",
    "variability across the 27 Monte Carlo parameters of Tables 2A and 2B is",
    "encoded via exact inverse-CDF transformations (Uniform, Beta, Gamma, and",
    "truncated Weibull) driven by 27 independent unit-normal random effects,",
    "so stochastic simulation reproduces the exact published Monte Carlo",
    "distributions while zeroRe() yields the exact distribution-median steer.",
    "Oral CTC feed regimens (ARLA 70 mg/day x 28 d, ADC 350 mg/day x 28 d,",
    "ADT 22 mg/kg/day x 5 d) are supplied as 12-h daytime zero-order infusions",
    "into the stomach compartment. No experimental residual error was",
    "estimated in the source; propSd is a placeholder."
  )

  reference <- paste(
    "Cazer CL, Ducrot L, Volkova VV, Grohn YT. Monte Carlo Simulations",
    "Suggest Current Chlortetracycline Drug-Residue Based Withdrawal Periods",
    "Would Not Control Antimicrobial Resistance Dissemination from Feedlot",
    "to Slaughterhouse. Front Microbiol. 2017;8:1753.",
    "doi:10.3389/fmicb.2017.01753.",
    "Corrigendum: Front Microbiol. 2018;9:949.",
    "doi:10.3389/fmicb.2018.00949.",
    "Equations from Tables 1A-1B (corrected per the 2018 Corrigendum) and",
    "Supplementary Material MATLAB code; parameter distributions from",
    "Tables 2A-2B and Supplementary Material.",
    sep = " "
  )

  vignette <- "Cazer_2017_chlortetracycline_cattle_qsp"

  paper_specific_parameters <- c(
    "fads_li_max",
    "fads_li_min",
    "fbile_max",
    "fbile_min",
    "finit_bact_max",
    "finit_bact_min",
    "fitcost_max",
    "fitcost_min",
    "kfec_max",
    "kfec_min",
    "kplasmid_scale",
    "kplasmid_shape",
    "kplasmid_shift",
    "kt_duodenum_max",
    "kt_duodenum_min",
    "kt_ileocolic_max",
    "kt_ileocolic_min",
    "nmax_log10_max",
    "nmax_log10_min",
    "nmax_scale",
    "nmax_shape",
    "nmax_shift",
    "pin_int_max",
    "pin_int_min",
    "pin_res_max",
    "pin_res_min",
    "v_large_intestine_min"
  )
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  dosing <- "stomach"

  compartmentData <- list(
    stomach = list(
      analyte = "chlortetracycline",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    duodenum = list(
      analyte = "chlortetracycline",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    a_small_intestine = list(
      analyte = "chlortetracycline",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "chlortetracycline",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "chlortetracycline",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    a_large_intestine = list(
      analyte = "chlortetracycline",
      units = "mg",
      specimen = "faeces",
      verified = TRUE
    ),
    bact_susceptible = list(
      analyte = "Escherichia coli (tetracycline-susceptible)",
      units = "CFU/g",
      specimen = "faeces",
      verified = TRUE
    ),
    bact_intermediate = list(
      analyte = "Escherichia coli (tetracycline-intermediate)",
      units = "CFU/g",
      specimen = "faeces",
      verified = TRUE
    ),
    bact_resistant = list(
      analyte = "Escherichia coli (tetracycline-resistant)",
      units = "CFU/g",
      specimen = "faeces",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight of the beef steer",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Held constant at 300 kg in Cazer 2017 Table 2A and MATLAB code",
        "(bw = 300). Scales plasma volume Vp = 0.057 * WT (L) and manure",
        "excretion volume (0.001667 + 0.00075) * WT (L/h); also determines",
        "the ADT daily dose (22 mg/kg/day = 6600 mg/day at 300 kg) when",
        "constructing dosing events."
      ),
      source_name = "bw"
    )
  )

  # Unit-normal latent random effects driving exact inverse-CDF Monte Carlo
  # draws for the 27 stochastic parameters of Tables 2A and 2B. Each maps
  # through phi(eta) ~ Uniform(0, 1) into its published Beta, Uniform,
  # Gamma, or truncated Weibull distribution rather than pairing 1-to-1
  # with a single log-scale typical value in ini().
  paper_specific_etas <- c(
    "etakdeg",
    "etakst",
    "etakt_duodenum",
    "etakt_ileocolic",
    "etakfec",
    "etafbile",
    "etafads_li",
    "etavli",
    "etanmax",
    "etafinit_bact",
    "etapin_res",
    "etapin_int",
    "etakgrow",
    "etakplasmid_si",
    "etakplasmid_sr",
    "etakplasmid_ir",
    "etakin_bact",
    "etakout_bact",
    "etafitcost",
    "etastart_res",
    "etastart_int",
    "etahill_res",
    "etahill_int",
    "etahill_susc",
    "etamic_res",
    "etamic_int",
    "etamic_susc"
  )

  population <- list(
    species = "cattle (beef steer)",
    n_subjects = 1000L,
    n_studies = NA_integer_,
    weight_range = "300 kg (constant model reference steer)",
    weight_median = "300 kg",
    disease_state = paste(
      "feedlot beef cattle fed a grain-based diet under U.S. oral",
      "chlortetracycline indications: liver abscess reduction (ARLA),",
      "disease control (ADC), and disease treatment (ADT)"
    ),
    dose_range = paste(
      "ARLA: 70 mg/head/day for 28 days; ADC: 350 mg/head/day for 28 days;",
      "ADT: 22 mg/kg/day (6600 mg/head/day for a 300 kg steer) for 5 days;",
      "all administered over a 12-h daytime feeding window after a 48-h",
      "pre-treatment equilibration period (Table 1A Eqs. 1-4)"
    ),
    organism = "generic Escherichia coli in bovine large intestine (susceptible, intermediate, and resistant subpopulations)",
    regions = "United States (U.S. FDA label indications; Canadian 5-10 day withdrawals also discussed)",
    notes = paste(
      "Monte Carlo mechanistic simulation study (1,000 virtual steers per",
      "scenario across 4 scenarios: No CTC, ARLA, ADC, ADT; 4,000 total",
      "realizations). Parameter distributions were synthesized from published",
      "cattle, swine, dog, rat, and in-vitro literature (Tables 2A-2B and",
      "Supplementary Material Table 1). Cattle were assumed to eat a",
      "grain-based concentrate diet. No individual-animal PK or bacterial",
      "time-course data were fitted within this paper."
    )
  )

  ini({
    # ------------------------------------------------------------------
    # Pharmacokinetic constants (Table 2A; MATLAB PKSTOCHA block)
    # ------------------------------------------------------------------
    lka  <- fixed(log(0.0478)) ; label("Absorption rate constant from upper small intestine to plasma (1/h)") # Table 2A, ka = 0.0478 /h (Reinbold et al. 2010)
    lk12 <- fixed(log(0.7500)) ; label("Distribution rate constant from plasma to tissues (1/h)")             # Table 2A, kpt = 0.7500 /h (Bradley et al. 1982)
    lk21 <- fixed(log(0.1620)) ; label("Distribution rate constant from tissues to plasma (1/h)")             # Table 2A, ktp = 0.1620 /h (Bradley et al. 1982)
    lkel <- fixed(log(1.1400)) ; label("Total elimination rate constant from plasma (1/h)")                   # Table 2A, ke = 1.1400 /h (Bradley et al. 1982)
    lvc  <- fixed(log(0.057))  ; label("Plasma volume per kg body weight (L/kg)")                             # Table 2A, Vp = 0.057 * bw L (Hansard et al. 1953)

    # ------------------------------------------------------------------
    # Pharmacokinetic Monte Carlo distribution hyperparameters (Table 2A)
    # ------------------------------------------------------------------
    kdeg_alpha       <- fixed(0.54)   ; label("Beta shape1 parameter for CTC abiotic degradation rate (unitless)")          # Table 2A, delta ~ Beta(0.54, 37.4) /h
    kdeg_beta        <- fixed(37.4)   ; label("Beta shape2 parameter for CTC abiotic degradation rate (unitless)")          # Table 2A, delta ~ Beta(0.54, 37.4) /h
    kst_min          <- fixed(0.0535) ; label("Lower bound of stomachs-to-small-intestine flow rate (1/h)")                 # Table 2A, gamma_s ~ Uniform(0.0535, 0.0895) /h
    kst_max          <- fixed(0.0895) ; label("Upper bound of stomachs-to-small-intestine flow rate (1/h)")                 # Table 2A, gamma_s ~ Uniform(0.0535, 0.0895) /h
    kt_duodenum_min  <- fixed(0.250)  ; label("Lower bound of upper-1/3 small-intestine flow rate (1/h)")                   # Table 2A, gamma_upper_si ~ Uniform(0.250, 0.416) /h
    kt_duodenum_max  <- fixed(0.416)  ; label("Upper bound of upper-1/3 small-intestine flow rate (1/h)")                   # Table 2A, gamma_upper_si ~ Uniform(0.250, 0.416) /h
    kt_ileocolic_min <- fixed(0.100)  ; label("Lower bound of lower-2/3 small-intestine flow rate (1/h)")                   # Table 2A, gamma_rest_si ~ Uniform(0.100, 0.166) /h
    kt_ileocolic_max <- fixed(0.166)  ; label("Upper bound of lower-2/3 small-intestine flow rate (1/h)")                   # Table 2A, gamma_rest_si ~ Uniform(0.100, 0.166) /h
    kfec_min         <- fixed(0.100)  ; label("Lower bound of large-intestine outflow rate (1/h)")                          # Table 2A, gamma_li ~ Uniform(0.100, 0.166) /h
    kfec_max         <- fixed(0.166)  ; label("Upper bound of large-intestine outflow rate (1/h)")                          # Table 2A, gamma_li ~ Uniform(0.100, 0.166) /h
    fbile_min        <- fixed(0.39)   ; label("Lower bound of plasma CTC fraction eliminated via bile (fraction)")          # Table 2A, Eb ~ Uniform(0.39, 0.64) (Table 2A prints unit h-1 in error; dimensionless fraction)
    fbile_max        <- fixed(0.64)   ; label("Upper bound of plasma CTC fraction eliminated via bile (fraction)")          # Table 2A, Eb ~ Uniform(0.39, 0.64)
    fads_li_min      <- fixed(0.69)   ; label("Lower bound of CTC fraction adsorbed to large-intestine digesta (fraction)") # Table 2A, eta ~ Uniform(0.69, 0.89); MATLAB eta_li
    fads_li_max      <- fixed(0.89)   ; label("Upper bound of CTC fraction adsorbed to large-intestine digesta (fraction)") # Table 2A, eta ~ Uniform(0.69, 0.89); MATLAB eta_li
    v_large_intestine_min          <- fixed(6)      ; label("Lower bound of large-intestine contents volume (L)")                         # Table 2A, Vli ~ Uniform(6, 22) L (Volkova et al. 2017)
    v_large_intestine_max          <- fixed(22)     ; label("Upper bound of large-intestine contents volume (L)")                         # Table 2A, Vli ~ Uniform(6, 22) L (Volkova et al. 2017)

    # ------------------------------------------------------------------
    # E. coli population dynamics distribution hyperparameters (Table 2B)
    # ------------------------------------------------------------------
    fitcost_min    <- fixed(0)      ; label("Lower bound of resistance fitness cost for intermediate and resistant E. coli (fraction)") # Table 2B, alpha_i = alpha_r ~ Uniform(0, 0.03)
    fitcost_max    <- fixed(0.03)   ; label("Upper bound of resistance fitness cost for intermediate and resistant E. coli (fraction)") # Table 2B, alpha_i = alpha_r ~ Uniform(0, 0.03)
    kgrow_min      <- fixed(0.05)   ; label("Lower bound of maximum specific E. coli growth rate (1/h)")                                # Table 2B, r ~ Uniform(0.05, 0.5) /h
    kgrow_max      <- fixed(0.5)    ; label("Upper bound of maximum specific E. coli growth rate (1/h)")                                # Table 2B, r ~ Uniform(0.05, 0.5) /h
    kin_bact_min   <- fixed(0.001)  ; label("Lower bound of fractional E. coli inflow rate into large intestine (1/h)")                 # Table 2B, lambda_in ~ Uniform(0.001, 0.01) /h
    kin_bact_max   <- fixed(0.01)   ; label("Upper bound of fractional E. coli inflow rate into large intestine (1/h)")                 # Table 2B, lambda_in ~ Uniform(0.001, 0.01) /h
    kout_bact_min  <- fixed(0.01)   ; label("Lower bound of fractional E. coli outflow rate from large intestine (1/h)")                # Table 2B, lambda_out ~ Uniform(0.01, 0.02) /h
    kout_bact_max  <- fixed(0.02)   ; label("Upper bound of fractional E. coli outflow rate from large intestine (1/h)")                # Table 2B, lambda_out ~ Uniform(0.01, 0.02) /h
    nmax_scale     <- fixed(14.03)  ; label("Weibull scale parameter for shifted log10 carrying capacity (unitless)")                   # Table 2B & MATLAB makedist('Weibull', 14.03, 20.32)
    nmax_shape     <- fixed(20.32)  ; label("Weibull shape parameter for shifted log10 carrying capacity (unitless)")                   # Table 2B & MATLAB makedist('Weibull', 14.03, 20.32)
    nmax_shift     <- fixed(7.59)   ; label("Shift subtracted from Weibull draw for log10 carrying capacity (unitless)")                # Table 2B, 10^(Weibull(14.03, 20.32) - 7.59) CFU/g
    nmax_log10_min <- fixed(3)      ; label("Lower truncation bound for log10 carrying capacity (unitless)")                            # MATLAB truncate(..., 3+7.59, 8+7.59)
    nmax_log10_max <- fixed(8)      ; label("Upper truncation bound for log10 carrying capacity (unitless)")                            # MATLAB truncate(..., 3+7.59, 8+7.59)
    finit_bact_min <- fixed(0.1)    ; label("Lower bound of initial total E. coli population as fraction of Nmax (fraction)")           # Methods & MATLAB pop = Nmax * unifrnd(0.1, 0.9)
    finit_bact_max <- fixed(0.9)    ; label("Upper bound of initial total E. coli population as fraction of Nmax (fraction)")           # Methods & MATLAB pop = Nmax * unifrnd(0.1, 0.9)
    kplasmid_shape <- fixed(94.17)  ; label("Gamma shape parameter for shifted log10 plasmid transfer rate (unitless)")                 # Table 2B & MATLAB gamrnd(94.17, 0.16)
    kplasmid_scale <- fixed(0.16)   ; label("Gamma scale parameter for shifted log10 plasmid transfer rate (unitless)")                 # Table 2B & MATLAB gamrnd(94.17, 0.16)
    kplasmid_shift <- fixed(22.57)  ; label("Shift subtracted from Gamma draw for log10 plasmid transfer rate (unitless)")              # Table 2B, 10^(Gamma(94.17, 0.16) - 22.57) /h
    pin_res_min    <- fixed(0.16)   ; label("Lower bound of resistant fraction in inflowing and initial E. coli (fraction)")            # Table 2B, pr & start_r ~ Uniform(0.16, 0.61)
    pin_res_max    <- fixed(0.61)   ; label("Upper bound of resistant fraction in inflowing and initial E. coli (fraction)")            # Table 2B, pr & start_r ~ Uniform(0.16, 0.61)
    pin_int_min    <- fixed(0.02)   ; label("Lower bound of intermediate fraction in inflowing and initial E. coli (fraction)")         # Table 2B, pi & start_i ~ Uniform(0.02, 0.15)
    pin_int_max    <- fixed(0.15)   ; label("Upper bound of intermediate fraction in inflowing and initial E. coli (fraction)")         # Table 2B, pi & start_i ~ Uniform(0.02, 0.15)

    # ------------------------------------------------------------------
    # Pharmacodynamic constants and distribution hyperparameters (Table 1B, 2B)
    # ------------------------------------------------------------------
    e0            <- fixed(1)     ; label("Baseline E. coli growth rate multiplier without CTC (unitless)")          # Table 2B, E0 = 1 (Norcia et al. 1999)
    emax          <- fixed(1)     ; label("Maximum fractional growth rate inhibition by CTC (unitless)")            # Table 2B, Emax = 1 (Ahmad et al. 2015a,b)
    ec50_int      <- fixed(-1.24) ; label("Intercept of log2(EC50) vs log2(MIC) regression (unitless)")             # Table 1B Eq. 16 (Ahmad et al. 2015b)
    ec50_slope    <- fixed(1.09)  ; label("Slope of log2(EC50) vs log2(MIC) regression (unitless)")                 # Table 1B Eq. 16 (Ahmad et al. 2015b)
    hill_susc_min <- fixed(1.62)  ; label("Lower bound of Hill coefficient for susceptible E. coli (unitless)")     # Table 2B, Hs ~ Uniform(1.62, 2.23)
    hill_susc_max <- fixed(2.23)  ; label("Upper bound of Hill coefficient for susceptible E. coli (unitless)")     # Table 2B, Hs ~ Uniform(1.62, 2.23)
    hill_int_min  <- fixed(5.71)  ; label("Lower bound of Hill coefficient for intermediate E. coli (unitless)")    # Table 2B, Hi ~ Uniform(5.71, 9.53)
    hill_int_max  <- fixed(9.53)  ; label("Upper bound of Hill coefficient for intermediate E. coli (unitless)")    # Table 2B, Hi ~ Uniform(5.71, 9.53)
    hill_res_min  <- fixed(6.42)  ; label("Lower bound of Hill coefficient for resistant E. coli (unitless)")       # Table 2B, Hr ~ Uniform(6.42, 10)
    hill_res_max  <- fixed(10)    ; label("Upper bound of Hill coefficient for resistant E. coli (unitless)")       # Table 2B, Hr ~ Uniform(6.42, 10)
    mic_susc_min  <- fixed(0)     ; label("Lower bound of anaerobic MIC for susceptible E. coli (ug/mL)")           # Table 2B, MICs ~ Uniform(0, 4) ug/mL
    mic_susc_max  <- fixed(4)     ; label("Upper bound of anaerobic MIC for susceptible E. coli (ug/mL)")           # Table 2B, MICs ~ Uniform(0, 4) ug/mL
    mic_int_min   <- fixed(2.7)   ; label("Lower bound of anaerobic MIC for intermediate E. coli (ug/mL)")          # Table 2B, MICi ~ Uniform(2.7, 16) ug/mL
    mic_int_max   <- fixed(16)    ; label("Upper bound of anaerobic MIC for intermediate E. coli (ug/mL)")          # Table 2B, MICi ~ Uniform(2.7, 16) ug/mL
    mic_res_min   <- fixed(14.7)  ; label("Lower bound of anaerobic MIC for resistant E. coli (ug/mL)")             # Table 2B, MICr ~ Uniform(14.7, 128) ug/mL
    mic_res_max   <- fixed(128)   ; label("Upper bound of anaerobic MIC for resistant E. coli (ug/mL)")             # Table 2B, MICr ~ Uniform(14.7, 128) ug/mL

    # ------------------------------------------------------------------
    # Between-animal Monte Carlo variability (27 independent N(0, 1) draws)
    # Mapped through phi(eta) ~ Uniform(0, 1) to exact Table 2A/2B
    # distributions via inverse CDFs. Setting all etas to 0 via zeroRe()
    # evaluates every parameter at its exact distribution median.
    # ------------------------------------------------------------------
    etakdeg         ~ fixed(1) # Table 2A, delta ~ Beta(0.54, 37.4)
    etakst          ~ fixed(1) # Table 2A, gamma_s ~ Uniform(0.0535, 0.0895)
    etakt_duodenum  ~ fixed(1) # Table 2A, gamma_upper_si ~ Uniform(0.250, 0.416)
    etakt_ileocolic ~ fixed(1) # Table 2A, gamma_rest_si ~ Uniform(0.100, 0.166)
    etakfec         ~ fixed(1) # Table 2A, gamma_li ~ Uniform(0.100, 0.166)
    etafbile        ~ fixed(1) # Table 2A, Eb ~ Uniform(0.39, 0.64)
    etafads_li      ~ fixed(1) # Table 2A, eta_li ~ Uniform(0.69, 0.89)
    etavli          ~ fixed(1) # Table 2A, Vli ~ Uniform(6, 22)
    etanmax         ~ fixed(1) # Table 2B, Nmax ~ 10^(TruncWeibull(14.03, 20.32) - 7.59)
    etafinit_bact   ~ fixed(1) # Methods & MATLAB, pop = Nmax * Uniform(0.1, 0.9)
    etapin_res      ~ fixed(1) # Table 2B, pr ~ Uniform(0.16, 0.61)
    etapin_int      ~ fixed(1) # Table 2B, pi ~ Uniform(0.02, 0.15)
    etakgrow        ~ fixed(1) # Table 2B, r ~ Uniform(0.05, 0.5)
    etakplasmid_si  ~ fixed(1) # Table 2B, beta_si ~ 10^(Gamma(94.17, 0.16) - 22.57)
    etakplasmid_sr  ~ fixed(1) # Table 2B, beta_sr ~ 10^(Gamma(94.17, 0.16) - 22.57)
    etakplasmid_ir  ~ fixed(1) # Table 2B, beta_ir ~ 10^(Gamma(94.17, 0.16) - 22.57)
    etakin_bact     ~ fixed(1) # Table 2B, lambda_in ~ Uniform(0.001, 0.01)
    etakout_bact    ~ fixed(1) # Table 2B, lambda_out ~ Uniform(0.01, 0.02)
    etafitcost      ~ fixed(1) # Table 2B, alpha ~ Uniform(0, 0.03)
    etastart_res    ~ fixed(1) # Table 2B, start_r ~ Uniform(0.16, 0.61)
    etastart_int    ~ fixed(1) # Table 2B, start_i ~ Uniform(0.02, 0.15)
    etahill_res     ~ fixed(1) # Table 2B, Hr ~ Uniform(6.42, 10)
    etahill_int     ~ fixed(1) # Table 2B, Hi ~ Uniform(5.71, 9.53)
    etahill_susc    ~ fixed(1) # Table 2B, Hs ~ Uniform(1.62, 2.23)
    etamic_res      ~ fixed(1) # Table 2B, MICr ~ Uniform(14.7, 128)
    etamic_int      ~ fixed(1) # Table 2B, MICi ~ Uniform(2.7, 16)
    etamic_susc     ~ fixed(1) # Table 2B, MICs ~ Uniform(0, 4)

    # ------------------------------------------------------------------
    # Residual error placeholder (not estimated in Cazer 2017)
    # ------------------------------------------------------------------
    propSd <- fixed(0.10) ; label("Proportional residual error placeholder; not published (fraction)") # not reported in Cazer 2017; placeholder for nlmixr2 syntax
  })

  model({
    # ==================================================================
    # 1. Individual PK parameters (Table 2A; exact inverse-CDF draws)
    #    Each unit-normal eta is mapped via u <- phi(eta) ~ Uniform(0, 1)
    #    on its own line before applying the published inverse CDF.
    # ==================================================================
    ka           <- exp(lka)
    k12          <- exp(lk12)
    k21          <- exp(lk21)
    kel          <- exp(lkel)
    vc           <- exp(lvc) * WT

    u_kdeg         <- phi(etakdeg)
    u_kst          <- phi(etakst)
    u_kt_duodenum  <- phi(etakt_duodenum)
    u_kt_ileocolic <- phi(etakt_ileocolic)
    u_kfec         <- phi(etakfec)
    u_fbile        <- phi(etafbile)
    u_fads_li      <- phi(etafads_li)
    u_vli          <- phi(etavli)

    kdeg         <- ibetaInv(kdeg_alpha, kdeg_beta, u_kdeg)
    kst          <- kst_min + (kst_max - kst_min) * u_kst
    kt_duodenum  <- kt_duodenum_min + (kt_duodenum_max - kt_duodenum_min) * u_kt_duodenum
    kt_ileocolic <- kt_ileocolic_min + (kt_ileocolic_max - kt_ileocolic_min) * u_kt_ileocolic
    kfec         <- kfec_min + (kfec_max - kfec_min) * u_kfec
    fbile        <- fbile_min + (fbile_max - fbile_min) * u_fbile
    f_urine       <- 1 - fbile
    fads_li      <- fads_li_min + (fads_li_max - fads_li_min) * u_fads_li
    vli          <- v_large_intestine_min + (v_large_intestine_max - v_large_intestine_min) * u_vli

    # ==================================================================
    # 2. Individual E. coli population parameters (Table 2B)
    # ==================================================================
    u_nmax_raw    <- phi(etanmax)
    u_finit_bact  <- phi(etafinit_bact)
    u_pin_res     <- phi(etapin_res)
    u_pin_int     <- phi(etapin_int)
    u_start_res   <- phi(etastart_res)
    u_start_int   <- phi(etastart_int)
    u_kgrow       <- phi(etakgrow)
    u_kplasmid_si <- phi(etakplasmid_si)
    u_kplasmid_sr <- phi(etakplasmid_sr)
    u_kplasmid_ir <- phi(etakplasmid_ir)
    u_kin_bact    <- phi(etakin_bact)
    u_kout_bact   <- phi(etakout_bact)
    u_fitcost     <- phi(etafitcost)

    p_nmax_lo   <- 1 - exp(-((nmax_log10_min + nmax_shift) / nmax_scale)^nmax_shape)
    p_nmax_hi   <- 1 - exp(-((nmax_log10_max + nmax_shift) / nmax_scale)^nmax_shape)
    u_nmax      <- p_nmax_lo + (p_nmax_hi - p_nmax_lo) * u_nmax_raw
    nmax_log10  <- nmax_scale * (-log(1 - u_nmax))^(1 / nmax_shape) - nmax_shift
    nmax        <- 10^nmax_log10
    finit_bact  <- finit_bact_min + (finit_bact_max - finit_bact_min) * u_finit_bact
    pop0        <- nmax * finit_bact

    pin_res     <- pin_res_min + (pin_res_max - pin_res_min) * u_pin_res
    pin_int     <- pin_int_min + (pin_int_max - pin_int_min) * u_pin_int
    pin_susc    <- 1 - pin_res - pin_int

    start_res   <- pin_res_min + (pin_res_max - pin_res_min) * u_start_res
    start_int   <- pin_int_min + (pin_int_max - pin_int_min) * u_start_int
    start_susc  <- 1 - start_res - start_int

    kgrow       <- kgrow_min + (kgrow_max - kgrow_min) * u_kgrow
    kplasmid_si <- 10^(kplasmid_scale * gammapInv(kplasmid_shape, u_kplasmid_si) - kplasmid_shift)
    kplasmid_sr <- 10^(kplasmid_scale * gammapInv(kplasmid_shape, u_kplasmid_sr) - kplasmid_shift)
    kplasmid_ir <- 10^(kplasmid_scale * gammapInv(kplasmid_shape, u_kplasmid_ir) - kplasmid_shift)
    kin_bact    <- kin_bact_min + (kin_bact_max - kin_bact_min) * u_kin_bact
    kout_bact   <- kout_bact_min + (kout_bact_max - kout_bact_min) * u_kout_bact
    fitcost     <- fitcost_min + (fitcost_max - fitcost_min) * u_fitcost

    # ==================================================================
    # 3. Individual PD parameters (Table 1B Eq. 16 & Table 2B)
    # ==================================================================
    u_hill_susc <- phi(etahill_susc)
    u_hill_int  <- phi(etahill_int)
    u_hill_res  <- phi(etahill_res)
    u_mic_susc  <- phi(etamic_susc)
    u_mic_int   <- phi(etamic_int)
    u_mic_res   <- phi(etamic_res)

    hill_susc <- hill_susc_min + (hill_susc_max - hill_susc_min) * u_hill_susc
    hill_int  <- hill_int_min + (hill_int_max - hill_int_min) * u_hill_int
    hill_res  <- hill_res_min + (hill_res_max - hill_res_min) * u_hill_res

    mic_susc  <- max(mic_susc_min + (mic_susc_max - mic_susc_min) * u_mic_susc, 1e-9)
    mic_int   <- mic_int_min + (mic_int_max - mic_int_min) * u_mic_int
    mic_res   <- mic_res_min + (mic_res_max - mic_res_min) * u_mic_res

    ec50_susc <- 2^(ec50_int + ec50_slope * log(mic_susc) / log(2))
    ec50_int  <- 2^(ec50_int + ec50_slope * log(mic_int) / log(2))
    ec50_res  <- 2^(ec50_int + ec50_slope * log(mic_res) / log(2))

    # ==================================================================
    # 4. PK ODE system (Table 1A Eqs. 5-10; MATLAB lines 585-701)
    #    Dosing enters `stomach` via event table (12-h daytime infusions).
    # ==================================================================
    r_bile  <- kel * fbile * central
    r_urine <- kel * f_urine * central

    d/dt(stomach)           <- -kst * stomach - kdeg * stomach
    d/dt(duodenum)          <-  kst * stomach + r_bile - ka * duodenum - kt_duodenum * duodenum - kdeg * duodenum
    d/dt(a_small_intestine) <-  kt_duodenum * duodenum - kt_ileocolic * a_small_intestine - kdeg * a_small_intestine
    d/dt(central)           <-  ka * duodenum - r_bile - r_urine - k12 * central + k21 * peripheral1 - kdeg * central
    d/dt(peripheral1)       <-  k12 * central - k21 * peripheral1 - kdeg * peripheral1
    d/dt(a_large_intestine) <-  kt_ileocolic * a_small_intestine - kfec * a_large_intestine - kdeg * a_large_intestine

    # ==================================================================
    # 5. PK concentrations (Table 1A Eqs. 8b, 10b; MATLAB lines 706, 845-847)
    # ==================================================================
    Cc       <- central / vc
    C_li     <- max((a_large_intestine / vli) * (1 - fads_li), 0)
    C_manure <- max(((kfec * a_large_intestine + r_urine) / ((0.001667 + 0.00075) * WT)) * (1 - fads_li), 0)

    # ==================================================================
    # 6. Pharmacodynamic growth-rate multipliers (Table 1B Eq. 15)
    # ==================================================================
    eff_susc <- e0 - (emax * C_li^hill_susc) / (ec50_susc^hill_susc + C_li^hill_susc)
    eff_int  <- e0 - (emax * C_li^hill_int)  / (ec50_int^hill_int   + C_li^hill_int)
    eff_res  <- e0 - (emax * C_li^hill_res)  / (ec50_res^hill_res   + C_li^hill_res)

    # ==================================================================
    # 7. E. coli population dynamics ODEs (Table 1B Eqs. 11-14, 17;
    #    Corrigendum 2018 confirms denominator N = Ns + Ni + Nr in Eq. 14)
    # ==================================================================
    n_total <- bact_susceptible + bact_intermediate + bact_resistant
    n_safe  <- max(n_total, 1e-12)

    pt_si <- kplasmid_si * bact_susceptible * bact_intermediate / n_safe
    pt_sr <- kplasmid_sr * bact_susceptible * bact_resistant / n_safe
    pt_ir <- kplasmid_ir * bact_intermediate * bact_resistant / n_safe

    growth_susc <- kgrow * (1 - n_total / nmax) * eff_susc * bact_susceptible
    growth_int  <- kgrow * (1 - fitcost) * (1 - n_total / nmax) * eff_int * bact_intermediate
    growth_res  <- kgrow * (1 - fitcost) * (1 - n_total / nmax) * eff_res * bact_resistant

    in_susc  <- pin_susc * kin_bact * n_total
    in_int   <- pin_int  * kin_bact * n_total
    in_res   <- pin_res  * kin_bact * n_total

    out_susc <- kout_bact * bact_susceptible
    out_int  <- kout_bact * bact_intermediate
    out_res  <- kout_bact * bact_resistant

    d/dt(bact_susceptible)  <- growth_susc + in_susc - out_susc - pt_sr - pt_si
    d/dt(bact_intermediate) <- growth_int  + in_int  - out_int  + pt_si - pt_ir
    d/dt(bact_resistant)    <- growth_res  + in_res  - out_res  + pt_sr + pt_ir

    bact_susceptible(0)  <- start_susc * pop0
    bact_intermediate(0) <- start_int  * pop0
    bact_resistant(0)    <- start_res  * pop0

    # ==================================================================
    # 8. Derived bacterial proportion outputs and observation model
    # ==================================================================
    prop_resistant    <- bact_resistant    / n_safe
    prop_intermediate <- bact_intermediate / n_safe
    prop_susceptible  <- bact_susceptible  / n_safe

    Cc ~ prop(propSd)
  })
}
