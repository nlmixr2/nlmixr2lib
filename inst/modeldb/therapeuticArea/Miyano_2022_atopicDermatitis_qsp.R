Miyano_2022_atopicDermatitis_qsp <- function() {
  description <- paste0(
    "QSP + MBMA. Systems-level mathematical model of atopic dermatitis (AD) ",
    "pathogenesis with drug-effect modules for nine biologics (dupilumab, ",
    "lebrikizumab, tralokinumab, secukinumab, fezakinumab, nemolizumab, ",
    "tezepelumab, GBR 830, and recombinant IFN-gamma). Fourteen ODEs describe ",
    "skin barrier integrity, infiltrated pathogens, four helper T-cell subsets ",
    "(Th1, Th2, Th17, Th22), seven cytokines (IL-4, IL-13, IL-17A, IL-22, ",
    "IL-31, IFN-gamma, TSLP), and OX40L; the EASI efficacy endpoint is an ",
    "algebraic function of skin barrier and pathogens. 51 log-normally ",
    "distributed patient-specific parameters define virtual-patient ",
    "heterogeneity; model-based meta-analysis across 9 drug trials tuned the ",
    "51 mu and 51 sigma distribution parameters. Drug effects enter as ",
    "multiplicative inhibition of the effective cytokine concentration ",
    "(r_inhibit = 0.99 for antibodies, or 0.99 x e_a2 = 0.436 for tralokinumab) ",
    "or as an additive rIFNg concentration (c_rifng = 210). Time in weeks."
  )
  reference <- paste(
    "Miyano T, Irvine AD, Tanaka RJ.",
    "A mathematical model to identify optimal combinations of drug targets",
    "for dupilumab poor responders in atopic dermatitis.",
    "Allergy. 2022;77(2):582-594.",
    "doi:10.1111/all.14870.",
    "PMID: 33894014.",
    "Model equations and parameter values (mu.csv, sigma.csv) reproduced",
    "from the authors' MIT-licensed reference implementation at",
    "https://github.com/Tanaka-Group/AD_QSP_model (cited in paper Section 4.6)."
  )
  vignette <- "Miyano_2022_atopicDermatitis_qsp"

  # 14 ODE states, all paper-mechanistic (no canonical PK compartment role).
  # AD_QSP_model.py diff_eq() docstring lines 68-83.
  paper_specific_compartments <- c(
    "barrier",
    "pathogens",
    "th1",
    "th2",
    "th17",
    "th22",
    "il4",
    "il13",
    "il17",
    "il22",
    "il31",
    "ifng",
    "tslp",
    "ox40l"
  )
  paper_specific_parameters <- c(
    "lslope_il4_barrier_recovery_inhibition",
    "lslope_pathogens_barrier_degradation",
    "lksyn_th17_il17",
    "lksyn_th22_il22",
    "lksyn_th2_il31",
    "lksyn_tslp_ox40l",
    "lksyn_ox40l",
    "lk_recovery_barrier_placebo",
    "lk_pathogen_th17_differentiation",
    "lk_pathogen_th22_differentiation",
    "lslope_ifng_th1_differentiation",
    "lk_pathogen_th2_differentiation",
    "lk_recovery_barrier",
    "lk_pathogen_th1_differentiation",
    "r_placebo",
    "r_il4",
    "r_il13",
    "r_il17",
    "r_il22",
    "r_il31",
    "r_tslp",
    "r_ox40l",
    "c_rifng",
    "e_a2"
  )

  units <- list(
    time = "week",
    dosing = "n/a (drug effects enter algebraically via inhibition fractions and additive rIFNg concentration; no explicit PK compartment)",
    concentration = "fold-change vs healthy skin (cytokines, OX40L); count fold-change (T cells); unitless [0,1] fraction (skin barrier); unitless fold-change (pathogens); 0-72 (EASI score)"
  )

  # No subject-level covariates. Drug-scenario configuration is exposed as
  # ini() parameters (r_placebo, r_il4, ... c_rifng, e_a2) that a user
  # overrides at rxSolve() time via params = c(...); virtual-patient
  # heterogeneity is captured entirely by the 51 etas on the mechanistic
  # rate constants.
  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. analyte/specimen proposed by a local model from the
  # model description; units derived from the units block. verified = FALSE
  # means NOT checked against the source paper.
  compartmentData <- list(
    barrier = list(
      analyte = "skin barrier integrity",
      units = NA_character_,
      specimen = "not applicable",
      verified = FALSE
    ),
    pathogens = list(
      analyte = "infiltrated pathogens",
      units = NA_character_,
      specimen = "not applicable",
      verified = FALSE
    ),
    th1 = list(analyte = "Th1 helper T-cells", units = NA_character_, specimen = "blood cell", verified = FALSE),
    th2 = list(analyte = "Th2 helper T-cells", units = NA_character_, specimen = "blood cell", verified = FALSE),
    th17 = list(analyte = "Th17 helper T-cells", units = NA_character_, specimen = "blood cell", verified = FALSE),
    th22 = list(analyte = "Th22 helper T-cells", units = NA_character_, specimen = "blood cell", verified = FALSE),
    il4 = list(analyte = "IL-4 cytokine", units = NA_character_, specimen = "serum", verified = FALSE),
    il13 = list(analyte = "IL-13 cytokine", units = NA_character_, specimen = "serum", verified = FALSE),
    il17 = list(analyte = "IL-17A cytokine", units = NA_character_, specimen = "serum", verified = FALSE),
    il22 = list(analyte = "IL-22 cytokine", units = NA_character_, specimen = "serum", verified = FALSE),
    il31 = list(analyte = "IL-31 cytokine", units = NA_character_, specimen = "serum", verified = FALSE),
    ifng = list(analyte = "IFN-gamma cytokine", units = NA_character_, specimen = "serum", verified = FALSE),
    tslp = list(analyte = "TSLP cytokine", units = NA_character_, specimen = "serum", verified = FALSE),
    ox40l = list(analyte = "OX40L cytokine", units = NA_character_, specimen = "serum", verified = FALSE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = "1000 virtual patients per simulation; MBMA pool 663 placebo + 848 drug-arm patients across 9 published trials (Miyano 2022 Table 1)",
    n_studies = 9L,
    age_range = "adults with moderate-to-severe atopic dermatitis (MBMA source trials, e.g. Simpson 2016 dupilumab Ph3 adults >=18 years)",
    weight_range = NA_character_,
    sex_female_pct = NA_real_,
    race_ethnicity = NA_character_,
    disease_state = "Moderate-to-severe atopic dermatitis (MBMA of biologics-treatment trials; virtual patients defined only by pathophysiologic parameter heterogeneity, not demographics)",
    dose_range = paste0(
      "Highest-dose arm per drug (Miyano 2022 Table 1): dupilumab 300 mg qw SC + TCS; ",
      "lebrikizumab 250 mg q2w SC + TCS; tralokinumab 300 mg q2w SC + TCS; ",
      "secukinumab 300 mg qw x4 then 300 mg q4w; fezakinumab 600 mg d0 then 300 mg q2w IV; ",
      "nemolizumab 60 mg q4w SC; tezepelumab 280 mg q2w SC + TCS; ",
      "GBR 830 10 mg/kg q4w IV; rIFNg 50 ug/m^2 qd SC + TCS."
    ),
    regions = "multi-national (source-trial dependent)",
    notes = paste0(
      "Model-based meta-analysis pools 9 randomised placebo-controlled trials ",
      "of investigational biologics for AD (Miyano 2022 Table 1). The QSP layer ",
      "describes system-level AD pathogenesis independently of demographics; ",
      "the MBMA layer tunes 51 log-normal parameter distributions to reproduce ",
      "the mean EASI score and EASI-75 responder rate at 24 weeks for each drug. ",
      "The model reproduces reported baseline levels of biological factors ",
      "(Miyano 2022 Figure 3A) as steady-state solutions and reproduces the ",
      "mean EASI trajectories and EASI-75 rates for the 9 drugs ",
      "(Miyano 2022 Figure 3B/3C, RMSE 2.1 for mean EASI and 7.4% for EASI-75)."
    )
  )

  # ------------------------------------------------------------------------
  # PARAMETER PROVENANCE
  # ------------------------------------------------------------------------
  # All 51 mu values (log-scale means) come from Tanaka-Group/AD_QSP_model
  # mu.csv (indices 0..50 in row order). All 51 sigma values (log-scale
  # standard deviations) come from sigma.csv (same indexing). Parameter
  # name -> index -> mu -> sigma mapping is preserved in the trailing
  # in-file comments so a downstream reader can source-trace every value
  # in one line.
  #
  # The 11 elimination-rate parameters (d1 skin barrier, d8 pathogens,
  # d9 Th cells, d10 IL-4, d11 IL-13, d12 IL-17A, d13 IL-22, d14 IL-31,
  # d15 IFN-gamma, d16 TSLP, d17 OX40L) were determined from published in
  # vivo (serum) human half-lives (Miyano 2022 Methods section 2.4, Table
  # S5). The values here were taken from the authors' companion mu.csv and
  # have since been checked against Table S5 itself (supplement obtained
  # 2026-08-24): all 11 agree to 4 significant figures.
  #
  # The 40 remaining parameters were tuned to reproduce mean and CV of
  # baseline biological factor levels (Table S2) plus mean EASI and EASI-75
  # of each drug (Miyano 2022 Figure 1). See paper Methods section 2.4.
  #
  # ini() encodes the 51 parameters as l<name> log-scale THETAs at mu, with
  # eta<lname> ~ sigma^2 log-normal IIV. Drug-scenario overrides are exposed
  # as separate ini() parameters at neutral defaults (see block after the
  # structural parameters).
  ini({
    # === Skin barrier integrity (dc0/dt) -- Eq. from AD_QSP_model.py L155 ===
    lk_recovery_barrier <- 0.537   ; label("Log recovery rate of skin barrier via skin turnover (1/week)")               # mu.csv row 1
    lslope_il22_barrier_recovery <- -1.5    ; label("Log strength of IL-22 promotion of skin barrier recovery (unitless)")        # mu.csv row 2
    lk_recovery_barrier_placebo <- 2.95    ; label("Log placebo/trial-participation skin-barrier recovery rate (1/week)")        # mu.csv row 3
    lslope_il4_barrier_recovery_inhibition <- -8.69   ; label("Log strength of IL-4 inhibition of skin barrier recovery; log 1/cytokine (unitless)")     # mu.csv row 4
    lslope_il13_barrier_recovery_inhibition <- -3.54   ; label("Log strength of IL-13 inhibition of skin barrier recovery; log 1/cytokine (unitless)")    # mu.csv row 5
    lslope_il17_barrier_recovery_inhibition <- -3.92   ; label("Log strength of IL-17A inhibition of skin barrier recovery; log 1/cytokine (unitless)")   # mu.csv row 6
    lslope_il22_barrier_recovery_inhibition <- -0.595  ; label("Log strength of IL-22 inhibition of skin barrier recovery; log 1/cytokine (unitless)")    # mu.csv row 7
    lslope_il31_barrier_recovery_inhibition <- -2.09   ; label("Log strength of IL-31 inhibition of skin barrier recovery; log 1/cytokine (unitless)")    # mu.csv row 8
    lkdeg_barrier <- -1.599  ; label("Log skin barrier self-degradation rate; elimination-rate parameter (1/week)")   # mu.csv row 9 (Table S5)
    lslope_il31_barrier_degradation <- -2.64   ; label("Log strength of IL-31 promotion of skin barrier degradation; log 1/cytokine/week (1/week)")  # mu.csv row 10
    lslope_pathogens_barrier_degradation <- 1.25    ; label("Log strength of infiltrated pathogens on skin barrier degradation; log 1/pathogen (unitless)") # mu.csv row 11

    # === Infiltrated pathogens (dc1/dt) -- Eq. from AD_QSP_model.py L158 ===
    lslope_barrier_pathogens_infiltration_inhibition <- 0.395   ; label("Log strength of skin barrier repression of pathogen infiltration; log 1/barrier (unitless)")   # mu.csv row 12
    lslope_pathogens_pathogens_loss <- -1      ; label("Log strength of pathogen self-repression of pathogen loss; log 1/pathogen (unitless)")         # mu.csv row 13
    lslope_il17_pathogens_loss <- -5.1    ; label("Log strength of IL-17A promotion of pathogen loss; log 1/cytokine (unitless)")                 # mu.csv row 14
    lslope_il22_pathogens_loss <- -5.01   ; label("Log strength of IL-22 promotion of pathogen loss; log 1/cytokine (unitless)")                  # mu.csv row 15
    lslope_ifng_pathogens_loss <- -8.7    ; label("Log strength of IFN-gamma promotion of pathogen loss; log 1/cytokine (unitless)")              # mu.csv row 16
    lslope_il4_pathogens_loss_inhibition <- -7.99   ; label("Log strength of IL-4 inhibition of pathogen loss; log 1/cytokine (unitless)")                  # mu.csv row 17
    lslope_il13_pathogens_loss_inhibition <- -3.5    ; label("Log strength of IL-13 inhibition of pathogen loss; log 1/cytokine (unitless)")                 # mu.csv row 18
    lkdeg_pathogens <- -1.599  ; label("Log pathogen self-loss rate = pathogen production rate k4; elim-rate (1/week)")  # mu.csv row 19 (Table S5)

    # === Th cell subsets (dc2..dc5/dt) -- Eq. from AD_QSP_model.py L161-164 ===
    lk_pathogen_th1_differentiation  <- 2.95   ; label("Log rate constant for pathogen-driven Th1 differentiation; log 1/week/pathogen (1/week)")   # mu.csv row 20
    lslope_ifng_th1_differentiation  <- -3.32  ; label("Log strength of IFN-gamma promotion of Th1 differentiation; log 1/cytokine (unitless)")       # mu.csv row 21
    lkdeg_th  <- -0.5482; label("Log Th-cell elimination rate; shared across Th1/Th2/Th17/Th22 (1/week)")  # mu.csv row 22 (Table S5)
    lslope_ox40l_th_elimination_inhibition  <- -2.66  ; label("Log strength of OX40L inhibition of Th cell elimination; log 1/OX40L (unitless)")             # mu.csv row 23
    lk_pathogen_th2_differentiation  <- 3.89   ; label("Log rate constant for pathogen-driven Th2 differentiation; log 1/week/pathogen (1/week)")   # mu.csv row 24
    lslope_il4_th2_differentiation <- -5.82  ; label("Log strength of IL-4 promotion of Th2 differentiation; log 1/cytokine (1/week)")            # mu.csv row 25
    lk_pathogen_th17_differentiation  <- 2.6    ; label("Log rate constant for pathogen-driven Th17 differentiation; log 1/week/pathogen (1/week)")  # mu.csv row 26
    lk_pathogen_th22_differentiation  <- 4.83   ; label("Log rate constant for pathogen-driven Th22 differentiation; log 1/week/pathogen (1/week)")  # mu.csv row 27

    # === Cytokines (dc6..dc13/dt) -- Eq. from AD_QSP_model.py L167-174 ===
    # IL-4 (from Th2)
    lksyn_th2_il4 <- 5.5    ; label("Log Th2-driven IL-4 production rate; log 1/week/Th2 (1/week)")                    # mu.csv row 28
    lksyn_il4 <- 9.25   ; label("Log constitutive IL-4 production rate; log fold-change/week (1/week)")            # mu.csv row 29
    lkdeg_il4 <- 5.908  ; label("Log IL-4 elimination rate; elim-rate parameter (1/week)")             # mu.csv row 30 (Table S5)

    # IL-13 (from Th2)
    lksyn_th2_il13 <- 6.65   ; label("Log Th2-driven IL-13 production rate; log 1/week/Th2 (1/week)")                   # mu.csv row 31
    lksyn_il13 <- 8.84   ; label("Log constitutive IL-13 production rate; log fold-change/week (1/week)")           # mu.csv row 32
    lkdeg_il13 <- 5.908  ; label("Log IL-13 elimination rate; elim-rate parameter (1/week)")            # mu.csv row 33 (Table S5)

    # IL-17A (from Th17)
    lksyn_th17_il17 <- 4.01   ; label("Log Th17-driven IL-17A production rate; log 1/week/Th17 (1/week)")                # mu.csv row 34
    lksyn_il17 <- 2.64   ; label("Log constitutive IL-17A production rate; log fold-change/week (1/week)")          # mu.csv row 35
    lkdeg_il17 <- 3.332  ; label("Log IL-17A elimination rate; elim-rate parameter (1/week)")           # mu.csv row 36 (Table S5)

    # IL-22 (from Th22)
    lksyn_th22_il22 <- 1.19   ; label("Log Th22-driven IL-22 production rate; log 1/week/Th22 (1/week)")                 # mu.csv row 37
    lksyn_il22 <- 1.46   ; label("Log constitutive IL-22 production rate; log fold-change/week (1/week)")           # mu.csv row 38
    lkdeg_il22 <- 3.332  ; label("Log IL-22 elimination rate; elim-rate parameter (1/week)")            # mu.csv row 39 (Table S5)

    # IL-31 (from Th2)
    lksyn_th2_il31 <- 1.54   ; label("Log Th2-driven IL-31 production rate; log 1/week/Th2 (1/week)")                   # mu.csv row 40
    lksyn_il31 <- 1.99   ; label("Log constitutive IL-31 production rate; log fold-change/week (1/week)")           # mu.csv row 41
    lkdeg_il31 <- 3.332  ; label("Log IL-31 elimination rate; elim-rate parameter (1/week)")            # mu.csv row 42 (Table S5)

    # IFN-gamma (from Th1)
    lksyn_th1_ifng <- 0.459  ; label("Log Th1-driven IFN-gamma production rate; log 1/week/Th1 (1/week)")               # mu.csv row 43
    lksyn_ifng <- 2.62   ; label("Log constitutive IFN-gamma production rate; log fold-change/week (1/week)")       # mu.csv row 44
    lkdeg_ifng <- 2.681  ; label("Log IFN-gamma elimination rate; elim-rate parameter (1/week)")        # mu.csv row 45 (Table S5)

    # TSLP (from keratinocytes; driven by infiltrated pathogens)
    lksyn_pathogens_tslp <- 4      ; label("Log pathogen-driven TSLP production rate; log 1/week/pathogen (1/week)")          # mu.csv row 46
    lksyn_tslp <- 4.43   ; label("Log constitutive TSLP production rate; log fold-change/week (1/week)")            # mu.csv row 47
    lkdeg_tslp <- 3.332  ; label("Log TSLP elimination rate; elim-rate parameter (1/week)")             # mu.csv row 48 (Table S5)

    # OX40L (driven by effective TSLP)
    lksyn_tslp_ox40l <- 0.421  ; label("Log TSLP-driven OX40L production rate; log 1/week/TSLP (1/week)")                 # mu.csv row 49
    lksyn_ox40l <- 1.68   ; label("Log constitutive OX40L production rate; log fold-change/week (1/week)")           # mu.csv row 50
    lkdeg_ox40l <- 0.4824 ; label("Log OX40L elimination rate; elim-rate parameter (1/week)")            # mu.csv row 51 (Table S5)

    # ============================================================
    # Inter-patient variability (log-normal). One eta per parameter;
    # all diagonal (no reported off-diagonal covariance in the source).
    # variance = sigma^2, where sigma is the log-scale SD from sigma.csv.
    # ============================================================
    # Skin barrier terms
    etalk_recovery_barrier ~ 0.628849  ; # sigma.csv row 1  (0.793)
    etalslope_il22_barrier_recovery ~ 0.152100  ; # sigma.csv row 2  (0.39)
    etalk_recovery_barrier_placebo ~ 2.016400  ; # sigma.csv row 3  (1.42)
    etalslope_il4_barrier_recovery_inhibition ~ 0.330625  ; # sigma.csv row 4  (0.575)
    etalslope_il13_barrier_recovery_inhibition ~ 2.496400  ; # sigma.csv row 5  (1.58)
    etalslope_il17_barrier_recovery_inhibition ~ 0.121801  ; # sigma.csv row 6  (0.349)
    etalslope_il22_barrier_recovery_inhibition ~ 0.636804  ; # sigma.csv row 7  (0.798)
    etalslope_il31_barrier_recovery_inhibition ~ 0.815409  ; # sigma.csv row 8  (0.903)
    etalkdeg_barrier ~ 2.340900  ; # sigma.csv row 9  (1.53)
    etalslope_il31_barrier_degradation ~ 0.321489  ; # sigma.csv row 10 (0.567)
    etalslope_pathogens_barrier_degradation ~ 5.198400  ; # sigma.csv row 11 (2.28)
    # Pathogen terms
    etalslope_barrier_pathogens_infiltration_inhibition ~ 0.197136  ; # sigma.csv row 12 (0.444)
    etalslope_pathogens_pathogens_loss ~ 0.224676  ; # sigma.csv row 13 (0.474)
    etalslope_il17_pathogens_loss ~ 0.198025  ; # sigma.csv row 14 (0.445)
    etalslope_il22_pathogens_loss ~ 0.151321  ; # sigma.csv row 15 (0.389)
    etalslope_ifng_pathogens_loss ~ 0.384400  ; # sigma.csv row 16 (0.62)
    etalslope_il4_pathogens_loss_inhibition ~ 0.008464  ; # sigma.csv row 17 (0.092)
    etalslope_il13_pathogens_loss_inhibition ~ 0.002304  ; # sigma.csv row 18 (0.048)
    etalkdeg_pathogens ~ 0.001274  ; # sigma.csv row 19 (0.0357)
    # Th cells
    etalk_pathogen_th1_differentiation ~ 0.001436  ; # sigma.csv row 20 (0.0379)
    etalslope_ifng_th1_differentiation ~ 0.988036  ; # sigma.csv row 21 (0.994)
    etalkdeg_th ~ 0.007797  ; # sigma.csv row 22 (0.0883)
    etalslope_ox40l_th_elimination_inhibition ~ 0.090000  ; # sigma.csv row 23 (0.3)
    etalk_pathogen_th2_differentiation ~ 0.000009  ; # sigma.csv row 24 (0.00306)
    etalslope_il4_th2_differentiation ~ 0.004556 ; # sigma.csv row 25 (0.0675)
    etalk_pathogen_th17_differentiation ~ 0.004858  ; # sigma.csv row 26 (0.0697)
    etalk_pathogen_th22_differentiation ~ 0.225625  ; # sigma.csv row 27 (0.475)
    # Cytokines: IL-4
    etalksyn_th2_il4 ~ 0.026569 ; # sigma.csv row 28 (0.163)
    etalksyn_il4 ~ 0.256036 ; # sigma.csv row 29 (0.506)
    etalkdeg_il4 ~ 0.047961 ; # sigma.csv row 30 (0.219)
    # IL-13
    etalksyn_th2_il13 ~ 0.136900 ; # sigma.csv row 31 (0.37)
    etalksyn_il13 ~ 0.206116 ; # sigma.csv row 32 (0.454)
    etalkdeg_il13 ~ 0.012321 ; # sigma.csv row 33 (0.111)
    # IL-17
    etalksyn_th17_il17 ~ 0.071824 ; # sigma.csv row 34 (0.268)
    etalksyn_il17 ~ 0.722500 ; # sigma.csv row 35 (0.85)
    etalkdeg_il17 ~ 0.326041 ; # sigma.csv row 36 (0.571)
    # IL-22
    etalksyn_th22_il22 ~ 0.042436 ; # sigma.csv row 37 (0.206)
    etalksyn_il22 ~ 0.000767 ; # sigma.csv row 38 (0.0277)
    etalkdeg_il22 ~ 0.314721 ; # sigma.csv row 39 (0.561)
    # IL-31
    etalksyn_th2_il31 ~ 0.034969 ; # sigma.csv row 40 (0.187)
    etalksyn_il31 ~ 0.331776 ; # sigma.csv row 41 (0.576)
    etalkdeg_il31 ~ 0.010000 ; # sigma.csv row 42 (0.1)
    # IFN-gamma
    etalksyn_th1_ifng ~ 1.000000 ; # sigma.csv row 43 (1)
    etalksyn_ifng ~ 0.124609 ; # sigma.csv row 44 (0.353)
    etalkdeg_ifng ~ 0.021316 ; # sigma.csv row 45 (0.146)
    # TSLP
    etalksyn_pathogens_tslp ~ 0.272484 ; # sigma.csv row 46 (0.522)
    etalksyn_tslp ~ 0.421201 ; # sigma.csv row 47 (0.649)
    etalkdeg_tslp ~ 0.041616 ; # sigma.csv row 48 (0.204)
    # OX40L
    etalksyn_tslp_ox40l ~ 0.231361 ; # sigma.csv row 49 (0.481)
    etalksyn_ox40l ~ 0.608400 ; # sigma.csv row 50 (0.78)
    etalkdeg_ox40l ~ 0.055696 ; # sigma.csv row 51 (0.236)

    # ============================================================
    # Drug-scenario overrides (defaults reproduce steady-state / no drug).
    # Set at rxSolve() time via params = c(r_il13 = 0.99, ...) to simulate
    # a specific drug arm. All are dimensionless.
    # Source: AD_QSP_model.py simulate_one() drug_effect vector L201-237.
    # ============================================================
    r_placebo <- fixed(0)   ; label("Placebo / trial-participation flag; 0=steady-state simulation; 1=any trial arm activates k3 (unitless)")   # AD_QSP_model.py L91 (k3 = min(x[2], de[0]))
    r_il4     <- fixed(0)   ; label("IL-4 inhibition fraction by drug; 0=no inhibition; 0.99=full antibody inhibition (fraction)")             # paper Sec 2.3, r_inhibit
    r_il13    <- fixed(0)   ; label("IL-13 inhibition fraction by drug; 0=no inhibition; 0.99=full antibody inhibition (fraction)")            # paper Sec 2.3, r_inhibit
    r_il17    <- fixed(0)   ; label("IL-17A inhibition fraction by drug; 0=no inhibition; 0.99=full antibody inhibition (fraction)")           # paper Sec 2.3, r_inhibit
    r_il22    <- fixed(0)   ; label("IL-22 inhibition fraction by drug; 0=no inhibition; 0.99=full antibody inhibition (fraction)")            # paper Sec 2.3, r_inhibit
    r_il31    <- fixed(0)   ; label("IL-31 inhibition fraction by drug; 0=no inhibition; 0.99=full antibody inhibition (fraction)")            # paper Sec 2.3, r_inhibit
    r_tslp    <- fixed(0)   ; label("TSLP inhibition fraction by drug; 0=no inhibition; 0.99=full antibody inhibition (fraction)")             # paper Sec 2.3, r_inhibit
    r_ox40l   <- fixed(0)   ; label("OX40L inhibition fraction by drug; 0=no inhibition; 0.99=full antibody inhibition (fraction)")            # paper Sec 2.3, r_inhibit
    c_rifng   <- fixed(0)   ; label("Additive rIFNg concentration in skin; 0=no rIFNg; 210=rIFNg 50 ug/m^2 qd SC arm (unitless)")               # paper Sec 2.3 Eq, c_rIFNg
    e_a2      <- fixed(1)   ; label("Tralokinumab effective-inhibition factor multiplier; 1.0 for lebrikizumab/dupilumab; 0.4396 for tralokinumab (unitless)")   # paper Sec 4.2 (e_a2 = 0.44); AD_QSP_model.py L140
  })

  model({
    # ==== Individual-patient parameter draws (exp(l<name> + eta<lname>)) ====
    k_recovery_barrier <- exp(lk_recovery_barrier + etalk_recovery_barrier)
    slope_il22_barrier_recovery <- exp(lslope_il22_barrier_recovery + etalslope_il22_barrier_recovery)
    k_recovery_barrier_placebo_unswitched <- exp(lk_recovery_barrier_placebo + etalk_recovery_barrier_placebo)
    slope_il4_barrier_recovery_inhibition <- exp(lslope_il4_barrier_recovery_inhibition + etalslope_il4_barrier_recovery_inhibition)
    slope_il13_barrier_recovery_inhibition <- exp(lslope_il13_barrier_recovery_inhibition + etalslope_il13_barrier_recovery_inhibition)
    slope_il17_barrier_recovery_inhibition <- exp(lslope_il17_barrier_recovery_inhibition + etalslope_il17_barrier_recovery_inhibition)
    slope_il22_barrier_recovery_inhibition <- exp(lslope_il22_barrier_recovery_inhibition + etalslope_il22_barrier_recovery_inhibition)
    slope_il31_barrier_recovery_inhibition <- exp(lslope_il31_barrier_recovery_inhibition + etalslope_il31_barrier_recovery_inhibition)
    kdeg_barrier <- exp(lkdeg_barrier + etalkdeg_barrier)
    slope_il31_barrier_degradation <- exp(lslope_il31_barrier_degradation + etalslope_il31_barrier_degradation)
    slope_pathogens_barrier_degradation <- exp(lslope_pathogens_barrier_degradation + etalslope_pathogens_barrier_degradation)
    slope_barrier_pathogens_infiltration_inhibition <- exp(lslope_barrier_pathogens_infiltration_inhibition + etalslope_barrier_pathogens_infiltration_inhibition)
    slope_pathogens_pathogens_loss <- exp(lslope_pathogens_pathogens_loss + etalslope_pathogens_pathogens_loss)
    slope_il17_pathogens_loss <- exp(lslope_il17_pathogens_loss + etalslope_il17_pathogens_loss)
    slope_il22_pathogens_loss <- exp(lslope_il22_pathogens_loss + etalslope_il22_pathogens_loss)
    slope_ifng_pathogens_loss <- exp(lslope_ifng_pathogens_loss + etalslope_ifng_pathogens_loss)
    slope_il4_pathogens_loss_inhibition <- exp(lslope_il4_pathogens_loss_inhibition + etalslope_il4_pathogens_loss_inhibition)
    slope_il13_pathogens_loss_inhibition <- exp(lslope_il13_pathogens_loss_inhibition + etalslope_il13_pathogens_loss_inhibition)
    kdeg_pathogens <- exp(lkdeg_pathogens + etalkdeg_pathogens)
    k_pathogen_th1_differentiation <- exp(lk_pathogen_th1_differentiation + etalk_pathogen_th1_differentiation)
    slope_ifng_th1_differentiation <- exp(lslope_ifng_th1_differentiation + etalslope_ifng_th1_differentiation)
    kdeg_th <- exp(lkdeg_th + etalkdeg_th)
    slope_ox40l_th_elimination_inhibition <- exp(lslope_ox40l_th_elimination_inhibition + etalslope_ox40l_th_elimination_inhibition)
    k_pathogen_th2_differentiation <- exp(lk_pathogen_th2_differentiation + etalk_pathogen_th2_differentiation)
    slope_il4_th2_differentiation <- exp(lslope_il4_th2_differentiation + etalslope_il4_th2_differentiation)
    k_pathogen_th17_differentiation <- exp(lk_pathogen_th17_differentiation + etalk_pathogen_th17_differentiation)
    k_pathogen_th22_differentiation <- exp(lk_pathogen_th22_differentiation + etalk_pathogen_th22_differentiation)
    ksyn_th2_il4 <- exp(lksyn_th2_il4 + etalksyn_th2_il4)
    ksyn_il4 <- exp(lksyn_il4 + etalksyn_il4)
    kdeg_il4 <- exp(lkdeg_il4 + etalkdeg_il4)
    ksyn_th2_il13 <- exp(lksyn_th2_il13 + etalksyn_th2_il13)
    ksyn_il13 <- exp(lksyn_il13 + etalksyn_il13)
    kdeg_il13 <- exp(lkdeg_il13 + etalkdeg_il13)
    ksyn_th17_il17 <- exp(lksyn_th17_il17 + etalksyn_th17_il17)
    ksyn_il17 <- exp(lksyn_il17 + etalksyn_il17)
    kdeg_il17 <- exp(lkdeg_il17 + etalkdeg_il17)
    ksyn_th22_il22 <- exp(lksyn_th22_il22 + etalksyn_th22_il22)
    ksyn_il22 <- exp(lksyn_il22 + etalksyn_il22)
    kdeg_il22 <- exp(lkdeg_il22 + etalkdeg_il22)
    ksyn_th2_il31 <- exp(lksyn_th2_il31 + etalksyn_th2_il31)
    ksyn_il31 <- exp(lksyn_il31 + etalksyn_il31)
    kdeg_il31 <- exp(lkdeg_il31 + etalkdeg_il31)
    ksyn_th1_ifng <- exp(lksyn_th1_ifng + etalksyn_th1_ifng)
    ksyn_ifng <- exp(lksyn_ifng + etalksyn_ifng)
    kdeg_ifng <- exp(lkdeg_ifng + etalkdeg_ifng)
    ksyn_pathogens_tslp <- exp(lksyn_pathogens_tslp + etalksyn_pathogens_tslp)
    ksyn_tslp <- exp(lksyn_tslp + etalksyn_tslp)
    kdeg_tslp <- exp(lkdeg_tslp + etalkdeg_tslp)
    ksyn_tslp_ox40l <- exp(lksyn_tslp_ox40l + etalksyn_tslp_ox40l)
    ksyn_ox40l <- exp(lksyn_ox40l + etalksyn_ox40l)
    kdeg_ox40l <- exp(lkdeg_ox40l + etalkdeg_ox40l)

    # k4 = d8 by design (pathogen production rate is set equal to the
    # pathogen self-loss constant). AD_QSP_model.py L141: `k4 = d8`.
    ksyn_pathogens <- kdeg_pathogens

    # Placebo / trial-participation activation of the skin-barrier k3 term.
    # AD_QSP_model.py L91: k3 = min(x[2], de[0]); with de[0] in {0, 1e20}
    # this collapses to k3 = 0 (steady-state simulation) or k3 = x[2]
    # (any trial arm -- placebo, dupilumab, ...). Encoded here as a
    # multiplicative 0/1 switch driven by r_placebo.
    k_recovery_barrier_placebo <- k_recovery_barrier_placebo_unswitched * r_placebo

    # === Drug-modified effective cytokine concentrations ===
    # Antibody drugs: c_effective = c_actual * (1 - r_inhibit).
    # rIFNg drug:     c_effective = c_actual + c_rifng (additive skin conc.).
    # Tralokinumab:   r_il13 is applied as r_il13 * e_a2 (e_a2 = 0.4396,
    # other IL-13 antibodies use e_a2 = 1). AD_QSP_model.py L140,144-151.
    IL4_eff  <- (1 - r_il4)             * il4
    IL13_eff <- (1 - r_il13 * e_a2)     * il13
    IL17_eff <- (1 - r_il17)            * il17
    IL22_eff <- (1 - r_il22)            * il22
    IL31_eff <- (1 - r_il31)            * il31
    TSLP_eff <- (1 - r_tslp)            * tslp
    OX40_eff <- (1 - r_ox40l)           * ox40l
    IFNg_eff <- ifng + c_rifng

    # =========================================================
    # 14 ODEs -- AD_QSP_model.py L155-174
    # =========================================================

    # Skin barrier integrity (0 <= barrier <= 1 at steady state):
    # dbarrier/dt = (1 - barrier) * (k1 + k2*IL22_eff + k3)
    #             / [(1 + b1*IL4)(1 + b2*IL13)(1 + b3*IL17)(1 + b4*IL22)(1 + b5*IL31)]
    #             - barrier * (d1*(1 + d3*pathogens) + d2*IL31)
    d/dt(barrier) <-
      (1 - barrier) * (k_recovery_barrier + slope_il22_barrier_recovery * IL22_eff + k_recovery_barrier_placebo) /
        ((1 + slope_il4_barrier_recovery_inhibition * IL4_eff) * (1 + slope_il13_barrier_recovery_inhibition * IL13_eff) * (1 + slope_il17_barrier_recovery_inhibition * IL17_eff) *
         (1 + slope_il22_barrier_recovery_inhibition * IL22_eff) * (1 + slope_il31_barrier_recovery_inhibition * IL31_eff)) -
      barrier * (kdeg_barrier * (1 + slope_pathogens_barrier_degradation * pathogens) + slope_il31_barrier_degradation * IL31_eff)

    # Infiltrated pathogens:
    # dpathogens/dt = k4 / (1 + b6*barrier)
    #               - pathogens * [((1+d4*pathogens)(1+d5*IL17)(1+d6*IL22)(1+d7*IFNg))
    #                              / ((1+b7*IL4)(1+b8*IL13))
    #                              + d8]
    d/dt(pathogens) <-
      ksyn_pathogens / (1 + slope_barrier_pathogens_infiltration_inhibition * barrier) -
      pathogens *
        (((1 + slope_pathogens_pathogens_loss * pathogens) * (1 + slope_il17_pathogens_loss * IL17_eff) * (1 + slope_il22_pathogens_loss * IL22_eff) *
          (1 + slope_ifng_pathogens_loss * IFNg_eff)) /
         ((1 + slope_il4_pathogens_loss_inhibition * IL4_eff) * (1 + slope_il13_pathogens_loss_inhibition * IL13_eff)) + kdeg_pathogens)

    # Th cells: shared denominator (4 + k9*IFNg + k10*IL4) captures competitive
    # T-cell differentiation from a common naive-cell pool; d9 is shared
    # elimination modulated by OX40L (b9).
    d/dt(th1)  <- k_pathogen_th1_differentiation * pathogens * (1 + slope_ifng_th1_differentiation * IFNg_eff) /
                  (4 + slope_ifng_th1_differentiation * IFNg_eff + slope_il4_th2_differentiation * IL4_eff) -
                  kdeg_th * th1 / (1 + slope_ox40l_th_elimination_inhibition * OX40_eff)
    d/dt(th2)  <- k_pathogen_th2_differentiation * pathogens * (1 + slope_il4_th2_differentiation * IL4_eff) /
                  (4 + slope_ifng_th1_differentiation * IFNg_eff + slope_il4_th2_differentiation * IL4_eff) -
                  kdeg_th * th2 / (1 + slope_ox40l_th_elimination_inhibition * OX40_eff)
    d/dt(th17) <- k_pathogen_th17_differentiation * pathogens /
                  (4 + slope_ifng_th1_differentiation * IFNg_eff + slope_il4_th2_differentiation * IL4_eff) -
                  kdeg_th * th17 / (1 + slope_ox40l_th_elimination_inhibition * OX40_eff)
    d/dt(th22) <- k_pathogen_th22_differentiation * pathogens /
                  (4 + slope_ifng_th1_differentiation * IFNg_eff + slope_il4_th2_differentiation * IL4_eff) -
                  kdeg_th * th22 / (1 + slope_ox40l_th_elimination_inhibition * OX40_eff)

    # Cytokines -- first-order production from Th sources + constitutive
    # production - first-order elimination. Note that dc/dt uses the raw
    # ODE-state cytokine level (not the drug-modified effective level);
    # drug inhibition acts algebraically at the "cytokine sees receptor"
    # step above, not on cytokine synthesis or clearance.
    d/dt(il4)   <- ksyn_th2_il4 * th2 + ksyn_il4 - kdeg_il4 * il4
    d/dt(il13)  <- ksyn_th2_il13 * th2 + ksyn_il13 - kdeg_il13 * il13
    d/dt(il17)  <- ksyn_th17_il17 * th17 + ksyn_il17 - kdeg_il17 * il17
    d/dt(il22)  <- ksyn_th22_il22 * th22 + ksyn_il22 - kdeg_il22 * il22
    d/dt(il31)  <- ksyn_th2_il31 * th2 + ksyn_il31 - kdeg_il31 * il31
    d/dt(ifng)  <- ksyn_th1_ifng * th1 + ksyn_ifng - kdeg_ifng * ifng
    d/dt(tslp)  <- ksyn_pathogens_tslp * pathogens + ksyn_tslp - kdeg_tslp * tslp
    d/dt(ox40l) <- ksyn_tslp_ox40l * TSLP_eff + ksyn_ox40l - kdeg_ox40l * ox40l

    # === Initial conditions (paper seed values; AD_QSP_model.py L183-198). ===
    # These are the Table-S2-informed baseline biological-factor levels used
    # to seed the 1000-week steady-state run. They are NOT the model's fitted
    # steady state -- users simulating a drug arm should first equilibrate for
    # >= ~1000 weeks and then apply drug. See vignette Steady-state check.
    barrier(0)   <- 0.5931
    pathogens(0) <- 0.4069
    th1(0)   <- 3.1
    th2(0)   <- 8.7
    th17(0)  <- 2.0
    th22(0)  <- 21.0
    il4(0)   <- 38.0
    il13(0)  <- 40.5
    il17(0)  <- 5.4
    il22(0)  <- 3.0
    il31(0)  <- 2.0
    ifng(0)  <- 1.5
    tslp(0)  <- 4.4
    ox40l(0) <- 9.7

    # === EASI algebraic observation ===
    # EASI = 72 * (2*pathogens + 2*(1 - barrier)) / 4
    #      = 36 * (pathogens + 1 - barrier)
    # AD_QSP_model.py EASI() L61-65. Ranges 0-72 (72 = max EASI).
    EASI <- 36 * (pathogens + 1 - barrier)
  })
}
