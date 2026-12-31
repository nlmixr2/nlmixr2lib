Hutchinson_2016_bevacizumab_vanucizumab_mouse <- function() {
  description <- "Preclinical (mouse, KPL-4 breast-cancer xenograft in female SCID beige mice). Semi-mechanistic vascular tumour-growth model of the antiangiogenic antibodies bevacizumab (anti-VEGF) and vanucizumab (bispecific anti-VEGF / anti-angiopoietin-2) with a transient window of enhanced tumour growth attributed to vessel normalisation (Hutchinson 2016). Logistic tumour growth (state tumor_vol) towards a dynamic vessel-dependent carrying capacity (state carrying_capacity) that grows as alpha_V * T^(2/3) * V^(1/3) (modified Hahnfeldt law) and, on treatment, regresses at a drug-specific first-order vessel kill rate; during the normalisation window tnorm_start < t < tnorm_end the carrying capacity seen by the tumour is multiplied by nmax. No pharmacokinetics: drug exposure is assumed maximal from the start of weekly 10 mg/kg i.v. dosing, so the DOSE_BEVACIZUMAB_MGKG / DOSE_VANUCIZUMAB_MGKG covariates act only as on/off switches (any positive value = on treatment). Time is days after tumour-cell inoculation; both states are held at their initial values (tumour volume = TUM_VOL covariate, carrying capacity = ratio_cap0 * TUM_VOL) until tinit = day 38, the first tumour measurement and start of treatment, so an event table may start at time 0 or at day 38."
  reference <- paste(
    "Hutchinson LG, Mueller HJ, Gaffney EA, Maini PK, Wagg J, Phipps A,",
    "Boetsch C, Byrne HM, Ribba B. Modeling longitudinal preclinical tumor",
    "size data to identify transient dynamics in tumor response to",
    "antiangiogenic drugs. CPT Pharmacometrics Syst Pharmacol.",
    "2016;5(11):636-645. doi:10.1002/psp4.12142."
  )
  vignette <- "Hutchinson_2016_bevacizumab_vanucizumab_mouse"
  paper_specific_parameters <- c(
    "lk_aa_bevacizumab",
    "lk_aa_vanucizumab",
    "lratio_cap0",
    "ltnorm_end",
    "ltnorm_start",
    "tinit",
    "lfactor_capacity_normalization"
  )
  units <- list(
    time = "day (after tumour-cell inoculation)",
    dosing = "n/a (no dose records; treatment enters as the DOSE_BEVACIZUMAB_MGKG / DOSE_VANUCIZUMAB_MGKG on/off covariates, not via a PK ODE)",
    concentration = "mm^3 (caliper tumour volume, length * width^2 / 2; not a drug concentration)"
  )

  compartmentData <- list(
    tumor_vol = list(
      analyte = "KPL-4 xenograft tumour volume",
      units = "mm^3",
      specimen = "tumor",
      verified = TRUE
    ),
    carrying_capacity = list(
      analyte = "vessel-dependent tumour carrying capacity (maximum tumour volume the vasculature supports)",
      units = "mm^3",
      specimen = "tumor",
      verified = TRUE
    )
  )

  covariateData <- list(
    TUM_VOL = list(
      description = "Observed tumour volume at the first measurement (day 38 after inoculation, the start of treatment); initial condition of tumor_vol and, through ratio_cap0, of carrying_capacity.",
      units = "mm^3",
      type = "continuous",
      reference_category = NULL,
      notes = "Monolix regressor X in Supplementary Material (model code): T_0 = X and V_0 = K * X at t_0 = 38. Tumours had a mean size of 70 mm^3 at randomisation (Hutchinson 2016 Methods, Preclinical data). Volume = length * width^2 / 2 by caliper.",
      source_name = "X"
    ),
    DOSE_BEVACIZUMAB_MGKG = list(
      description = "Bevacizumab dose per administration of the animal's treatment group (mg/kg); used only as an on-treatment switch (value > 0 = on bevacizumab).",
      units = "mg/kg",
      type = "continuous",
      notes = paste(
        "The study gave 10 mg/kg i.v. once weekly for 5 weeks from day 38. The model carries no PK: the authors assume exposure is maximal from the onset of treatment (Hutchinson 2016 Methods, Tumors treated with antiangiogenic therapy), and their Monolix code enters each drug as a non-eliminated amount Bev with ddt_Bev = 0 that is 1 from the first dose. Any positive value therefore switches the full bevacizumab vessel kill rate and the normalisation window on; the magnitude is not an exposure-response. Doses other than 10 mg/kg are outside the data.",
        "Reference as the source reports it: 0 (not on bevacizumab: control or vanucizumab group, or before treatment start)."
      ),
      source_name = "treatment group (Monolix administration adm = 2 into Bev)"
    ),
    DOSE_VANUCIZUMAB_MGKG = list(
      description = "Vanucizumab dose per administration of the animal's treatment group (mg/kg); used only as an on-treatment switch (value > 0 = on vanucizumab).",
      units = "mg/kg",
      type = "continuous",
      notes = paste(
        "The study gave 10 mg/kg i.v. once weekly for 5 weeks from day 38. As for DOSE_BEVACIZUMAB_MGKG, the value acts only as a switch (Monolix amount Van with ddt_Van = 0); any positive value applies the full vanucizumab vessel kill rate and the normalisation window. The two drugs were never combined in the study.",
        "Reference as the source reports it: 0 (not on vanucizumab: control or bevacizumab group, or before treatment start)."
      ),
      source_name = "treatment group (Monolix administration adm = 4 into Van)"
    )
  )

  population <- list(
    species = "mouse (female SCID beige, KPL-4 human breast-cancer orthotopic xenograft)",
    n_subjects = 30L,
    n_studies = 1L,
    age_range = "8 weeks at tumour-cell injection",
    weight_range = "not reported",
    sex_female_pct = 100,
    race_ethnicity = NA,
    disease_state = "KPL-4 breast-cancer xenograft (3e6 cells into the right penultimate inguinal mammary fat pad); mean tumour volume 70 mm^3 at treatment start (day 38)",
    dose_range = "omalizumab (isotype control), bevacizumab or vanucizumab, 10 mg/kg i.v. once weekly for 5 weeks from day 38 after inoculation",
    regions = "preclinical (Roche, Penzberg); specific-pathogen-free housing",
    notes = "10 mice per group (control, bevacizumab, vanucizumab). Tumour volume measured by caliper twice weekly over the treatment period, 10 measurements per animal (days 38, 42, 45, 49, 52, 56, 59, 63, 67, 71), 300 observations in total (Hutchinson 2016 Methods and Figure 1)."
  )

  ini({
    # Final (transient-dynamics) model, Hutchinson 2016 Table 1 'Final model
    # population parameter' column. Every individual parameter is log-normal
    # (Methods, Untreated tumors), so typical values are log-transformed.
    lkgrow_tumor <- log(0.109); label("Maximal logistic tumour growth rate alpha_T (1/day)") # Table 1 alpha_T = 0.109 day^-1 (RSE 12%)
    lkgrow_carrying_capacity <- log(0.119); label("Growth rate of the vessel-dependent carrying capacity alpha_V (1/day)") # Table 1 alpha_V = 0.119 day^-1 (RSE 7%)
    lratio_cap0 <- log(1.14); label("Initial ratio of carrying capacity to tumour volume K = V0/T0 (unitless)") # Table 1 K = 1.14, 'Initial ratio of V/T' (RSE 15%)
    ltnorm_start <- log(53.4); label("Start time of the normalisation window tnorm1 (day)") # Table 1 tnorm1 = 53.4 days (RSE 4%)
    ltnorm_end <- log(59.2); label("End time of the normalisation window tnorm2 (day)") # Table 1 tnorm2 = 59.2 days (RSE 3%)
    lfactor_capacity_normalization <- log(6.7); label("Factor multiplying the carrying capacity during the normalisation window Nmax (unitless)") # Table 1 Nmax = 6.7 (RSE 27%)
    lk_aa_bevacizumab <- log(0.113); label("Vessel kill rate on bevacizumab delta_V(bev) (1/day)") # Table 1 delta_V (bev) = 0.113 day^-1 (RSE 11%)
    lk_aa_vanucizumab <- log(0.115); label("Vessel kill rate on vanucizumab delta_V(van) (1/day)") # Table 1 delta_V (van) = 0.115 day^-1 (RSE 12%)

    # Exponent beta of tumour volume in the carrying-capacity growth term,
    # fixed on a geometric (hypoxic-surface-area) argument; gamma = 1 - beta
    # is derived in model() so vessel growth is exponential at long times.
    pow_tumor_capacity <- fixed(2 / 3); label("Exponent beta of tumour volume in carrying-capacity growth (unitless)") # Methods, Untreated tumors: beta = 2/3 fixed, gamma = 1 - beta = 1/3

    # Time at which the initial conditions apply: the first tumour
    # measurement and start of treatment. Monolix integrates from t_0; rxode2
    # integrates from 0, so model() holds both states constant before tinit.
    tinit <- fixed(38); label("Time of the initial conditions, first tumour measurement (day)") # Supplementary model code 't_0 = 38'; Methods 'first measurement time (day 38)'

    # IIV: Table 1 footnote, 'The IIV given is the standard deviation omega
    # estimated using Monolix'; variances below are omega^2. No correlations
    # were estimated.
    etalkgrow_tumor ~ 0.178084 # Table 1 alpha_T omega = 0.422 (RSE 25%); 0.422^2
    etalkgrow_carrying_capacity ~ 0.031329 # Table 1 alpha_V omega = 0.177 (RSE 34%); 0.177^2
    etalratio_cap0 ~ 0.505521 # Table 1 K omega = 0.711 (RSE 15%); 0.711^2
    etaltnorm_start ~ fixed(0.01) # Table 1 tnorm1 omega = 0.1 FIX; 0.1^2
    etaltnorm_end ~ fixed(0.01) # Table 1 tnorm2 omega = 0.1 FIX; 0.1^2
    etalfactor_capacity_normalization ~ 0.3025 # Table 1 Nmax omega = 0.55 (RSE 41%); 0.55^2
    etalk_aa_bevacizumab ~ 0.043264 # Table 1 delta_V (bev) omega = 0.208 (RSE 47%); 0.208^2
    etalk_aa_vanucizumab ~ 0.085849 # Table 1 delta_V (van) omega = 0.293 (RSE 33%); 0.293^2

    # Proportional residual error, g = b * f (Methods, Modeling techniques).
    propSd <- 0.185; label("Proportional residual SD on tumour volume (fraction)") # Table 1 b = 18.5% (RSE 5%)
  })

  model({
    kgrow_tumor <- exp(lkgrow_tumor + etalkgrow_tumor)
    kgrow_carrying_capacity <- exp(lkgrow_carrying_capacity + etalkgrow_carrying_capacity)
    ratio_cap0 <- exp(lratio_cap0 + etalratio_cap0)
    tnorm_start <- exp(ltnorm_start + etaltnorm_start)
    tnorm_end <- exp(ltnorm_end + etaltnorm_end)
    factor_capacity_normalization <- exp(lfactor_capacity_normalization + etalfactor_capacity_normalization)
    k_aa_bevacizumab <- exp(lk_aa_bevacizumab + etalk_aa_bevacizumab)
    k_aa_vanucizumab <- exp(lk_aa_vanucizumab + etalk_aa_vanucizumab)

    # On-treatment switches: exposure is assumed maximal from the first dose,
    # so only whether the animal is on each drug matters.
    on_bevacizumab <- 0
    if (DOSE_BEVACIZUMAB_MGKG > 0) on_bevacizumab <- 1
    on_vanucizumab <- 0
    if (DOSE_VANUCIZUMAB_MGKG > 0) on_vanucizumab <- 1
    on_treatment <- 0
    if (on_bevacizumab + on_vanucizumab > 0) on_treatment <- 1

    # Eq. 5: N = nmax inside the window (tnorm_start < t < tnorm_end), 1
    # otherwise. Untreated tumours follow Eqs. 1-2, so N = 1 without drug.
    # t is days after tumour-cell inoculation.
    nfac <- 1
    if (on_treatment == 1 & t > tnorm_start & t < tnorm_end) nfac <- factor_capacity_normalization

    # Drug-specific first-order vessel regression (delta_V * V in Eq. 4).
    k_aa <- k_aa_bevacizumab * on_bevacizumab + k_aa_vanucizumab * on_vanucizumab

    # States are held at their initial values before tinit (day 38).
    started <- 0
    if (t >= tinit) started <- 1

    # Eqs. 3-4 (Eqs. 1-2 when k_aa = 0 and nfac = 1), beta = n, gamma = 1 - n.
    d/dt(tumor_vol) <- started * kgrow_tumor * tumor_vol * (1 - tumor_vol / (nfac * carrying_capacity))
    d/dt(carrying_capacity) <- started * (kgrow_carrying_capacity * tumor_vol^pow_tumor_capacity * carrying_capacity^(1 - pow_tumor_capacity) - k_aa * carrying_capacity)

    # Initial conditions (in force until tinit): T0 observed, V0 = K * T0.
    tumor_vol(0) <- TUM_VOL
    carrying_capacity(0) <- ratio_cap0 * TUM_VOL

    tumor_vol ~ prop(propSd)
  })
}
