vandenBrink_2018_quinpirole_rat <- function() {
  description <- paste(
    "Preclinical (rat, male Wistar). Multi-biomarker neuroendocrine PK/PD",
    "model of dopamine D2 receptor activation by the D2/3 agonist quinpirole.",
    "Quinpirole PK is the two-compartment plasma / striatal brain",
    "extracellular fluid model of van den Brink 2018 (linear elimination from",
    "plasma, asymmetric plasma-to-brain influx and brain-to-plasma efflux",
    "clearances, unbound brainECF-to-plasma ratio 5). Four responding",
    "pituitary hormones are added: ACTH (pool / precursor model with a linear",
    "slope stimulation of the release rate by plasma quinpirole), and growth",
    "hormone, prolactin and TSH (turnover models with Emax inhibition of the",
    "release rate by brain extracellular fluid quinpirole). Prolactin carries",
    "a Bateman placebo baseline and TSH an exponential-decay placebo baseline;",
    "ACTH and GH have flat baselines. Day-8 (repeat-treatment) covariate",
    "effects shift the ACTH baseline and release, the prolactin baseline and",
    "placebo extent, and the TSH baseline and potency."
  )
  reference <- paste(
    "van den Brink WJ, van den Berg DJ, Bonsel FEM, Hartman R, Wong YC,",
    "van der Graaf PH, de Lange ECM. Fingerprints of CNS drug effects: a",
    "plasma neuroendocrine reflection of D2 receptor activation using",
    "multi-biomarker pharmacokinetic/pharmacodynamic modelling.",
    "Br J Pharmacol. 2018;175(19):3832-3843. doi:10.1111/bph.14452."
  )
  vignette <- "vandenBrink_2018_quinpirole_neuroendocrine"
  units <- list(time = "min", dosing = "ug", concentration = "ug/L")

  # Day-8 covariate coefficients and the algebraic placebo-baseline parameters
  # are specific to this neuroendocrine study (Data S2 Eqs. 6, 7, 17, 18;
  # Table S1), so they are declared here rather than registered as canonical.
  paper_specific_parameters <- c(
    "placebo_extent_prolactin",
    "placebo_kin_prolactin",
    "placebo_kdec_prolactin",
    "placebo_kdec_tsh"
  )

  compartmentData <- list(
    central = list(analyte = "quinpirole", units = "ug", specimen = "plasma", verified = TRUE),
    brain_striatum = list(analyte = "quinpirole", units = "ug", specimen = "brain ISF", verified = TRUE),
    precursor1 = list(
      analyte = "ACTH releasable pituitary pool",
      units = "pg/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    adrenocorticotropic_hormone = list(
      analyte = "adrenocorticotropic hormone (ACTH)",
      units = "pg/mL",
      specimen = "plasma",
      verified = TRUE
    ),
    growth_hormone = list(
      analyte = "growth hormone (GH)",
      units = "pg/mL",
      specimen = "plasma",
      verified = TRUE
    ),
    prolactin = list(
      analyte = "prolactin",
      units = "pg/mL",
      specimen = "plasma",
      verified = TRUE
    ),
    tsh = list(
      analyte = "thyroid-stimulating hormone (TSH)",
      units = "pg/mL",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    DAY8 = list(
      source_name = "experiment day",
      description = "Repeat-treatment landmark: 1 = day 8 (after 7-day quinpirole), 0 = day 1.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (day 1 of treatment)"
    ),
    DOSE_QUINPIROLE_MGKG = list(
      source_name = "dose",
      description = "Administered quinpirole IV dose, in mg/kg; drives the dose-dependent day-8 effects.",
      units = "mg/kg",
      type = "continuous"
    )
  )

  population <- list(
    species = "rat (male Wistar)",
    n_subjects = 44,
    n_studies = 1,
    disease_state = "healthy, with femoral artery / vein cannulas and bilateral striatal microdialysis probes",
    dose_range = paste(
      "0 (n = 12), 0.17 (n = 16) or 0.86 (n = 16) mg/kg quinpirole IV on",
      "experiment days 1 and 8, with the same dose given SC daily in between"
    ),
    weight_range = "not reported",
    regions = "Leiden, The Netherlands",
    notes = paste(
      "Plasma hormones measured by multiplex assay at -5, 5, 7.5, 10, 15, 25,",
      "45, 90, 120 and 180 min on experiment days 1 and 8. ACTH, GH, prolactin",
      "and TSH responded to quinpirole; BDNF, FSH and LH did not. PK was fixed",
      "before the PD model was developed (two-stage approach), so the",
      "pharmacokinetic parameters are carried as fixed() here. The PK model was",
      "fitted to 0.17-2.14 mg/kg IV data from the same animals (van den Brink",
      "2018 Table 1). The plasma / brain ECF quinpirole PK block is shared with",
      "vandenBrink_2019_quinpirole_rat_plasma and _brain."
    )
  )

  paper_specific_compartments <- c("adrenocorticotropic_hormone", "tsh")

  ini({
    # Quinpirole PK (van den Brink 2018 Br J Pharmacol Table 1; structure
    # Supporting Information Data S2 Eq. 3a-b). PK was fixed before PD
    # development (two-stage), so these are carried as fixed(). Clearances are
    # reported in L/h and converted to L/min in model() (the PD time unit is
    # minutes). Same block as vandenBrink_2019_quinpirole_rat_*.
    lcl <- fixed(log(0.71)); label("Elimination clearance from plasma CL_PL,o (L/h)") # vdB 2018 Table 1: CL_PL,o = 0.71 L/h (RSE 9%)
    lcl_brain_influx <- fixed(log(2.5)); label("Plasma-to-brain ECF distribution clearance CL_PL,ECF (L/h)") # vdB 2018 Table 1: CL_PL,ECF = 2.5 L/h (RSE 20%)
    lcl_brain_efflux <- fixed(log(0.52)); label("Brain ECF-to-plasma distribution clearance CL_ECF,PL (L/h)") # vdB 2018 Table 1: CL_ECF,PLASMA = 0.52 L/h (RSE 24%)
    lvc <- fixed(log(1.0)); label("Plasma (central) volume V_CENTRAL (L)") # vdB 2018 Table 1: V_CENTRAL = 1.0 L (RSE 6%)
    lv_brain_ecf <- fixed(log(0.12)); label("Brain ECF volume V_ECF (L)") # vdB 2018 Table 1: V_ECF = 0.12 L (RSE 13%)

    # ACTH (target site plasma): pool / precursor model with a linear slope
    # stimulation of the release rate (Table 2; Data S2 Eqs. 9, 16a-b). Final
    # 'with covariate effect' estimates from Table S1.
    lrbase_adrenocorticotropic_hormone <- log(2.80); label("ACTH baseline on day 1 (pg/mL)") # Table S1 (with cov): Baseline_DAY1 = 2.80 pg/mL (RSE 19%)
    lkdeg_adrenocorticotropic_hormone <- log(0.0150); label("ACTH turnover / elimination rate kDEG (1/min)") # Table S1 (with cov): kDEG = 0.0150 1/min (RSE 22%)
    lkrel_adrenocorticotropic_hormone <- log(0.0055); label("ACTH release rate from the pool on day 1 kREL (1/min)") # Table S1 (with cov): kREL,DAY1 = 0.0055 1/min (RSE 30%)
    slope_adrenocorticotropic_hormone <- 0.79; label("ACTH slope of plasma-quinpirole stimulation (mL/ng)") # Table S1 (with cov): Slope = 0.79 [ng/mL]^-1 (RSE 45%)

    # GH (target site brain ECF): turnover model with Emax inhibition of the
    # release rate (Table 2; Data S2 Eqs. 11, 15). No day effect. Table 3,
    # brainECF column. The paper's alternative-Emax parameters (EMAX, S0) are
    # equivalent to a standard Emax with EC50 = EMAX/S0 = 101 ng/mL (Table 3
    # 'calc'); encoded here as EMAX + EC50. No IIV on the GH baseline.
    lrbase_growth_hormone <- log(992); label("GH baseline (pg/mL)") # Table 3 brainECF: Baseline = 992 pg/mL (RSE 25%)
    lkdeg_growth_hormone <- log(0.0282); label("GH turnover / elimination rate kDEG (1/min)") # Table 3 brainECF: kDEG = 0.0282 1/min (RSE 22%)
    emax_growth_hormone <- -1; label("GH maximal fractional inhibition EMAX (unitless)") # Table 3 brainECF: EMAX = -1 (RSE 39%)
    lec50_growth_hormone <- log(101); label("GH EC50 of brain ECF quinpirole (ng/mL)") # Table 3 brainECF: EC50 = 101 ng/mL (calc = EMAX/S0, S0 = 0.00985)

    # Prolactin (target site brain ECF): turnover model with Emax inhibition
    # and a Bateman placebo baseline (Table 2; Data S2 Eqs. 6, 10, 15). Final
    # 'with covariate effect' estimates from Table S1.
    lrbase_prolactin <- log(296); label("Prolactin baseline on day 1 (pg/mL)") # Table S1 (with cov): Baseline_DAY1 = 296 pg/mL (RSE 38%)
    lkdeg_prolactin <- log(0.068); label("Prolactin turnover / elimination rate kDEG (1/min)") # Table S1 (with cov): kDEG = 0.068 1/min (RSE 5.9%)
    emax_prolactin <- -0.963; label("Prolactin maximal fractional inhibition EMAX (unitless)") # Table S1 (with cov): EMAX = -0.963 (RSE 11%)
    lec50_prolactin <- log(0.556); label("Prolactin EC50 of brain ECF quinpirole (ng/mL)") # Table S1 (with cov): EC50 = 0.556 ng/mL (RSE 174%)
    placebo_extent_prolactin <- fixed(8.72); label("Prolactin placebo (Bateman) extent on day 1 D_Plac (unitless)") # Table S1: Extent_Plac,DAY1 = 8.72 (fix)
    placebo_kin_prolactin <- fixed(1.65); label("Prolactin placebo (Bateman) onset rate kIN,Plac (1/min)") # Table S1: kIN,Plac = 1.65 1/min (fix)
    placebo_kdec_prolactin <- fixed(1.55); label("Prolactin placebo (Bateman) decay rate kDEC,Plac (1/min)") # Table S1: kDEC,Plac = 1.55 1/min (fix)

    # TSH (target site brain ECF): turnover model with Emax inhibition and an
    # exponential-decay placebo baseline (Table 2; Data S2 Eqs. 7, 10, 15).
    # Final 'with covariate effect' estimates from Table S1.
    lrbase_tsh <- log(384); label("TSH baseline on day 1 (pg/mL)") # Table S1 (with cov): Baseline_DAY1 = 384 pg/mL (RSE 7.0%)
    lkdeg_tsh <- log(0.070); label("TSH turnover / elimination rate kDEG (1/min)") # Table S1 (with cov): kDEG = 0.070 1/min (RSE 13.2%)
    emax_tsh <- -0.948; label("TSH maximal fractional inhibition EMAX (unitless)") # Table S1 (with cov): EMAX = -0.948 (RSE 149%)
    lec50_tsh <- log(27.1); label("TSH EC50 of brain ECF quinpirole on day 1 (ng/mL)") # Table S1 (with cov): EC50,DAY1 = 27.1 ng/mL (RSE 26%)
    placebo_kdec_tsh <- fixed(0.00489); label("TSH placebo exponential-decay rate kDEC,Plac (1/min)") # Table S1: kDEC,Plac = 0.00489 1/min (fix)

    # Day-8 (repeat-treatment) covariate effects (Data S2 Eqs. 17-18; Table S1).
    # Dose-independent effects are reported as a multiplicative factor (Eq. 17,
    # theta*(1+COV)); dose-dependent effects as a slope on dose in mg/kg
    # (Eq. 18, theta*(1+COV_SLP*dose)). All estimated: every fixed parameter in
    # Table S1 is tagged (fix), and these rows are not.
    cov_day8_rbase_adrenocorticotropic_hormone <- 1.85; label("ACTH day-8 baseline factor (unitless)") # Table S1: Baseline_DAY8 = 2.80 * 1.85 (RSE 37%)
    cov_day8_krel_adrenocorticotropic_hormone <- 2.1; label("ACTH day-8 release-rate dose slope (kg/mg)") # Table S1: kREL,DAY8 = 0.0055 * (1 + 2.1 * dose) (RSE 41%)
    cov_day8_rbase_prolactin <- 0.34; label("Prolactin day-8 baseline dose slope (kg/mg)") # Table S1: Baseline_DAY8 = 296 * (1 + 0.34 * dose)
    cov_day8_placebo_extent_prolactin <- 0.34; label("Prolactin day-8 placebo-extent factor (unitless)") # Table S1: Extent_Plac,DAY8 = 8.72 * 0.34 (RSE 11%)
    cov_day8_rbase_tsh <- 0.61; label("TSH day-8 baseline factor (unitless)") # Table S1: Baseline_DAY8 = 384 * 0.61 (RSE 21%)
    cov_day8_ec50_tsh <- 2.84; label("TSH day-8 EC50 dose slope (kg/mg)") # Table S1: EC50,DAY8 = 27.1 * (1 + 2.84 * dose) (RSE 48%)

    # Inter-individual variability (exponential, Data S2 Eq. 1). PK IIV fixed
    # with the two-stage PK model; baseline IIV estimated for ACTH, prolactin
    # and TSH (GH baseline had no identifiable IIV).
    etalcl ~ fixed(0.12) # vdB 2018 Table 1: IIV CL_PL,o = 0.12 (RSE 32%, shrinkage 7%)
    etalrbase_adrenocorticotropic_hormone ~ 0.71 # Table S1 (with cov): IIV Baseline = 0.71 (RSE 67%)
    etalrbase_prolactin ~ 0.69 # Table S1 (with cov): IIV Baseline = 0.69 (RSE 28%)
    etalrbase_tsh ~ 0.071 # Table S1 (with cov): IIV Baseline = 0.071 (RSE 27%)

    # Residual unexplained variability: log-transformed data with an additive
    # residual on the log scale (Data S2 Eq. 2), reported as variances.
    expSd <- fixed(sqrt(0.08)); label("Residual error, plasma quinpirole; log scale SD (unitless)") # vdB 2018 Table 1: RUV C_QP,PL = 0.08 (variance)
    expSd_Cbrain_striatum <- fixed(sqrt(0.12)); label("Residual error, brain ECF quinpirole; log scale SD (unitless)") # vdB 2018 Table 1: RUV C_QP,ECF = 0.12 (variance)
    expSd_adrenocorticotropic_hormone <- sqrt(0.22); label("Residual error, ACTH; log scale SD (unitless)") # Table S1 (with cov): RUV = 0.22 (variance)
    expSd_growth_hormone <- sqrt(2.45); label("Residual error, GH; log scale SD (unitless)") # Table 3 brainECF: RUV = 2.45 (variance)
    expSd_prolactin <- sqrt(0.63); label("Residual error, prolactin; log scale SD (unitless)") # Table S1 (with cov): RUV = 0.63 (variance)
    expSd_tsh <- sqrt(0.14); label("Residual error, TSH; log scale SD (unitless)") # Table S1 (with cov): RUV = 0.14 (variance)
  })
  model({
    # Individual PK parameters; clearances converted from L/h to L/min
    cl <- exp(lcl + etalcl) / 60
    cl_brain_influx <- exp(lcl_brain_influx) / 60
    cl_brain_efflux <- exp(lcl_brain_efflux) / 60
    vc <- exp(lvc)
    v_brain_ecf <- exp(lv_brain_ecf)

    # Unbound quinpirole concentrations (ug/L = ng/mL): plasma drives the ACTH
    # effect, brain ECF drives GH, prolactin and TSH (Table 2 target sites).
    Cc <- central / vc
    Cbrain_striatum <- brain_striatum / v_brain_ecf

    # Day-8 adjusted baselines (individual). Dose-independent effects multiply
    # by a factor on day 8; dose-dependent effects multiply by (1 + slope*dose).
    rbase_acth <- exp(lrbase_adrenocorticotropic_hormone + etalrbase_adrenocorticotropic_hormone) *
      (1 - DAY8 + DAY8 * cov_day8_rbase_adrenocorticotropic_hormone)
    rbase_gh <- exp(lrbase_growth_hormone)
    rbase_prl <- exp(lrbase_prolactin + etalrbase_prolactin) *
      (1 + DAY8 * cov_day8_rbase_prolactin * DOSE_QUINPIROLE_MGKG)
    rbase_tsh <- exp(lrbase_tsh + etalrbase_tsh) *
      (1 - DAY8 + DAY8 * cov_day8_rbase_tsh)

    # ACTH: release rate (day-8 dose-dependent) and slope stimulation
    kdeg_acth <- exp(lkdeg_adrenocorticotropic_hormone)
    krel_acth <- exp(lkrel_adrenocorticotropic_hormone) *
      (1 + DAY8 * cov_day8_krel_adrenocorticotropic_hormone * DOSE_QUINPIROLE_MGKG)
    eff_acth <- 1 + slope_adrenocorticotropic_hormone * Cc

    # GH: Emax inhibition by brain ECF quinpirole
    kdeg_gh <- exp(lkdeg_growth_hormone)
    eff_gh <- 1 + emax_growth_hormone * Cbrain_striatum / (exp(lec50_growth_hormone) + Cbrain_striatum)

    # Prolactin: Emax inhibition and a multiplicative Bateman placebo baseline.
    # Data S2 Eq. 6 prints an additive form whose numerator constant k_e is
    # undefined; the additive form gives a +0.13% placebo bump invisible in
    # Figure 4, whereas the multiplicative form reproduces Figure 4A/4B (~1.3x
    # peak at 2-5 min on day 1) and the 11% RSE on the day-8 extent. The
    # maintainers encode the multiplicative form (clock starts at the injection,
    # time = 0).
    kdeg_prl <- exp(lkdeg_prolactin)
    eff_prl <- 1 + emax_prolactin * Cbrain_striatum / (exp(lec50_prolactin) + Cbrain_striatum)
    extent_prl <- placebo_extent_prolactin * (1 - DAY8 + DAY8 * cov_day8_placebo_extent_prolactin)
    bateman_prl <- 1 + extent_prl * placebo_kin_prolactin /
      (placebo_kdec_prolactin - placebo_kin_prolactin) *
      (exp(-placebo_kin_prolactin * time) - exp(-placebo_kdec_prolactin * time))
    bsl_prl <- rbase_prl * bateman_prl

    # TSH: Emax inhibition (day-8 dose-dependent EC50) and an exponential-decay
    # placebo baseline (Data S2 Eq. 7; clock starts at the injection, time = 0)
    kdeg_tsh <- exp(lkdeg_tsh)
    ec50_tsh <- exp(lec50_tsh) * (1 + DAY8 * cov_day8_ec50_tsh * DOSE_QUINPIROLE_MGKG)
    eff_tsh <- 1 + emax_tsh * Cbrain_striatum / (ec50_tsh + Cbrain_striatum)
    bsl_tsh <- rbase_tsh * exp(-placebo_kdec_tsh * time)

    # Quinpirole PK (van den Brink 2018 Data S2 Eq. 3a-b)
    d/dt(central) <- -cl / vc * central - cl_brain_influx / vc * central + cl_brain_efflux / v_brain_ecf * brain_striatum
    d/dt(brain_striatum) <- cl_brain_influx / vc * central - cl_brain_efflux / v_brain_ecf * brain_striatum

    # ACTH pool model (Data S2 Eq. 16a-b): kDEG * baseline fills the pool,
    # kREL * E releases into plasma, kDEG clears plasma
    d/dt(precursor1) <- kdeg_acth * rbase_acth - krel_acth * eff_acth * precursor1
    d/dt(adrenocorticotropic_hormone) <- krel_acth * eff_acth * precursor1 - kdeg_acth * adrenocorticotropic_hormone

    # GH, prolactin, TSH turnover models (Data S2 Eq. 15): kDEG * baseline(t) * E
    # production, kDEG elimination
    d/dt(growth_hormone) <- kdeg_gh * rbase_gh * eff_gh - kdeg_gh * growth_hormone
    d/dt(prolactin) <- kdeg_prl * bsl_prl * eff_prl - kdeg_prl * prolactin
    d/dt(tsh) <- kdeg_tsh * bsl_tsh * eff_tsh - kdeg_tsh * tsh

    # Pre-dose steady states (E = 1, placebo terms zero at time = 0)
    precursor1(0) <- kdeg_acth * rbase_acth / krel_acth
    adrenocorticotropic_hormone(0) <- rbase_acth
    growth_hormone(0) <- rbase_gh
    prolactin(0) <- rbase_prl
    tsh(0) <- rbase_tsh

    Cc ~ lnorm(expSd)
    Cbrain_striatum ~ lnorm(expSd_Cbrain_striatum)
    adrenocorticotropic_hormone ~ lnorm(expSd_adrenocorticotropic_hormone)
    growth_hormone ~ lnorm(expSd_growth_hormone)
    prolactin ~ lnorm(expSd_prolactin)
    tsh ~ lnorm(expSd_tsh)
  })
}
