Ying_2024_dioxin_pbpk <- function() {
  description <- paste(
    "PBTK (concentration- and age-dependent model, CADM; lifetime human;",
    "original recoding in R mrgsolve). Polychlorinated dibenzo-p-dioxins and",
    "dibenzofurans (PCDD/Fs, expressed as WHO2005 toxic equivalents, TEQ) in",
    "Chinese residents (Ying et al. 2024, Environ Health). Bayesian-MCMC",
    "(DRAM) optimization of the EFSA CONTAM Panel (Knutsen et al. 2018) CADM",
    "model (originally Carrier et al. 1995, Aylward et al. 2005 and Ruiz et",
    "al. 2014). A single lumped whole-body burden concentration state (cbody,",
    "ng TEQ/kg bw) partitions nonlinearly between liver and adipose tissue via",
    "a Michaelis-Menten hepatic sequestration fraction (f_min to f_max, half-",
    "maximal at k_half) and is eliminated by concentration-dependent hepatic",
    "metabolism (ke_hep), lipid partitioning across the intestinal lumen into",
    "faeces (ka_lipid), and somatic growth dilution along the Emond/Pelekis",
    "age-dependent body-weight polynomial (female or male via SEXF). Oral",
    "intake consists of an optional infant breastfeeding phase followed by",
    "constant lifetime daily dietary intake per kg body weight (no discrete",
    "dose records). The primary observable is lipid-adjusted serum/adipose",
    "dioxin concentration Cc (pg TEQ/g fat), alongside liver wet-weight",
    "concentration Ch (ng TEQ/kg wet weight). Deterministic posterior-mean",
    "parameterization; no IIV and no residual error. Used by Ying et al. to",
    "translate gestational diabetes mellitus benchmark dose lower confidence",
    "limits (BMDL10) at age 29 years into weekly dietary exposure thresholds."
  )
  reference <- paste(
    "Ying T, Liu X, Zhang L, Cao W, Wen S, Wu Y, He G, Li J. Benchmark Dose",
    "for Dioxin Based on Gestational Diabetes Mellitus Using Coexposure",
    "Statistical Methods and an Optimized Physiologically Based Toxicokinetic",
    "Model. Environ Health (Wash). 2024;2(9):661-671.",
    "doi:10.1021/envhealth.4c00017. Posterior parameter estimates from",
    "Supporting Information Table S4 (eh4c00017_si_001.pdf). Structural CADM",
    "equations and inherited physiological constants from EFSA CONTAM Panel",
    "(Knutsen HK et al.), EFSA Journal 2018;16(11):e05333,",
    "doi:10.2903/j.efsa.2018.5333 (PMC7009407), Section 3.1.8.2 and Appendix",
    "E Berkeley Madonna code (adapted from Carrier G et al. 1995, Aylward LL",
    "et al. 2005 Risk Anal 25(4):945-956, and Ruiz P et al. 2014 SAR QSAR",
    "Environ Res 25(11):873-890, PMC8204318)."
  )
  vignette <- "Ying_2024_dioxin_pbpk"

  units <- list(
    time = "month",
    dosing = "pg",
    concentration = "pg/g",
    amount = "ng/kg",
    weight = "kg"
  )

  # Single lumped whole-body dioxin burden concentration state (CADM Cbody).
  paper_specific_compartments <- c("cbody")
  paper_specific_parameters <- c(
    "breastfeed",
    "dose_daily",
    "dur_bf",
    "f_ab",
    "f_liver_min",
    "fvol_adipose",
    "fvol_adipose_birth",
    "fvol_liver",
    "k_half",
    "ke_hep",
    "milk_conc",
    "milk_fat"
  )

  compartmentData <- list(
    cbody = list(
      analyte = "dioxin (PCDD/Fs TEQ)",
      units = "ng/kg",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    SEXF = list(
      description = "Biological sex indicator, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Selects the age-dependent cubic body-weight polynomial from Emond et",
        "al. (2017) / Pelekis et al. (2003) as implemented in EFSA (2018)",
        "Appendix E: female growth curve (SEXF = 1; birth weight 3.65 kg) for",
        "maternal/pregnant-woman risk assessment (Ying 2024 Table 3, age 29",
        "years) and male growth curve (SEXF = 0; birth weight 2.28 kg) for",
        "the 46-man Hubei external validation cohort (Ying 2024 Figure S11B)."
      ),
      source_name = "SEXF"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 62L,
    n_studies = 7L,
    age_range = "0-29 years (forward lifetime simulation to mean maternal age 29 years; GDM cohort 29.0 +/- 2.9 years)",
    weight_range = "age-dependent (Emond/Pelekis polynomial: female 3.65-67.3 kg over 0-29 years; male 2.28-77.1 kg)",
    sex_female_pct = 100,
    disease_state = paste(
      "Chinese general residents for PBTK calibration/validation; applied to",
      "pregnant women (Beijing prospective nested case-control cohort, n = 77",
      "GDM cases and n = 154 controls, mean age 29 years) for BMDL10-to-intake",
      "translation."
    ),
    dose_range = paste(
      "Chronic background dietary PCDD/Fs intake (pg TEQ/kg bw/day); Table 3",
      "unadjusted thresholds span 0.31-0.51 pg TEQ/kg bw/day (2.17-3.57 pg",
      "TEQ/kg bw/week), with 12 months infant breastfeeding."
    ),
    regions = "China (national Total Diet and human milk surveys; Beijing GDM cohort; Hubei Province validation districts)",
    notes = paste(
      "Bayesian-MCMC PBTK optimization combined five published Chinese",
      "population-based PCDD/Fs dietary intake and human milk concentration",
      "datasets (refs 33-36) plus 16 unpublished individual dietary-intake and",
      "faeces samples; external validation used 46 men across three districts",
      "in Hubei Province, China (Figure S11B; n_subjects = 16 + 46 = 62",
      "individual records beyond the five population surveys). The BMD/BMDL10",
      "endpoints come from 231 pregnant women in Beijing (Table 1; 77 GDM",
      "cases, 154 controls, sampled at 9-13 weeks gestation). Parameter",
      "estimates in ini() are posterior means from Supporting Information",
      "Table S4; posterior SDs represent Bayesian parameter uncertainty rather",
      "than inter-individual random effects."
    )
  )

  ini({
    # -------------------------------------------------------------------
    # Bayesian-MCMC estimated CADM toxicokinetic parameters for PCDD/Fs in
    # Chinese residents (Ying et al. 2024, Supporting Information Table S4,
    # posterior means; note that Table S4 prints the Descriptions column
    # cyclically shifted by 3 rows relative to the Parameters column, as
    # confirmed by Ying 2024 Results text and EFSA 2018 Appendix E).
    # -------------------------------------------------------------------
    ke_hep <- 0.126
    label("Hepatic dioxin elimination rate constant ke (1/month)") # Ying 2024 Table S4 row 'ke' posterior mean = 0.126 (SD 0.06; prior log-normal GM 0.046, GSD 2.14)

    ka_lipid <- 0.0066
    label("Lipid-partitioning intestinal elimination rate constant ka (1/month)") # Ying 2024 Table S4 row 'ka' posterior mean = 0.0066 (SD 0.0017; prior log-normal GM 0.0028, GSD 2.31)

    k_half <- 80.16
    label("Body concentration for half-maximal hepatic sequestration K_half (ng/kg)") # Ying 2024 Table S4 row 'K_half' posterior mean = 80.16 (SD 15.1; prior normal 80.1 +/- 18.9)

    f_liver_min <- 0.0096
    label("Minimum fraction of body burden distributed to liver fmin (fraction)") # Ying 2024 Table S4 row 'fmin' posterior mean = 0.0096 (SD 0.004; prior normal 0.01 +/- 0.005)

    f_liver_max <- 0.70
    label("Maximum fraction of body burden distributed to liver fmax (fraction)") # Ying 2024 Table S4 row 'fmax' posterior mean = 0.70 (SD 0.036; prior normal 0.7 +/- 0.045)

    f_ab <- 0.97
    label("Fractional oral absorption of dietary dioxins fab (fraction)") # Ying 2024 Table S4 row 'fab' posterior mean = 0.97 (SD 0.008; prior normal 0.97 +/- 0.01)

    # -------------------------------------------------------------------
    # Inherited physiological tissue fractions and newborn lipid fraction
    # (EFSA CONTAM Panel 2018, Section 3.1.8.2 and Appendix E; Ruiz 2014
    # Table 1).
    # -------------------------------------------------------------------
    fvol_adipose <- fixed(0.25)
    label("Adipose tissue fraction of body weight, from Knutsen 2018 (fraction)") # inherited from Knutsen/EFSA 2018 Appendix E (wa = 0.25; Ruiz 2014 Table 1)

    fvol_liver <- fixed(0.03)
    label("Liver fraction of body weight, from Knutsen 2018 (fraction)") # inherited from Knutsen/EFSA 2018 Appendix E (wh = 0.03; Ruiz 2014 Table 1)

    fvol_adipose_birth <- fixed(0.10)
    label("Newborn adipose tissue fraction of body weight at birth, from Knutsen 2018 (fraction)") # inherited from Knutsen/EFSA 2018 Section 3.1.8.2 and Appendix E (cb_init = dioxinConc / 10)

    # -------------------------------------------------------------------
    # Exposure and infant breastfeeding scenario parameters. Defaults match
    # Ying et al. 2024 Table 3 primary Probit 80% BDE-153 BMDL10 scenario
    # (BMDL10 = 3.46 pg TEQ/g fat at age 29 years; unadjusted exposure
    # threshold = 2.17 pg TEQ/kg bw/week = 0.31 pg TEQ/kg bw/day; 12 months
    # breastfeeding). Breastfeeding constants inherited from EFSA 2018
    # Appendix E.
    # -------------------------------------------------------------------
    dose_daily <- fixed(0.31)
    label("Post-weaning daily oral dioxin intake per kg body weight (pg/kg/day)") # Ying 2024 Table 3 Probit 80% BDE-153 unadjusted threshold = 2.17 pg TEQ/kg bw/week (0.31 pg/kg/day)

    breastfeed <- fixed(1)
    label("Infant breastfeeding indicator; 1 = breastfed, 0 = dietary intake from birth (unitless)") # Ying 2024 Methods ('assuming breastfeeding for 12 months'); inherited from Knutsen/EFSA 2018 Appendix E

    dur_bf <- fixed(12)
    label("Duration of infant breastfeeding (month)") # Ying 2024 Methods ('assuming breastfeeding for 12 months'); inherited from Knutsen/EFSA 2018 Appendix E (durBreastFed = 12)

    milk_intake <- fixed(800)
    label("Daily breast milk intake during breastfeeding, from Knutsen 2018 (mL/day)") # inherited from Knutsen/EFSA 2018 Section 3.1.8.2 and Appendix E (milkIntake = 800)

    milk_fat <- fixed(0.035)
    label("Breast milk lipid fraction, from Knutsen 2018 (fraction)") # inherited from Knutsen/EFSA 2018 Section 3.1.8.2 and Appendix E (fatContent = 0.035)

    milk_conc <- fixed(3.46)
    label("Dioxin concentration in maternal breast milk fat (pg/g)") # Ying 2024 Table 3 Probit 80% BDE-153 BMDL10 = 3.46 pg TEQ/g fat (self-consistent maternal lipid concentration; EFSA 2018 Appendix E dioxinConc)
  })

  model({
    # ===================================================================
    # Time in years (ODE time t is in months; 1 month = 1/12 year).
    # ===================================================================
    years <- t / 12
    years_next <- years + 1 / 12

    # ===================================================================
    # Age- and sex-dependent body weight polynomials (kg) from Emond et
    # al. (2017) / Pelekis et al. (2003), per EFSA (2018) Appendix E.
    # BW is evaluated one month ahead of BW_old so (BW - BW_old) gives
    # the monthly body-weight increment used for growth dilution.
    # ===================================================================
    bw_f <- 0.0006 * years_next^3 - 0.0912 * years_next^2 + 4.3200 * years_next + 3.6520
    bw_old_f <- 0.0006 * years^3 - 0.0912 * years^2 + 4.3200 * years + 3.6520

    bw_m <- 0.00058 * years_next^3 - 0.0948 * years_next^2 + 4.8434 * years_next + 2.2785
    bw_old_m <- 0.00058 * years^3 - 0.0948 * years^2 + 4.8434 * years + 2.2785

    bw <- SEXF * bw_f + (1 - SEXF) * bw_m
    bw_old <- SEXF * bw_old_f + (1 - SEXF) * bw_old_m

    # ===================================================================
    # Monthly absorbed dioxin intake normalized to body weight
    # (ng TEQ / kg bw / month; 1 month = 30 days per EFSA 2018 Appendix E).
    # During breastfeeding (t < dur_bf when breastfeed == 1):
    #   milk_intake (mL/day ~ g/day) * milk_fat (g fat/g milk) *
    #   milk_conc (pg/g fat) * 30 (day/month) / 1000 (pg/ng) / bw (kg).
    # After weaning:
    #   dose_daily (pg/kg/day) * 30 (day/month) * f_ab / 1000 (pg/ng).
    # ===================================================================
    intake_bf <- milk_intake * milk_fat * milk_conc * 30 / 1000 / bw
    intake_diet <- dose_daily * 30 * f_ab / 1000

    if (t < dur_bf && breastfeed >= 0.5) {
      intake <- intake_bf
    } else {
      intake <- intake_diet
    }

    # ===================================================================
    # Concentration-dependent liver sequestration (Michaelis-Menten) and
    # tissue concentrations (EFSA 2018 Appendix E).
    # ===================================================================
    hfactor <- f_liver_min + ((f_liver_max - f_liver_min) * cbody) / (k_half + cbody)
    Ca <- (cbody / fvol_adipose) * (1 - hfactor) # adipose lipid concentration (pg TEQ/g fat = ng TEQ/kg fat)
    Ch <- (cbody / fvol_liver) * hfactor # liver wet-weight concentration (ng TEQ/kg wet weight)

    # ===================================================================
    # Elimination and growth-dilution fluxes (ng TEQ / kg bw / month).
    # ===================================================================
    hepatic_change <- ke_hep * cbody * hfactor
    adipose_change <- ka_lipid * Ca * fvol_adipose
    bw_change <- (cbody / bw) * (bw - bw_old)

    # ===================================================================
    # Initial condition at birth (newborn lipid concentration equals
    # maternal milk lipid concentration, scaled by newborn fat fraction
    # f_fat_birth = 0.10 -> ng/kg bw) and whole-body ODE.
    # ===================================================================
    cbody(0) <- milk_conc * fvol_adipose_birth
    d/dt(cbody) <- intake - hepatic_change - adipose_change - bw_change

    # ===================================================================
    # Observables. Blood/serum lipid-adjusted dioxin concentration (Cc)
    # is assumed equal to adipose lipid concentration Ca (pg TEQ/g fat).
    # ===================================================================
    Cc <- Ca
    Cbody <- cbody
  })
}
