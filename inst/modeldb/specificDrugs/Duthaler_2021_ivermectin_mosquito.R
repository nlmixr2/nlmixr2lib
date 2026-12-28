Duthaler_2021_ivermectin_mosquito <- function() {
  description <- paste(
    "Preclinical (Aedes aegypti mosquito). One-compartment population PK model for",
    "ivermectin whole-body amounts in female Aedes aegypti mosquitoes following a",
    "human blood meal (0.1 ug/mL ivermectin) with or without co-administered CYP450",
    "modulators (ketoconazole, rifampicin, ritonavir, or piperonyl butoxide).",
    "Elimination follows zero-order kinetics after an initial lag phase (Tlag = 18.5 h),",
    "which ritonavir prolongs by 11.4 h. Absorbed amount from a standard unit blood-meal",
    "dose (1 ng nominal) is parameterized as bioavailability F1 into central with",
    "inter-occasion variability across feeding batches and allometric body-weight scaling",
    "referenced to 3.4 mg (3.4e-6 kg). Observations are whole-body ivermectin amounts",
    "(ng per mosquito)."
  )
  reference <- paste(
    "Duthaler U, Weber M, Hofer L, Chaccour C, Maia M, Muller P, Krahenbuhl S,",
    "Hammann F. The pharmacokinetics and drug-drug interactions of ivermectin in",
    "Aedes aegypti mosquitoes. PLoS Pathog. 2021;17(3):e1009382.",
    "doi:10.1371/journal.ppat.1009382"
  )
  vignette <- "Duthaler_2021_ivermectin_mosquito"
  units <- list(time = "h", dosing = "ng", concentration = "ng/mosquito")

  covariateData <- list(
    WT = list(
      description        = "Mosquito body weight",
      units              = "kg",
      type               = "continuous",
      reference_category = NULL,
      notes              = paste(
        "Mosquito body weight converted from mg to kg (1 mg = 1e-6 kg) to match the",
        "canonical kg unit of WT. Standardized to the paper's reference weight of",
        "3.4 mg (3.4e-6 kg) with fixed allometric exponents (1 on absorbed dose F1",
        "and 0.75 on zero-order elimination rate kel). Because mosquitoes lose ~52%",
        "of their post-feeding weight over 72 h during blood-meal digestion (4.5 mg",
        "mean immediately post-feeding to 2.1 mg mean at 72 h, Figure S3), supply",
        "each mosquito's measured weight at sampling or a time-varying weight trajectory."
      ),
      source_name        = "Weight"
    ),
    CONMED_RTV = list(
      description        = "Concomitant ritonavir co-administration indicator",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0 (no ritonavir; ivermectin alone or with KCZ, RIF, or PBO)",
      notes              = paste(
        "1 = blood meal contained ritonavir (10 ug/mL) alongside ivermectin (0.1 ug/mL);",
        "0 = ivermectin without ritonavir. Adds 11.4 h to the elimination lag time Tlag.",
        "Ketoconazole (5 ug/mL), rifampicin (10 ug/mL), and piperonyl butoxide (10 ug/mL)",
        "had no effect on ivermectin PK and are not retained in the final model."
      ),
      source_name        = "Ritonavir co-treatment"
    ),
    OCC = list(
      description        = "Feeding batch occasion indicator (1 to 4)",
      units              = "(count)",
      type               = "categorical",
      reference_category = NULL,
      notes              = paste(
        "Integer 1-4 identifying the mosquito feeding batch across the four experimental",
        "occasions (Batch 1: IVM vs IVM+KCZ; Batch 2: IVM vs IVM+RIF; Batch 3: IVM vs",
        "IVM+RTV; Batch 4: IVM vs IVM+PBO). Decomposed inside model() into binary",
        "indicators oc1-oc4 selecting equal-variance IOV etas on absorbed dose (F1).",
        "Single-occasion simulations can set OCC = 1 throughout."
      ),
      source_name        = "Batch"
    )
  )

  covariatesDataExcluded <- list(
    CONMED_KETOCONAZOLE = list(
      description = "Concomitant ketoconazole co-administration indicator",
      units       = "(binary)",
      type        = "binary",
      notes       = paste(
        "Tested at 5 ug/mL in blood meal (Batch 1); no statistically significant",
        "effect on ivermectin PK in Aedes aegypti (Results, Pharmacometric analysis)."
      )
    ),
    CONMED_RIFAMPICIN = list(
      description = "Concomitant rifampicin co-administration indicator",
      units       = "(binary)",
      type        = "binary",
      notes       = paste(
        "Tested at 10 ug/mL in blood meal (Batch 2); no statistically significant",
        "effect on ivermectin PK in Aedes aegypti (Results, Pharmacometric analysis)."
      )
    )
  )

  compartmentData <- list(
    central = list(
      analyte  = "ivermectin",
      units    = "ng",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species        = "mosquito (Aedes aegypti, Rockefeller strain)",
    n_subjects     = 1108L,
    n_studies      = 1L,
    age_range      = "6-7 days post-emergence",
    weight_range   = "1.32-6.38 mg (post-feeding mean 4.5 mg, range 3.0-6.4 mg; 72 h mean 2.1 mg, range 1.3-2.9 mg)",
    weight_median  = "3.4 mg (reference weight for allometric scaling; 3.07 mg overall in S1 Data)",
    sex_female_pct = 100,
    disease_state  = "healthy laboratory-reared female mosquitoes (vector-control PK/DDI model)",
    dose_range     = "0.1 ug/mL ivermectin in human blood meal (mean uptake 0.36 +/- 0.06 ng, ~3.6 uL blood; linearity tested 0.01-1 ug/mL)",
    co_medication  = "ritonavir 10 ug/mL, ketoconazole 5 ug/mL, rifampicin 10 ug/mL, or piperonyl butoxide 10 ug/mL",
    notes          = paste(
      "Four feeding batches of starved female Aedes aegypti mosquitoes (Rockefeller strain,",
      "reared at 27 +/- 2 C, 70 +/- 10% humidity), membrane-fed human blood spiked with",
      "0.1 ug/mL ivermectin alone or with a CYP450 modulator. Destructive whole-body sampling",
      "of up to 20 live mosquitoes per arm at 0, 6, 12, 24, 36, 48, and 72 h (1108 assayed,",
      "34 BLQ of which 33 were at 72 h; Figures 2, 3, S1-S3, and S1 Data). Piperonyl butoxide",
      "(10 ug/mL, Batch 4) was also tested and showed no effect on ivermectin PK."
    )
  )

  ini({
    # Structural parameters (Table 1; reference mosquito weight 3.4 mg = 3.4e-6 kg)
    lfcentral <- log(0.28); label("Bioavailability F1 of standard 1 ng blood-meal dose at 3.4 mg weight (fraction)") # Table 1, 'dose [ng]' = 0.28 (RSE 0.6%, 90% CI 0.277-0.283); parameterized as F1 of a standard 1 ng dose
    lkel <- log(0.0055); label("Zero-order elimination rate at 3.4 mg weight (ng/h)") # Table 1, 'kel [ng/h]' = 0.0055 (RSE 5.2%, 90% CI 0.0051-0.0059; Abstract 5.5 pg/h)
    ltlag <- log(18.5); label("Lag time to onset of elimination without ritonavir (h)") # Table 1, 'Tlag [h]' = 18.5 (RSE 4.5%, 90% CI 17.0-19.8)

    # Covariate effects (Results & Table 1)
    cov_conmed_rtv_tlag <- 11.4; label("Additional elimination lag time with ritonavir co-administration (h)") # Table 1, 'Tlag_add_rit [h]' = 11.4 (RSE 14.0%, 90% CI 8.7-14.2)
    cov_wt_fcentral <- fixed(1); label("Allometric exponent of body weight on absorbed dose (unitless)") # Results p. 3, 'Weight was standardized to the median mosquito weight of 3.4 mg and entered as a covariate on dose absorbed and elimination rate (kel) with allometric scaling' (standard volume/amount exponent 1, verified against Fig 2 PRED range)
    cov_wt_kel <- fixed(0.75); label("Allometric exponent of body weight on zero-order elimination rate (unitless)") # Results p. 3, standard allometric scaling exponent 0.75 on elimination rate kel (verified against Fig 2 PRED range and S1 Data)

    # Inter-individual variability (Table 1 reports omega as SD; rxode2/nlmixr2 takes variance omega^2)
    etalfcentral ~ 0.005625 # Table 1, 'Inter-individual variability (omega) dose' = 0.075 SD (RSE 41.4%); variance = 0.075^2 = 0.005625
    etalkel ~ 0.0625 # Table 1, 'Inter-individual variability (omega) kel' = 0.25 SD (RSE 13.8%); variance = 0.25^2 = 0.0625

    # Inter-occasion variability on absorbed dose across 4 feeding batches (Table 1 reports omega = 0.11 SD; variance = 0.11^2 = 0.0121)
    etaiov_fcentral_1 ~ 0.0121 # Table 1, 'IOV dose' = 0.11 SD (RSE 6.9%); variance = 0.11^2 = 0.0121; feeding batch 1
    etaiov_fcentral_2 ~ fixed(0.0121) # Table 1, 'IOV dose' shared variance (SAME-equivalent) for feeding batch 2
    etaiov_fcentral_3 ~ fixed(0.0121) # Table 1, 'IOV dose' shared variance (SAME-equivalent) for feeding batch 3
    etaiov_fcentral_4 ~ fixed(0.0121) # Table 1, 'IOV dose' shared variance (SAME-equivalent) for feeding batch 4

    # Residual errors (Table 1 reports sigma as SD)
    propSd <- 0.02; label("Proportional residual error (fraction)") # Table 1, 'Residual Errors (sigma) proportional' = 0.02 (RSE 39.7%, 90% CI 0.01-0.03)
    addSd <- 0.018; label("Additive residual error per mosquito (ng)") # Table 1, 'Residual Errors (sigma) additive' = 0.018 ng (RSE 27.1%, 90% CI 0.009-0.026)
  })

  model({
    # 1. Feeding-batch inter-occasion variability on absorbed dose (OCC = 1..4)
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    oc4 <- (OCC == 4)
    iov_fcentral <- oc1 * etaiov_fcentral_1 +
      oc2 * etaiov_fcentral_2 +
      oc3 * etaiov_fcentral_3 +
      oc4 * etaiov_fcentral_4

    # 2. Individual PK parameters (reference mosquito weight 3.4 mg = 3.4e-6 kg)
    wt_ratio <- WT / 3.4e-6
    fcentral <- exp(lfcentral + etalfcentral + iov_fcentral) * wt_ratio^cov_wt_fcentral
    kel <- exp(lkel + etalkel) * wt_ratio^cov_wt_kel
    tlag <- exp(ltlag) + cov_conmed_rtv_tlag * CONMED_RTV

    # 3. One-compartment zero-order elimination after lag time tlag
    # mtime(t_elim) places an exact solver event at t = tlag; smooth Michaelis-Menten
    # taper near zero (Km = 1e-9 ng) keeps central strictly non-negative after depletion.
    mtime(t_elim) <- tlag
    elim_rate <- ifelse(t >= tlag && central > 0, kel * central / (central + 1e-9), 0)
    d/dt(central) <- -elim_rate

    # 4. Bioavailability of nominal 1 ng standard blood-meal dose into central
    f(central) <- fcentral

    # 5. Whole-body amount observation (ng per mosquito) and combined residual error
    central ~ prop(propSd) + add(addSd)
  })
}
