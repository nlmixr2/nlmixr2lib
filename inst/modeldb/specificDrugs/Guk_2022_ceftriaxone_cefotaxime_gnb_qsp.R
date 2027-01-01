Guk_2022_ceftriaxone_cefotaxime_gnb_qsp <- function() {
  description <- paste(
    "QSP. Stage 1 gut antibiotic exposure reconstruction and susceptible",
    "Gram-negative bacilli (GNB) PK/PD model for 3-day intravenous ceftriaxone",
    "(1 g q24h) and cefotaxime (1 g q8h) in healthy adults (CEREMI trial,",
    "Guk 2022). Because fecal beta-lactam concentrations were largely",
    "undetectable due to endogenous fecal beta-lactamases, dimensionless gut",
    "antibiotic exposure Cf(t) in [0, 1] rises with first-order rate ka to 1",
    "at the end of the last infusion (T_TRT) and decays with first-order",
    "elimination rate kel afterward (ceftriaxone 0.21/day vs cefotaxime",
    "1.01/day via TRT_CEFOTAXIME). Susceptible fecal GNB grow logistically",
    "toward baseline carrying capacity 10^rbase_gnb and experience linear",
    "antibiotic killing -gamma_gnb * Cf(t) * N_GNB (Eq. 1 and Figure S1A),",
    "integrated identically in log10(CFU/g) space via the chain rule for",
    "positivity and numerical stability. Observation log_cfu is in log10",
    "CFU/g with additive residual error. Companion Stage 2 model:",
    "Guk_2022_ceftriaxone_cefotaxime_microbiota_qsp."
  )
  reference <- paste(
    "Guk J, Bridier-Nahmias A, Magnan M, Grall N, Duval X, Clermont O,",
    "Ruppe E, d'Humieres C, Tenaillon O, Denamur E, Mentre F, Guedj J,",
    "Burdet C. Modeling the bacterial dynamics in the gut microbiota",
    "following an antibiotic-induced perturbation.",
    "CPT Pharmacometrics Syst Pharmacol. 2022;11(7):906-918.",
    "doi:10.1002/psp4.12806. PMID: 35583200. PMCID: PMC9286716.",
    "Equations: Eqs. 1-3 (main text) and Supporting Information S1 Text S1;",
    "parameter estimates: Supporting Information S1 Table S1; validation:",
    "Supporting Information S1 Figure S1."
  )
  vignette <- "Guk_2022_ceftriaxone_cefotaxime_microbiota"
  units <- list(
    time = "day",
    dosing = "not applicable",
    concentration = "log10 CFU/g"
  )

  covariateData <- list(
    TRT_CEFOTAXIME = list(
      description = "Cefotaxime treatment-arm indicator (1 = cefotaxime 1 g IV q8h x 3 days; 0 = ceftriaxone 1 g IV q24h x 3 days)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 = ceftriaxone",
      notes = paste(
        "Time-fixed subject-level arm indicator. Enters kel exponentially:",
        "kel = exp(lkel + cov_trt_cefotaxime_kel * TRT_CEFOTAXIME + etalkel),",
        "yielding typical kel = 0.21/day for ceftriaxone and 0.21 * exp(1.57)",
        "= 1.01/day for cefotaxime (Results p. 909, Table S1)."
      ),
      source_name = "CTX"
    ),
    T_TRT = list(
      description = "Time of the end of the last intravenous antibiotic infusion relative to the start of the first infusion",
      units = "day",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Subject-level regressor (Monolix Tend). In CEREMI, 30-min infusions",
        "over 3 days give T_TRT = 2 + 0.5/24 = 2.0208 day for ceftriaxone",
        "(doses at 0, 24, 48 h) and T_TRT = 64.5/24 = 2.6875 day for",
        "cefotaxime (9 doses q8h at 0..64 h), reproducing Figure S1A peak",
        "exposure times and reported 90%-elimination times (12.7 vs 4.9 day).",
        "Setting T_TRT = 0 disables antibiotic exposure for drug-free checks."
      ),
      source_name = "Tend"
    )
  )

  compartmentData <- list(
    bact_susceptible = list(
      analyte = "susceptible Gram-negative enteric bacilli (GNB) log10 abundance",
      units = "log10 CFU/g",
      specimen = "faeces",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 22L,
    n_studies = 1L,
    age_range = "18-65 years",
    disease_state = "Healthy adult volunteers without antibiotic exposure in preceding 3 months or hospitalization in preceding 6 months (CEREMI trial, NCT02659033)",
    dose_range = "Ceftriaxone 1 g IV q24h x 3 days (n = 11) or cefotaxime 1 g IV q8h x 3 days (n = 11), administered as 30-min IV infusions",
    regions = "France (Bichat-Claude Bernard Hospital, Paris)",
    notes = paste(
      "286 fecal measurements of susceptible Gram-negative enteric bacilli",
      "across 13 sampling occasions (days -15, -7, -1, 1, 2, 3, 4, 7, 10, 15,",
      "30, 90, 180) plated on Drigalski agar (Methods p. 907; Results p. 909).",
      "Baseline demographic breakdowns (age median, weight, sex) were",
      "reported in the primary CEREMI publication (Burdet et al. 2019, ref. 18)",
      "and not re-tabulated in Guk 2022."
    )
  )

  ini({
    # --- Reconstructed gut antibiotic exposure PK (Table S1) ------------------
    lka <- log(0.99); label("Apparent first-order gut antibiotic absorption rate constant (1/day)") # Table S1: ka = 0.99 /day (RSE 0.05%), omega = 0 fix
    lkel <- log(0.21); label("Apparent first-order gut antibiotic elimination rate constant, ceftriaxone reference (1/day)") # Table S1: ke = 0.21 /day (RSE 23.90%)
    cov_trt_cefotaxime_kel <- 1.57; label("Log-ratio effect of cefotaxime vs ceftriaxone on gut elimination rate (unitless)") # Table S1: beta_{ke,CTX} = 1.57 (RSE 28.70%); 0.21 * exp(1.57) = 1.01 /day

    # --- Susceptible GNB pharmacodynamic model (Table S1) ---------------------
    lkgrow_gnb <- log(7.75); label("Net growth rate constant of susceptible Gram-negative bacilli (1/day)") # Table S1: alpha_GNB = 7.75 /day (RSE 0.24%)
    rbase_gnb <- 7.37; label("Baseline count of susceptible Gram-negative bacilli (log10 CFU/g)") # Table S1: GNB_0 = 7.37 log10 CFU/g (RSE 2.93%)
    lkkill_gnb <- log(12.70); label("Linear antibiotic killing rate constant on susceptible Gram-negative bacilli (1/day)") # Table S1: gamma = 12.70 /day (RSE 5.39%)

    # --- Inter-individual variability (Table S1) ------------------------------
    # Table S1 reports omega_ke = 0.65 (RSE 29.00%) as SD of the exponential
    # random effect -> variance = 0.65^2 = 0.4225. Methods p. 908 notes IIV
    # was also introduced on GNB_0 and gamma_GNB, but Table S1 leaves those
    # SD cells blank; both are held at fixed(0) without inventing variances.
    etalkel ~ 0.4225 # Table S1: omega_ke SD = 0.65 (RSE 29.00%), variance = 0.65^2 = 0.4225
    etarbase_gnb ~ fixed(0) # Table S1: SD cell blank (unreported in paper or supplement); set to 0
    etalkkill_gnb ~ fixed(0) # Table S1: SD cell blank (unreported in paper or supplement); set to 0

    # --- Residual error (Table S1) --------------------------------------------
    addSd_log_cfu <- 1.20; label("Additive residual error SD on log10 susceptible GNB count (log10 CFU/g)") # Table S1: sigma_inter,GNB = 1.20 log10 CFU/g (RSE 4.91%)
  })

  model({
    # 1. Individual parameters (Table S1)
    ka <- exp(lka)
    kel <- exp(lkel + cov_trt_cefotaxime_kel * TRT_CEFOTAXIME + etalkel)
    kgrow_gnb <- exp(lkgrow_gnb)
    gnb0_log10 <- rbase_gnb + etarbase_gnb
    kkill_gnb <- exp(lkkill_gnb + etalkkill_gnb)

    # 2. Dimensionless gut antibiotic exposure Cf(t) in [0, 1] (Eqs. 2-3, Text S1)
    if (time <= 0 || T_TRT <= 0) {
      cf <- 0
    } else if (time <= T_TRT) {
      cf <- (1 - exp(-ka * time)) / (1 - exp(-ka * T_TRT))
    } else {
      cf <- exp(-kel * (time - T_TRT))
    }

    # 3. Exact log10-transformed logistic growth with linear killing (Eq. 1, Fig. S1A)
    # By the chain rule, d(log10 N)/dt = (1/ln 10) * (1/N) * dN/dt =
    # (1/ln 10) * (kgrow_gnb * (1 - 10^(y - y0)) - gamma_gnb * cf).
    # Note: Text S1 wrote E*log(1 + Cf)*S, whereas Eq. 1, Table S1 caption, and
    # Fig. S1A use linear gamma_gnb * cf (validated to 0.01 log10 CFU/g vs Fig. S1A).
    inv_ln10 <- 1 / log(10)
    d/dt(bact_susceptible) <- inv_ln10 * (kgrow_gnb * (1 - 10^(bact_susceptible - gnb0_log10)) -
      kkill_gnb * cf)
    bact_susceptible(0) <- gnb0_log10

    # 4. Observation and additive residual error on log10 scale (Text S1, Table S1)
    log_cfu <- bact_susceptible
    log_cfu ~ add(addSd_log_cfu)
  })
}
