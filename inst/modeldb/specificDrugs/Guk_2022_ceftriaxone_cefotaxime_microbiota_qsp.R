Guk_2022_ceftriaxone_cefotaxime_microbiota_qsp <- function() {
  description <- paste(
    "QSP. Stage 2 seven-family gut microbiota generalized Lotka-Volterra",
    "ecological model following 3-day intravenous ceftriaxone (1 g q24h) or",
    "cefotaxime (1 g q8h) in healthy adults (CEREMI trial, Guk 2022). Models",
    "absolute fecal abundances of the seven bacterial families significantly",
    "perturbed by antibiotic exposure (Akkermansiaceae, Bifidobacteriaceae,",
    "Eggerthellaceae, Lachnospiraceae, Peptostreptococcaceae, Tannerellaceae,",
    "and Veillonellaceae), integrated identically in log10(CFU/g) space via",
    "the chain rule to guarantee positivity and eliminate linear-space stiffness,",
    "with five stepwise-selected ecological interactions (Lac -> Egg +0.8,",
    "Pep -> Egg +16.3, Egg -> Akk +9.8 stimulation; Bif -> Egg -4.3,",
    "Bif -> Tan -0.4 inhibition, x10^-9 g/(CFU*day)) and family-specific",
    "linear antibiotic killing driven by the Stage 1 dimensionless gut",
    "exposure profile Cf(t) (ka, kel, TRT_CEFOTAXIME effect, and etalkel",
    "carried from Guk_2022_ceftriaxone_cefotaxime_gnb_qsp). Outputs are",
    "log10(CFU/g) per family with additive residual error."
  )
  reference <- paste(
    "Guk J, Bridier-Nahmias A, Magnan M, Grall N, Duval X, Clermont O,",
    "Ruppe E, d'Humieres C, Tenaillon O, Denamur E, Mentre F, Guedj J,",
    "Burdet C. Modeling the bacterial dynamics in the gut microbiota",
    "following an antibiotic-induced perturbation.",
    "CPT Pharmacometrics Syst Pharmacol. 2022;11(7):906-918.",
    "doi:10.1002/psp4.12806. PMID: 35583200. PMCID: PMC9286716.",
    "Equations: Eqs. 2-5 (main text) and Supporting Information S1 Text S2;",
    "ecological parameter estimates: Table 1 (with omega_gamma placement",
    "cross-checked against Table S4 and Table 2); Stage 1 gut-exposure PK",
    "parameters: Supporting Information S1 Table S1; validation: Figures 2-4,",
    "Table 2, and Figure S4."
  )
  vignette <- "Guk_2022_ceftriaxone_cefotaxime_microbiota"
  paper_specific_parameters <- c(
    "lkself_limitation_akk",
    "lkself_limitation_bif",
    "lkself_limitation_egg",
    "lkself_limitation_lac",
    "lkself_limitation_pep",
    "lkself_limitation_tan",
    "lkself_limitation_vei",
    "kinteraction_lac_egg",
    "kinteraction_bif_egg",
    "kinteraction_bif_tan",
    "kinteraction_pep_egg",
    "kinteraction_egg_akk"
  )

  units <- list(
    time = "day",
    dosing = "not applicable",
    concentration = "log10 CFU/g"
  )

  # Seven gut-microbiota taxonomic family log10-abundance states (log10 CFU/g).
  paper_specific_compartments <- c(
    "bact_akkermansiaceae",
    "bact_bifidobacteriaceae",
    "bact_eggerthellaceae",
    "bact_lachnospiraceae",
    "bact_peptostreptococcaceae",
    "bact_tannerellaceae",
    "bact_veillonellaceae"
  )

  covariateData <- list(
    TRT_CEFOTAXIME = list(
      description = "Cefotaxime treatment-arm indicator (1 = cefotaxime 1 g IV q8h x 3 days; 0 = ceftriaxone 1 g IV q24h x 3 days)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 = ceftriaxone",
      notes = paste(
        "Time-fixed subject-level arm indicator inherited from Stage 1",
        "(Guk_2022_ceftriaxone_cefotaxime_gnb_qsp). Shifts gut antibiotic",
        "elimination rate kel from 0.21/day (ceftriaxone) to 1.01/day",
        "(cefotaxime) via exp(1.57 * TRT_CEFOTAXIME)."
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
        "over 3 days give T_TRT = 2.0208 day for ceftriaxone (1 g q24h at",
        "0, 24, 48 h) and T_TRT = 2.6875 day for cefotaxime (1 g q8h at",
        "0..64 h). Setting T_TRT = 0 disables antibiotic exposure for",
        "drug-free steady-state and perturbation-recovery checks."
      ),
      source_name = "Tend"
    )
  )

  compartmentData <- list(
    bact_akkermansiaceae = list(
      analyte = "Akkermansiaceae log10 fecal bacterial abundance",
      units = "log10 CFU/g",
      specimen = "faeces",
      verified = TRUE
    ),
    bact_bifidobacteriaceae = list(
      analyte = "Bifidobacteriaceae log10 fecal bacterial abundance",
      units = "log10 CFU/g",
      specimen = "faeces",
      verified = TRUE
    ),
    bact_eggerthellaceae = list(
      analyte = "Eggerthellaceae log10 fecal bacterial abundance",
      units = "log10 CFU/g",
      specimen = "faeces",
      verified = TRUE
    ),
    bact_lachnospiraceae = list(
      analyte = "Lachnospiraceae log10 fecal bacterial abundance",
      units = "log10 CFU/g",
      specimen = "faeces",
      verified = TRUE
    ),
    bact_peptostreptococcaceae = list(
      analyte = "Peptostreptococcaceae log10 fecal bacterial abundance",
      units = "log10 CFU/g",
      specimen = "faeces",
      verified = TRUE
    ),
    bact_tannerellaceae = list(
      analyte = "Tannerellaceae log10 fecal bacterial abundance",
      units = "log10 CFU/g",
      specimen = "faeces",
      verified = TRUE
    ),
    bact_veillonellaceae = list(
      analyte = "Veillonellaceae log10 fecal bacterial abundance",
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
      "Fecal samples at days -15, -1, 4, 7, 10, 30, and 180 were analyzed by",
      "16S rRNA V4 gene profiling (Illumina MiSeq) multiplied by total fecal",
      "bacterial counts from SYBR Green I flow cytometry (BD LSRFortessa) to",
      "obtain absolute family abundances in log10 CFU/g (Methods pp. 907-908).",
      "Of 116 detected families, 15 had >1% prevalence in >=8 subjects and 7",
      "showed statistically significant day 0-30 AUC perturbation (Table S2)."
    )
  )

  ini({
    # --- Stage 1 gut antibiotic exposure PK (inherited from Table S1) ---------
    lka <- fixed(log(0.99)); label("Apparent first-order gut antibiotic absorption rate constant; taken from Stage 1 (1/day)") # Table S1: ka = 0.99 /day (regressor in Stage 2 Text S2)
    lkel <- fixed(log(0.21)); label("Apparent first-order gut antibiotic elimination rate constant, ceftriaxone reference; taken from Stage 1 (1/day)") # Table S1: ke = 0.21 /day (regressor in Stage 2 Text S2)
    cov_trt_cefotaxime_kel <- fixed(1.57); label("Log-ratio effect of cefotaxime vs ceftriaxone on gut elimination rate; taken from Stage 1 (unitless)") # Table S1: beta_{ke,CTX} = 1.57 (regressor in Stage 2 Text S2)

    # --- Baseline family abundances N0 (Table 1, log10 CFU/g) -----------------
    rbase_akk <- 8.97; label("Baseline fecal abundance of Akkermansiaceae (log10 CFU/g)") # Table 1: Akk. N0 = 8.97 (RSE 1.42%)
    rbase_bif <- 9.54; label("Baseline fecal abundance of Bifidobacteriaceae (log10 CFU/g)") # Table 1: Bif. N0 = 9.54 (RSE 0.68%)
    rbase_egg <- 9.08; label("Baseline fecal abundance of Eggerthellaceae (log10 CFU/g)") # Table 1: Egg. N0 = 9.08 (RSE 0.99%)
    rbase_lac <- 10.50; label("Baseline fecal abundance of Lachnospiraceae (log10 CFU/g)") # Table 1: Lac. N0 = 10.50 (RSE 0.43%)
    rbase_pep <- 8.97; label("Baseline fecal abundance of Peptostreptococcaceae (log10 CFU/g)") # Table 1: Pep. N0 = 8.97 (RSE 0.83%)
    rbase_tan <- 9.16; label("Baseline fecal abundance of Tannerellaceae (log10 CFU/g)") # Table 1: Tan. N0 = 9.16 (RSE 1.34%)
    rbase_vei <- 9.86; label("Baseline fecal abundance of Veillonellaceae (log10 CFU/g)") # Table 1: Vei. N0 = 9.86 (RSE 0.64%)

    # --- Intraspecific self-regulation mu_kk (Table 1, x10^-9 g/(CFU*day)) ----
    # Evaluated against u_k = 10^(y_k - 9) (in 10^9 CFU/g), so the tabulated
    # coefficient in 1e-9 g/(CFU*day) multiplies u_k directly to yield 1/day.
    lkself_limitation_akk <- log(5.31); label("Intraspecific density-dependence rate of Akkermansiaceae (1e-9 g/(CFU*day))") # Table 1: Akk. mu_kk = 5.31e-9 (RSE 32.4%)
    lkself_limitation_bif <- log(0.18); label("Intraspecific density-dependence rate of Bifidobacteriaceae (1e-9 g/(CFU*day))") # Table 1: Bif. mu_kk = 0.18e-9 (RSE 21.1%)
    lkself_limitation_egg <- log(18.4); label("Intraspecific density-dependence rate of Eggerthellaceae (1e-9 g/(CFU*day))") # Table 1: Egg. mu_kk = 18.4e-9 (RSE 38.2%)
    lkself_limitation_lac <- log(3.55); label("Intraspecific density-dependence rate of Lachnospiraceae (1e-9 g/(CFU*day))") # Table 1: Lac. mu_kk = 3.55e-9 (RSE 37.5%)
    lkself_limitation_pep <- log(0.60); label("Intraspecific density-dependence rate of Peptostreptococcaceae (1e-9 g/(CFU*day))") # Table 1: Pep. mu_kk = 0.60e-9 (RSE 24.0%)
    lkself_limitation_tan <- log(0.06); label("Intraspecific density-dependence rate of Tannerellaceae (1e-9 g/(CFU*day))") # Table 1: Tan. mu_kk = 0.06e-9 (RSE 66.6%)
    lkself_limitation_vei <- log(0.27); label("Intraspecific density-dependence rate of Veillonellaceae (1e-9 g/(CFU*day))") # Table 1: Vei. mu_kk = 0.27e-9 (RSE 21.1%)

    # --- Antibiotic killing rates gamma_k (Table 1, 1/day) --------------------
    lkkill_akk <- log(1.88); label("Antibiotic killing rate constant on Akkermansiaceae (1/day)") # Table 1: Akk. gamma = 1.88 /day (RSE 34.9%)
    lkkill_bif <- log(1.07); label("Antibiotic killing rate constant on Bifidobacteriaceae (1/day)") # Table 1: Bif. gamma = 1.07 /day (RSE 16.8%)
    lkkill_egg <- log(1.32); label("Antibiotic killing rate constant on Eggerthellaceae (1/day)") # Table 1: Egg. gamma = 1.32 /day (RSE 263%)
    lkkill_lac <- log(26.2); label("Antibiotic killing rate constant on Lachnospiraceae (1/day)") # Table 1: Lac. gamma = 26.2 /day (RSE 26.8%)
    lkkill_pep <- log(1.05); label("Antibiotic killing rate constant on Peptostreptococcaceae (1/day)") # Table 1: Pep. gamma = 1.05 /day (RSE 14.8%)
    lkkill_tan <- log(2.63); label("Antibiotic killing rate constant on Tannerellaceae (1/day)") # Table 1: Tan. gamma = 2.63 /day (RSE 11.2%)
    lkkill_vei <- log(1.42); label("Antibiotic killing rate constant on Veillonellaceae (1/day)") # Table 1: Vei. gamma = 1.42 /day (RSE 26.8%)

    # --- Pairwise ecological interactions mu_{k',k} (Table 1, x10^-9 g/(CFU*day)) ---
    # Positive values stimulate growth of the target family; negative inhibit.
    kinteraction_lac_egg <- 0.8; label("Stimulatory interaction of Lachnospiraceae on Eggerthellaceae (1e-9 g/(CFU*day))") # Table 1: mu_{Lac.,Egg.} = +0.8e-9 (RSE 42.1%, p < 0.0001)
    kinteraction_bif_egg <- -4.3; label("Inhibitory interaction of Bifidobacteriaceae on Eggerthellaceae (1e-9 g/(CFU*day))") # Table 1: mu_{Bif.,Egg.} = -4.3e-9 (RSE 31.5%, p < 0.0001)
    kinteraction_bif_tan <- -0.4; label("Inhibitory interaction of Bifidobacteriaceae on Tannerellaceae (1e-9 g/(CFU*day))") # Table 1: mu_{Bif.,Tan.} = -0.4e-9 (RSE 25.6%, p < 0.0001)
    kinteraction_pep_egg <- 16.3; label("Stimulatory interaction of Peptostreptococcaceae on Eggerthellaceae (1e-9 g/(CFU*day))") # Table 1: mu_{Pep.,Egg.} = +16.3e-9 (RSE 40.2%, p < 0.0001)
    kinteraction_egg_akk <- 9.8; label("Stimulatory interaction of Eggerthellaceae on Akkermansiaceae (1e-9 g/(CFU*day))") # Table 1: mu_{Egg.,Akk.} = +9.8e-9 (RSE 31.5%, p < 0.0001)

    # --- Inter-individual variability (Table S1 & Table 1; variances = SD^2) --
    etalkel ~ fixed(0.4225) # Table S1: omega_ke SD = 0.65 (RSE 29.00%), variance = 0.65^2; inherited from Stage 1

    # Baseline abundance IIV (additive Normal on log10 CFU/g -> 10^eta on CFU/g)
    etarbase_akk ~ 0.3249 # Table 1: Akk. omega_N0 SD = 0.57 (RSE 16.1%), variance = 0.57^2
    etarbase_bif ~ 0.0225 # Table 1: Bif. omega_N0 SD = 0.15 (RSE 21.4%), variance = 0.15^2
    etarbase_egg ~ 0.1521 # Table 1: Egg. omega_N0 SD = 0.39 (RSE 16.8%), variance = 0.39^2
    etarbase_lac ~ 0.0361 # Table 1: Lac. omega_N0 SD = 0.19 (RSE 18.0%), variance = 0.19^2
    etarbase_pep ~ 0.0729 # Table 1: Pep. omega_N0 SD = 0.27 (RSE 18.6%), variance = 0.27^2
    etarbase_tan ~ 0.1849 # Table 1: Tan. omega_N0 SD = 0.43 (RSE 21.2%), variance = 0.43^2
    etarbase_vei ~ 0.0676 # Table 1: Vei. omega_N0 SD = 0.26 (RSE 17.8%), variance = 0.26^2

    # Intraspecific self-regulation IIV (exponential random effects)
    etalkself_limitation_akk ~ 0.2116 # Table 1: Akk. omega_mukk SD = 0.46 (RSE 44.8%), variance = 0.46^2
    etalkself_limitation_bif ~ 0.0484 # Table 1: Bif. omega_mukk SD = 0.22 (RSE 35.0%), variance = 0.22^2
    etalkself_limitation_egg ~ 0.3136 # Table 1: Egg. omega_mukk SD = 0.56 (RSE 37.8%), variance = 0.56^2
    etalkself_limitation_lac ~ 0.5041 # Table 1: Lac. omega_mukk SD = 0.71 (RSE 29.5%), variance = 0.71^2
    etalkself_limitation_pep ~ 0.3025 # Table 1: Pep. omega_mukk SD = 0.55 (RSE 32.9%), variance = 0.55^2
    etalkself_limitation_tan ~ 0.6084 # Table 1: Tan. omega_mukk SD = 0.78 (RSE 122%), variance = 0.78^2
    etalkself_limitation_vei ~ 0.0961 # Table 1: Vei. omega_mukk SD = 0.31 (RSE 84.4%), variance = 0.31^2

    # Antibiotic killing-rate IIV (Table 1 cross-checked against Table S4 and Table 2)
    # Table S4 EBEs show Lachnospiraceae has zero IIV (26.2 [26.2; 26.2]) while
    # Veillonellaceae carries the 0.85 SD IIV (1.6 [0.4; 7.2]) printed in the
    # adjacent Lac. column of Table 1; Peptostreptococcaceae carries SD = 0.35.
    etalkkill_pep ~ 0.1225 # Table 1: Pep. omega_gamma SD = 0.35 (RSE 36.0%), variance = 0.35^2
    etalkkill_vei ~ 0.7225 # Table 1 omega_gamma SD = 0.85 (RSE 23.6%), variance = 0.85^2; assigned to Vei. per Table S4 EBEs and Table 2

    # --- Additive residual error SDs on log10 CFU/g (Table 1) -----------------
    addSd_log10_akk <- 0.34; label("Additive residual error SD for Akkermansiaceae (log10 CFU/g)") # Table 1: Akk. sigma_inter,N = 0.34 (RSE 7.53%)
    addSd_log10_bif <- 0.55; label("Additive residual error SD for Bifidobacteriaceae (log10 CFU/g)") # Table 1: Bif. sigma_inter,N = 0.55 (RSE 6.20%)
    addSd_log10_egg <- 0.35; label("Additive residual error SD for Eggerthellaceae (log10 CFU/g)") # Table 1: Egg. sigma_inter,N = 0.35 (RSE 6.85%)
    addSd_log10_lac <- 0.23; label("Additive residual error SD for Lachnospiraceae (log10 CFU/g)") # Table 1: Lac. sigma_inter,N = 0.23 (RSE 6.45%)
    addSd_log10_pep <- 0.44; label("Additive residual error SD for Peptostreptococcaceae (log10 CFU/g)") # Table 1: Pep. sigma_inter,N = 0.44 (RSE 6.66%)
    addSd_log10_tan <- 0.69; label("Additive residual error SD for Tannerellaceae (log10 CFU/g)") # Table 1: Tan. sigma_inter,N = 0.69 (RSE 6.95%)
    addSd_log10_vei <- 0.28; label("Additive residual error SD for Veillonellaceae (log10 CFU/g)") # Table 1: Vei. sigma_inter,N = 0.28 (RSE 7.01%)
  })

  model({
    # 1. Stage 1 gut antibiotic exposure PK (Eqs. 2-3, Table S1)
    ka <- exp(lka)
    kel <- exp(lkel + cov_trt_cefotaxime_kel * TRT_CEFOTAXIME + etalkel)

    if (time <= 0 || T_TRT <= 0) {
      cf <- 0
    } else if (time <= T_TRT) {
      cf <- (1 - exp(-ka * time)) / (1 - exp(-ka * T_TRT))
    } else {
      cf <- exp(-kel * (time - T_TRT))
    }

    # 2. Individual baseline abundances: log10 (y0_k) and 10^9 CFU/g (u0_k)
    y0_akk <- rbase_akk + etarbase_akk
    y0_bif <- rbase_bif + etarbase_bif
    y0_egg <- rbase_egg + etarbase_egg
    y0_lac <- rbase_lac + etarbase_lac
    y0_pep <- rbase_pep + etarbase_pep
    y0_tan <- rbase_tan + etarbase_tan
    y0_vei <- rbase_vei + etarbase_vei

    u0_akk <- 10^(y0_akk - 9)
    u0_bif <- 10^(y0_bif - 9)
    u0_egg <- 10^(y0_egg - 9)
    u0_lac <- 10^(y0_lac - 9)
    u0_pep <- 10^(y0_pep - 9)
    u0_tan <- 10^(y0_tan - 9)
    u0_vei <- 10^(y0_vei - 9)

    # 3. Individual intraspecific density-dependence rates (1e-9 g/(CFU*day))
    kself_limitation_akk <- exp(lkself_limitation_akk + etalkself_limitation_akk)
    kself_limitation_bif <- exp(lkself_limitation_bif + etalkself_limitation_bif)
    kself_limitation_egg <- exp(lkself_limitation_egg + etalkself_limitation_egg)
    kself_limitation_lac <- exp(lkself_limitation_lac + etalkself_limitation_lac)
    kself_limitation_pep <- exp(lkself_limitation_pep + etalkself_limitation_pep)
    kself_limitation_tan <- exp(lkself_limitation_tan + etalkself_limitation_tan)
    kself_limitation_vei <- exp(lkself_limitation_vei + etalkself_limitation_vei)

    # 4. Individual antibiotic killing rates (1/day)
    kkill_akk <- exp(lkkill_akk)
    kkill_bif <- exp(lkkill_bif)
    kkill_egg <- exp(lkkill_egg)
    kkill_lac <- exp(lkkill_lac)
    kkill_pep <- exp(lkkill_pep + etalkkill_pep)
    kkill_tan <- exp(lkkill_tan)
    kkill_vei <- exp(lkkill_vei + etalkkill_vei)

    # 5. Pre-treatment steady-state intrinsic growth rates alpha_k (Eq. 5, Text S2)
    alpha_akk <- kself_limitation_akk * u0_akk - kinteraction_egg_akk * u0_egg
    alpha_bif <- kself_limitation_bif * u0_bif
    alpha_egg <- kself_limitation_egg * u0_egg - kinteraction_lac_egg * u0_lac - kinteraction_bif_egg * u0_bif - kinteraction_pep_egg * u0_pep
    alpha_lac <- kself_limitation_lac * u0_lac
    alpha_pep <- kself_limitation_pep * u0_pep
    alpha_tan <- kself_limitation_tan * u0_tan - kinteraction_bif_tan * u0_bif
    alpha_vei <- kself_limitation_vei * u0_vei

    # 6. Current abundances in 10^9 CFU/g (strictly positive via log10 states)
    u_akk <- 10^(bact_akkermansiaceae - 9)
    u_bif <- 10^(bact_bifidobacteriaceae - 9)
    u_egg <- 10^(bact_eggerthellaceae - 9)
    u_lac <- 10^(bact_lachnospiraceae - 9)
    u_pep <- 10^(bact_peptostreptococcaceae - 9)
    u_tan <- 10^(bact_tannerellaceae - 9)
    u_vei <- 10^(bact_veillonellaceae - 9)

    # 7. Exact log10-space Generalized Lotka-Volterra ODEs (Eq. 4, Table 1, Text S2)
    # Chain rule: d(log10 N_k)/dt = (1/ln 10) * (1/N_k) * dN_k/dt.
    inv_ln10 <- 1 / log(10)
    d/dt(bact_akkermansiaceae) <- inv_ln10 * (alpha_akk - kself_limitation_akk * u_akk +
      kinteraction_egg_akk * u_egg - kkill_akk * cf)
    d/dt(bact_bifidobacteriaceae) <- inv_ln10 * (alpha_bif - kself_limitation_bif * u_bif -
      kkill_bif * cf)
    d/dt(bact_eggerthellaceae) <- inv_ln10 * (alpha_egg - kself_limitation_egg * u_egg +
      kinteraction_lac_egg * u_lac + kinteraction_bif_egg * u_bif + kinteraction_pep_egg * u_pep -
      kkill_egg * cf)
    d/dt(bact_lachnospiraceae) <- inv_ln10 * (alpha_lac - kself_limitation_lac * u_lac -
      kkill_lac * cf)
    d/dt(bact_peptostreptococcaceae) <- inv_ln10 * (alpha_pep - kself_limitation_pep * u_pep -
      kkill_pep * cf)
    d/dt(bact_tannerellaceae) <- inv_ln10 * (alpha_tan - kself_limitation_tan * u_tan +
      kinteraction_bif_tan * u_bif - kkill_tan * cf)
    d/dt(bact_veillonellaceae) <- inv_ln10 * (alpha_vei - kself_limitation_vei * u_vei -
      kkill_vei * cf)

    # 8. Baseline steady-state initial conditions (log10 CFU/g)
    bact_akkermansiaceae(0) <- y0_akk
    bact_bifidobacteriaceae(0) <- y0_bif
    bact_eggerthellaceae(0) <- y0_egg
    bact_lachnospiraceae(0) <- y0_lac
    bact_peptostreptococcaceae(0) <- y0_pep
    bact_tannerellaceae(0) <- y0_tan
    bact_veillonellaceae(0) <- y0_vei

    # 9. Observations in log10(CFU/g) and additive residual error (Text S2, Table 1)
    log10_akk <- bact_akkermansiaceae
    log10_bif <- bact_bifidobacteriaceae
    log10_egg <- bact_eggerthellaceae
    log10_lac <- bact_lachnospiraceae
    log10_pep <- bact_peptostreptococcaceae
    log10_tan <- bact_tannerellaceae
    log10_vei <- bact_veillonellaceae

    log10_akk ~ add(addSd_log10_akk)
    log10_bif ~ add(addSd_log10_bif)
    log10_egg ~ add(addSd_log10_egg)
    log10_lac ~ add(addSd_log10_lac)
    log10_pep ~ add(addSd_log10_pep)
    log10_tan ~ add(addSd_log10_tan)
    log10_vei ~ add(addSd_log10_vei)
  })
}
