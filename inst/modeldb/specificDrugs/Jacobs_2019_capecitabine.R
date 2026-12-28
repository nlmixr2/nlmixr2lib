Jacobs_2019_capecitabine <- function() {
  description <- paste(
    "Population PK model for oral capecitabine and its four sequential",
    "metabolites 5'-DFCR (5'-deoxy-5-fluorocytidine), 5'-DFUR",
    "(5'-deoxy-5-fluorouridine), 5-FU (5-fluorouracil) and FBAL",
    "(alpha-fluoro-beta-alanine), fitted on a molar scale to 237 adult",
    "cancer patients pooled from seven Dutch studies (Jacobs 2019).",
    "Capecitabine absorption is a chain of a gut depot plus four transit",
    "compartments sharing one rate constant ktr, with between-subject and",
    "between-occasion variability on ktr and multiplicative effects of",
    "partial and of total gastrectomy. Capecitabine, 5'-DFCR and FBAL are",
    "two-compartment models; 5'-DFUR and 5-FU show flip-flop kinetics and",
    "carry only an elimination rate constant (apparent volume 1 L, so",
    "their concentration equals the compartment amount). The whole",
    "elimination of each species forms the next one. Covariates: DPYD*2A",
    "heterozygosity on the 5-FU -> FBAL rate constant, and age (power,",
    "centred on 57.5 years) and female sex on FBAL clearance. Occasions",
    "whose capecitabine peak fell at the first sample were fitted with a",
    "zero-order input straight into the capecitabine central compartment;",
    "dose those into `central` with an explicit `dur` (at most 1 h in the",
    "source simulations) instead of into `depot`."
  )
  reference <- paste(
    "Jacobs BAW, Deenen MJ, Joerger M, Rosing H, de Vries N, Meulendijks D,",
    "Cats A, Beijnen JH, Schellens JHM, Huitema ADR. Pharmacokinetics of",
    "capecitabine and four metabolites in a heterogeneous population of",
    "cancer patients: a comprehensive analysis. CPT Pharmacometrics Syst",
    "Pharmacol. 2019;8(12):940-950. doi:10.1002/psp4.12474"
  )
  vignette <- "Jacobs_2019_capecitabine"
  # first-order absorption through depot; zero-order input (explicit dur) into central.
  dosing <- c("depot", "central")
  units <- list(
    time = "h",
    dosing = "umol",
    concentration = "umol/L"
  )

  compartmentData <- list(
    depot = list(analyte = "capecitabine", units = "umol", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "capecitabine", units = "umol", specimen = "administration site", verified = TRUE),
    transit2 = list(analyte = "capecitabine", units = "umol", specimen = "administration site", verified = TRUE),
    transit3 = list(analyte = "capecitabine", units = "umol", specimen = "administration site", verified = TRUE),
    transit4 = list(analyte = "capecitabine", units = "umol", specimen = "administration site", verified = TRUE),
    central = list(analyte = "capecitabine", units = "umol", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "capecitabine", units = "umol", specimen = "plasma", verified = TRUE),
    central_dfcr = list(analyte = "5'-DFCR", units = "umol", specimen = "plasma", verified = TRUE),
    peripheral1_dfcr = list(analyte = "5'-DFCR", units = "umol", specimen = "plasma", verified = TRUE),
    central_dfur = list(analyte = "5'-DFUR", units = "umol", specimen = "plasma", verified = TRUE),
    central_5fu = list(analyte = "5-FU", units = "umol", specimen = "plasma", verified = TRUE),
    central_fbal = list(analyte = "FBAL", units = "umol", specimen = "plasma", verified = TRUE),
    peripheral1_fbal = list(analyte = "FBAL", units = "umol", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    PRIOR_GAST_PARTIAL = list(
      description = "Prior partial gastrectomy indicator: 1 = the patient underwent a partial gastrectomy before capecitabine treatment, 0 = otherwise (no gastrectomy, total gastrectomy, or esophagogastrectomy). Time-fixed per subject.",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Multiplicative effect on the transit rate constant ktr: ktr * 1.46^PRIOR_GAST_PARTIAL (Table 3). Mutually exclusive with PRIOR_GAST_TOTAL. Esophagogastrectomy was tested on ktr and not retained (Table S1), so those 15 patients take 0 on both indicators.",
      source_name = "Partial gastrectomy"
    ),
    PRIOR_GAST_TOTAL = list(
      description = "Prior total gastrectomy indicator: 1 = the patient underwent a total gastrectomy before capecitabine treatment, 0 = otherwise. Time-fixed per subject.",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Multiplicative effect on the transit rate constant ktr: ktr * 3.14^PRIOR_GAST_TOTAL (Table 3). Mutually exclusive with PRIOR_GAST_PARTIAL.",
      source_name = "Total gastrectomy"
    ),
    SNP_DPYD_RS3918290 = list(
      description = "DPYD*2A (c.1905+1G>A, rs3918290) carrier indicator: 1 = heterozygous carrier, 0 = wild type. Time-fixed per subject.",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Multiplicative effect on the 5-FU -> FBAL rate constant: k_fbal_form * 0.785^SNP_DPYD_RS3918290 (Table 3; a 21.5% reduction). All 21 carriers in the source were heterozygous; homozygous carriers were not studied.",
      source_name = "DPYD*2A"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on FBAL clearance, (AGE/57.5)^-0.97, centred on the mean age of the study population (Methods Eq. 3; Table 2 mean 57.5 years).",
      source_name = "age"
    ),
    SEXF = list(
      description = "Female sex indicator: 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Multiplicative effect on FBAL clearance: cl_fbal * 0.757^SEXF (Table 3 'Effect of gender female').",
      source_name = "gender"
    ),
    OCC = list(
      description = "Pharmacokinetic occasion index (1, 2 or 3) for the between-occasion variability on ktr.",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = "63 of 237 patients contributed two PK occasions and one patient (study 1) three; studies 3 and 4 sampled on treatment days 22 and 43. Records with OCC outside 1-3 carry no occasion effect.",
      source_name = "occasion"
    )
  )

  covariatesDataExcluded <- list(
    PRIOR_ESOPHAGOGAST = list(
      description = "Prior esophagogastrectomy indicator (15 of 237 patients).",
      units = "(binary)",
      type = "binary",
      notes = "Tested on ktr and not retained (Table S1)."
    ),
    SNP_CDA_RS2072671 = list(
      description = "CDA c.79A>C (rs2072671) genotype, heterozygous or homozygous variant.",
      units = "(binary)",
      type = "binary",
      notes = "Tested on 5'-DFCR clearance and not retained (Results 'Covariate model'; Table S1)."
    ),
    SNP_DPYD_RS67376798 = list(
      description = "DPYD c.2846A>T (rs67376798) heterozygous carrier indicator.",
      units = "(binary)",
      type = "binary",
      notes = "Tested on the 5-FU -> FBAL rate constant and not retained (Table S1)."
    ),
    SNP_DPYD_RS56038477 = list(
      description = "DPYD c.1236G>A (rs56038477, HapB3) heterozygous carrier indicator.",
      units = "(binary)",
      type = "binary",
      notes = "Tested on the 5-FU -> FBAL rate constant and not retained (Table S1)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 237L,
    n_studies = 7L,
    age_range = "27.8-77.8 years",
    age_mean = "57.5 years",
    sex_female_pct = 32.9,
    disease_state = "Adults with gastric, gastroesophageal-junction, esophageal, colorectal or anal cancer, plus a study of DPYD*2A carriers with various cancers, treated with capecitabine-based chemotherapy with or without radiotherapy.",
    dose_range = "Oral capecitabine single doses of 300-2600 mg (median 1650 mg), taken within 30 minutes after food.",
    regions = "The Netherlands (Netherlands Cancer Institute).",
    gastrectomy = "No gastrectomy 154 (65.0%), partial gastrectomy 44 (18.6%), total gastrectomy 24 (10.1%), esophagogastrectomy 15 (6.3%).",
    genotype = "DPYD*2A heterozygous 21 (8.9%); DPYD c.2846A>T heterozygous 11 (4.6%); DPYD c.1236G>A heterozygous 11 (4.6%); CDA c.79A>C heterozygous 62 (26.2%), homozygous 22 (9.3%).",
    n_observations = "8988 plasma concentrations of capecitabine, 5'-DFCR, 5'-DFUR, 5-FU and FBAL over 301 occasions.",
    notes = "Demographics from Jacobs 2019 Tables 1 and 2. NONMEM 7.3, FOCE with interaction."
  )

  ini({
    # Capecitabine absorption: gut depot + four transit compartments, all
    # leaving at ktr; mean transit time 5/ktr = 0.98 h (Results).
    lktr <- log(5.08)
    label("Transit rate constant ktr, no gastrectomy (1/h)") # Table 3: k tr 5.08 (RSE 8.7%)
    cov_prior_gast_partial_ktr <- 1.46
    label("Multiplier on ktr after partial gastrectomy (unitless)") # Table 3: Effect of partial gastrectomy 1.46 (RSE 16.0%)
    cov_prior_gast_total_ktr <- 3.14
    label("Multiplier on ktr after total gastrectomy (unitless)") # Table 3: Effect of total gastrectomy 3.14 (RSE 25.3%)

    # Capecitabine disposition; CLc/F is entirely formation of 5'-DFCR.
    lcl <- log(337)
    label("Capecitabine apparent clearance CLc/F (L/h)") # Table 3: CLc/F CAP 337 (RSE 5.3%)
    lvc <- log(207)
    label("Capecitabine apparent central volume Vc/F (L)") # Table 3: Vc/F CAP 207 (RSE 11.0%)
    lq <- log(15.8)
    label("Capecitabine apparent intercompartmental clearance Qp/F (L/h)") # Table 3: Qp/F CAP 15.8 (RSE 8.2%)
    lvp <- log(31.4)
    label("Capecitabine apparent peripheral volume Vp/F (L)") # Table 3: Vp/F CAP 31.4 (RSE 8.3%)

    # 5'-DFCR disposition; CLc/F dFCR is entirely formation of 5'-DFUR.
    lcl_dfcr <- log(148)
    label("5'-DFCR apparent clearance CLc/F (L/h)") # Table 3: CLc/F dFCR 148 (RSE 4.3%)
    lvc_dfcr <- log(20.5)
    label("5'-DFCR apparent central volume Vc/F (L)") # Table 3: Vc/F dFCR 20.5 (RSE 3.6%)
    lq_dfcr <- log(94.1)
    label("5'-DFCR apparent intercompartmental clearance Qp/F (L/h)") # Table 3: Qp/F dFCR 94.1 (RSE 6.4%)
    lvp_dfcr <- log(39)
    label("5'-DFCR apparent peripheral volume Vp/F (L)") # Table 3: Vp/F dFCR 39 (RSE 3.6%)

    # 5'-DFUR and 5-FU: flip-flop kinetics, volumes not estimable, only the
    # elimination rate constants estimated (Results). A 1 L volume makes the
    # concentration equal the compartment amount.
    lvc_dfur <- fixed(log(1))
    label("5'-DFUR apparent volume, not estimable (L)") # Results: volume estimates ran to a boundary near 0; only k estimated
    lvc_5fu <- fixed(log(1))
    label("5-FU apparent volume, not estimable (L)") # Results: volume estimates ran to a boundary near 0; only k estimated
    lk_5fu_form <- log(129)
    label("5'-DFUR -> 5-FU rate constant (1/h)") # Table 3: k dFUR>5-FU 129 (RSE 2.9%)
    lk_fbal_form <- log(777)
    label("5-FU -> FBAL rate constant, DPYD*2A wild type (1/h)") # Table 3: k 5-FU>FBAL 777 (RSE 3.6%)
    cov_snp_dpyd_rs3918290_k_fbal_form <- 0.785
    label("Multiplier on the 5-FU -> FBAL rate constant in DPYD*2A heterozygotes (unitless)") # Table 3: Effect of DPYD*2A heterozygous mutation 0.785 (RSE 11.2%)

    # FBAL disposition.
    lcl_fbal <- log(36.7)
    label("FBAL apparent clearance CLc/F, male aged 57.5 years (L/h)") # Table 3: CLc/F FBAL 36.7 (RSE 5.2%)
    cov_age_cl_fbal <- -0.97
    label("Power exponent of (AGE/57.5) on FBAL clearance (unitless)") # Table 3: Effect of age -0.97 (RSE 19.1%); Eq. 3
    cov_sexf_cl_fbal <- 0.757
    label("Multiplier on FBAL clearance in females (unitless)") # Table 3: Effect of gender female 0.757 (RSE 6.5%)
    lvc_fbal <- log(84.7)
    label("FBAL apparent central volume Vc/F (L)") # Table 3: Vc/F FBAL 84.7 (RSE 4.8%)
    lq_fbal <- log(11.7)
    label("FBAL apparent intercompartmental clearance Qp/F (L/h)") # Table 3: Qp/F FBAL 11.7 (RSE 11.7%)
    lvp_fbal <- log(39)
    label("FBAL apparent peripheral volume Vp/F (L)") # Table 3: Vp/F FBAL 39 (RSE 33.3%)

    # Between-subject variability, %CV converted with omega^2 = log(1 + CV^2).
    etalktr ~ 0.313678 # Table 3: BSV k tr 60.7% CV
    etalcl + etalvc ~ c(
      0.285649,
      0.284648,
      1.009796
    ) # Table 3: BSV CLc/F CAP 57.5% CV, Vc/F CAP 132.1% CV, correlation 0.53
    etalcl_dfcr ~ 0.200359 # Table 3: BSV CLc/F dFCR 47.1% CV
    etalk_5fu_form + etalk_fbal_form ~ c(
      0.106966,
      0.082135,
      0.158904
    ) # Table 3: BSV k dFUR>5-FU 33.6% CV, k 5-FU>FBAL 41.5% CV, correlation 0.63
    etalcl_fbal ~ 0.099238 # Table 3: BSV CLc/F FBAL 32.3% CV
    # Table 3 labels this row Vp/F FBAL but the Results text places it on
    # Vc/F FBAL; only the Vc reading reproduces the Figure S4b FBAL bands.
    etalvc_fbal ~ 0.197283 # Table 3: BSV 46.7% CV (row 'Vp/F FBAL'); Results: BSV on Vc/F FBAL

    # Between-occasion variability on ktr, 57.4% CV; occasions 2-3 share the variance.
    etaiov_ktr_1 ~ 0.284785 # Table 3: BOV k tr 57.4% CV
    etaiov_ktr_2 ~ fixed(0.284785) # same variance as occasion 1
    etaiov_ktr_3 ~ fixed(0.284785) # same variance as occasion 1

    # Residual error: proportional estimated; additive SD fixed to LLoQ/2 of
    # assay 2 (the assay for most samples), converted from nmol/L to umol/L.
    propSd <- 0.576
    label("Capecitabine proportional residual SD (fraction)") # Table 3: Proportional RUV capecitabine 57.6% CV
    addSd <- fixed(0.0695)
    label("Capecitabine additive residual SD (umol/L)") # Methods: LLoQ assay 2 139 nmol/L, additive SD = LLoQ/2
    propSd_dfcr <- 0.405
    label("5'-DFCR proportional residual SD (fraction)") # Table 3: Proportional RUV dFCR 40.5% CV
    addSd_dfcr <- fixed(0.102)
    label("5'-DFCR additive residual SD (umol/L)") # Methods: LLoQ assay 2 204 nmol/L, additive SD = LLoQ/2
    propSd_dfur <- 0.427
    label("5'-DFUR proportional residual SD (fraction)") # Table 3: Proportional RUV dFUR 42.7% CV
    addSd_dfur <- fixed(0.1015)
    label("5'-DFUR additive residual SD (umol/L)") # Methods: LLoQ assay 2 203 nmol/L, additive SD = LLoQ/2
    propSd_5fu <- 0.377
    label("5-FU proportional residual SD (fraction)") # Table 3: Proportional RUV 5-FU 37.7% CV
    addSd_5fu <- fixed(0.192)
    label("5-FU additive residual SD (umol/L)") # Methods: LLoQ 384 nmol/L, additive SD = LLoQ/2
    propSd_fbal <- 0.304
    label("FBAL proportional residual SD (fraction)") # Table 3: Proportional RUV FBAL 30.4% CV
    addSd_fbal <- fixed(0.2335)
    label("FBAL additive residual SD (umol/L)") # Methods: LLoQ 467 nmol/L, additive SD = LLoQ/2
  })

  model({
    # Occasion indicators for the between-occasion variability on ktr.
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    iov_ktr <- oc1 * etaiov_ktr_1 + oc2 * etaiov_ktr_2 + oc3 * etaiov_ktr_3

    ktr <- exp(lktr + etalktr + iov_ktr) *
      cov_prior_gast_partial_ktr^PRIOR_GAST_PARTIAL *
      cov_prior_gast_total_ktr^PRIOR_GAST_TOTAL

    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp)

    cl_dfcr <- exp(lcl_dfcr + etalcl_dfcr)
    vc_dfcr <- exp(lvc_dfcr)
    q_dfcr <- exp(lq_dfcr)
    vp_dfcr <- exp(lvp_dfcr)

    vc_dfur <- exp(lvc_dfur)
    vc_5fu <- exp(lvc_5fu)
    k_5fu_form <- exp(lk_5fu_form + etalk_5fu_form)
    k_fbal_form <- exp(lk_fbal_form + etalk_fbal_form) *
      cov_snp_dpyd_rs3918290_k_fbal_form^SNP_DPYD_RS3918290

    cl_fbal <- exp(lcl_fbal + etalcl_fbal) *
      (AGE / 57.5)^cov_age_cl_fbal *
      cov_sexf_cl_fbal^SEXF
    vc_fbal <- exp(lvc_fbal + etalvc_fbal)
    q_fbal <- exp(lq_fbal)
    vp_fbal <- exp(lvp_fbal)

    d/dt(depot) <- -ktr * depot
    d/dt(transit1) <- ktr * depot - ktr * transit1
    d/dt(transit2) <- ktr * transit1 - ktr * transit2
    d/dt(transit3) <- ktr * transit2 - ktr * transit3
    d/dt(transit4) <- ktr * transit3 - ktr * transit4
    d/dt(central) <- ktr * transit4 - cl / vc * central -
      q / vc * central + q / vp * peripheral1
    d/dt(peripheral1) <- q / vc * central - q / vp * peripheral1

    d/dt(central_dfcr) <- cl / vc * central - cl_dfcr / vc_dfcr * central_dfcr -
      q_dfcr / vc_dfcr * central_dfcr + q_dfcr / vp_dfcr * peripheral1_dfcr
    d/dt(peripheral1_dfcr) <- q_dfcr / vc_dfcr * central_dfcr -
      q_dfcr / vp_dfcr * peripheral1_dfcr

    d/dt(central_dfur) <- cl_dfcr / vc_dfcr * central_dfcr - k_5fu_form * central_dfur
    d/dt(central_5fu) <- k_5fu_form * central_dfur - k_fbal_form * central_5fu

    d/dt(central_fbal) <- k_fbal_form * central_5fu - cl_fbal / vc_fbal * central_fbal -
      q_fbal / vc_fbal * central_fbal + q_fbal / vp_fbal * peripheral1_fbal
    d/dt(peripheral1_fbal) <- q_fbal / vc_fbal * central_fbal -
      q_fbal / vp_fbal * peripheral1_fbal

    Cc <- central / vc
    Cc_dfcr <- central_dfcr / vc_dfcr
    Cc_dfur <- central_dfur / vc_dfur
    Cc_5fu <- central_5fu / vc_5fu
    Cc_fbal <- central_fbal / vc_fbal

    Cc ~ add(addSd) + prop(propSd)
    Cc_dfcr ~ add(addSd_dfcr) + prop(propSd_dfcr)
    Cc_dfur ~ add(addSd_dfur) + prop(propSd_dfur)
    Cc_5fu ~ add(addSd_5fu) + prop(propSd_5fu)
    Cc_fbal ~ add(addSd_fbal) + prop(propSd_fbal)
  })
}
