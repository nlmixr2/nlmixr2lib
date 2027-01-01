Jamois_2019_obinutuzumab_pfs <- function() {
  description <- paste0(
    "Cox proportional-hazards exposure-efficacy model for ",
    "PROGRESSION-FREE SURVIVAL in adults with previously untreated ",
    "advanced follicular lymphoma treated with obinutuzumab plus ",
    "chemotherapy (bendamustine, CHOP or CVP) in the phase III GALLIUM ",
    "study (Jamois 2019, n = 401: 212 on G-Benda and 189 on G-CHOP/CVP ",
    "who received more than half of the planned induction doses). The ",
    "linear predictor is log(0.18) * CONMED_BENDAMUSTINE - 0.00325 * ",
    "(1 - CONMED_BENDAMUSTINE) * CAV + 3.16e-5 * TUMSZ + log(0.39) * ",
    "SNP_FCGR2B_RS1050501_HET, where CAV is the individual mean ",
    "obinutuzumab serum concentration over induction (CmeanIND, ug/mL; ",
    "exposure effect acts only in G-CHOP/CVP) and TUMSZ is baseline ",
    "tumour burden (SPD, mm^2); the two continuous slopes are back-solved ",
    "from the printed Figure 5 hazard ratios, and the bendamustine ",
    "contrast (0.18) is read at CmeanIND = 0 (yielding HR 0.72 versus ",
    "G-CHOP/CVP at its 425 ug/mL reference). Outputs lhr and hr. NO ",
    "BASELINE HAZARD IS ENCODED: the Cox fit leaves it nonparametric and ",
    "the paper does not print it. There is no PK layer, no ODE, no dose, ",
    "no between-subject variability and no residual error; CAV derives ",
    "from the companion population PK model Jamois_2019_obinutuzumab."
  )
  reference <- paste(
    "Jamois C, Gibiansky E, Gibiansky L, Buchheit V, Sahin D, Cartron G,",
    "Marcus R, Hiddemann W, Seymour JF, Strefford JC, Hargreaves CE,",
    "Meneses-Lorente G, Frey N, Fingerle-Rowson G. Role of obinutuzumab",
    "exposure on clinical outcome of follicular lymphoma treated with",
    "first-line immunochemotherapy. Br J Clin Pharmacol.",
    "2019;85(7):1495-1506. doi:10.1111/bcp.13920. Hazard ratios from",
    "Figure 5 (final multivariate Cox proportional-hazards model for PFS);",
    "individual CmeanIND derives from modellib('Jamois_2019_obinutuzumab').",
    sep = " "
  )
  vignette <- "Jamois_2019_obinutuzumab"
  units <- list(
    time = "n/a (semiparametric Cox relative hazard; the baseline hazard and therefore the time scale are unspecified by the fit)",
    dosing = "n/a (no dose events; exposure enters as the CAV covariate column)",
    concentration = "hr (relative hazard of disease progression, relapse or death, unitless; also lhr, the log relative hazard)"
  )

  covariateData <- list(
    CONMED_BENDAMUSTINE = list(
      description = "Concomitant bendamustine chemotherapy backbone indicator (1 = G-Benda, 0 = G-CHOP or G-CVP)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (CHOP or CVP chemotherapy backbone, n = 189; Figure 5 'Bendamustine Yes : No', n = 212 : 189)",
      notes = "Because the exposure slope acts only in CHOP/CVP through (1 - CONMED_BENDAMUSTINE) * CAV with uncentred CAV, exp(cov_conmed_bendamustine_haz) = 0.18 is the G-Benda versus G-CHOP/CVP hazard ratio at CAV = 0; at the Figure 5 CHOP/CVP reference CAV = 425 ug/mL, the implied G-Benda versus G-CHOP/CVP hazard ratio is 0.18 / exp(-0.00325 * 425) = 0.72, consistent with Figure 3B vs 3C and the wide Figure 5 SE (0.525).",
      source_name = "Bendamustine"
    ),
    CAV = list(
      description = "Individual mean obinutuzumab serum concentration over the induction period (CmeanIND). Supplied as data: this model has no PK layer.",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Cumulative AUC over the induction period divided by its duration (nominal AUC(0-168 d) / 168 d in both arms), computed from the patient's actual dosing history and individual post hoc parameters of modellib('Jamois_2019_obinutuzumab'). Enters linearly and uncentred ONLY for CHOP/CVP patients via (1 - CONMED_BENDAMUSTINE) * CAV (Figure 5 'CmeanIND [ug/mL] (only for CHOP/CVP)'). Figure 5 plots P05 = 250 and P95 = 720 ug/mL against the 425 ug/mL CHOP/CVP reference (overall range 68-878 ug/mL; Table 1). Ignored when CONMED_BENDAMUSTINE = 1.",
      source_name = "CmeanIND"
    ),
    TUMSZ = list(
      description = "Baseline tumour burden, sum of products of perpendicular diameters of target lesions (SPD) by CT",
      units = "mm^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed baseline value. Enters linearly and uncentred (Figure 5 'Tumour burden at baseline [mm^2], 0 (1340-18600)': reference 0 mm^2, P05 = 1340 mm^2, P95 = 18600 mm^2). GALLIUM PK/PFS cohort median 5109 mm^2, range 235.2-80720 mm^2 (Table S3).",
      source_name = "Tumour burden at baseline"
    ),
    SNP_FCGR2B_RS1050501_HET = list(
      description = "FCGR2B rs1050501 I232T heterozygous genotype indicator (1 = I232T heterozygote, 0 = otherwise)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-I232T: pooled I232I homozygotes n = 292, T232T homozygotes n = 7, and missing genotype n = 37; total n = 336; Figure 5 caption)",
      notes = "Figure 5 row 'FcgRIIB 232IT polymorphism Yes : No (n = 65 : 336)'. Time-fixed germline genotype (Methods, 'Genotyping': FCGR2B rs1050501).",
      source_name = "FcgRIIB 232IT polymorphism"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Biological sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Screened in the combined Cox model (Methods) and not retained in Figure 5. Reported as prognostic in the separate G-Benda-only subgroup analysis (inferior PFS in males, Results, data not shown; no HR printed).",
      source_name = "Sex"
    ),
    SNP_FCGR2B_RS1050501_HOM = list(
      description = "FCGR2B rs1050501 T232T homozygous variant indicator (1 = T232T, 0 = otherwise)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-T232T)",
      notes = "Seven patients in the GALLIUM PK/PFS cohort carried T232T (Figure 5 caption); pooled into the 0 reference of SNP_FCGR2B_RS1050501_HET in the combined Figure 5 model. Reported as prognostic in the separate G-Benda-only subgroup analysis (inferior PFS, Results, data not shown; no HR printed).",
      source_name = "FCGR2b T232T"
    ),
    DIS_B_SYMPTOMS = list(
      description = "Presence of B symptoms (fever, night sweats or weight loss) at baseline (1 = present, 0 = absent)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (absent)",
      notes = "Present in 140/401 patients (34.9%, Table S3). Screened in the combined Cox model (Methods) and not retained in Figure 5. Reported as prognostic in the separate G-CHOP/CVP-only subgroup analysis (shorter PFS with B symptoms, Results, data not shown; no HR printed).",
      source_name = "B symptoms"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 401L,
    n_studies = 1L,
    n_observations = "401 right-censored progression-free-survival times (one per patient)",
    age_range = "27-88 years (median 59; Table S3)",
    weight_range = "35.3-155 kg (median 73.7; Table S3)",
    sex_female_pct = 52.6,
    tumor_size_summary = "Baseline tumour burden (SPD) median 5109 mm^2 (range 235.2-80720; Table S3); Figure 5 P05-P95 1340-18600 mm^2",
    disease_state = "Previously untreated advanced follicular lymphoma (GALLIUM, NCT01332968)",
    dose_range = "Obinutuzumab 1000 mg IV on days 1, 8 and 15 of cycle 1 and day 1 of subsequent cycles with bendamustine (6 x 28-day cycles, n = 212) or CHOP (n = 130) / CVP (n = 59) (8 x 21-day cycles), followed by 1000 mg every 2 months maintenance for up to 2 years in responders",
    regions = "International multicentre trial",
    notes = paste(
      "Includes GALLIUM FL patients who received more than half of the planned",
      "obinutuzumab induction doses (>= 5 CHOP/CVP or >= 4 bendamustine;",
      "n = 401 of 601 ITT; Table S3). 190/401 (47.4%) male; 140/401 (34.9%)",
      "B symptoms; 215/390 (55.1%) bone-marrow involvement; 157/401 (39.2%)",
      "bulky disease (> 7 cm). FCGR2B rs1050501: 292 I232I, 65 I232T, 7 T232T,",
      "37 missing (Figure 5 caption). Screened and not retained in the combined",
      "model (Methods): age, sex, BMI, time from diagnosis, FLIPI, ECOG,",
      "bone-marrow involvement, bulky disease, FCGR2A/3A polymorphisms,",
      "Ann Arbor stage, B symptoms, peripheral blood leukocytes, lymphocytes",
      "and B-cell counts, serum albumin, LDH, beta2-microglobulin, and",
      "baseline MRD. Fitted with survival::coxph in R."
    )
  )

  ini({
    # Jamois 2019 Figure 5, 'Forrest plot of multivariate analysis on
    # progression-free survival: Covariate effects on the progression-free
    # survival hazard ratio for final Cox proportional hazard model in
    # patients with follicular lymphoma' (n = 401). Log-hazard scale;
    # reference (hr = 1) is G-CHOP/CVP at CAV = 0, TUMSZ = 0 and non-I232T
    # FCGR2B. The two continuous slopes are back-solved from the printed
    # Figure 5 P05/P95 hazard ratios.
    cov_conmed_bendamustine_haz <- log(0.18); label("Log hazard ratio for progression or death with bendamustine versus CHOP/CVP at CmeanIND = 0; log scale; HR 0.18 (unitless)") # Figure 5 'Bendamustine Yes : No (n=212 : 189)': HR 0.18 (95% CI 0.0644-0.504)
    cov_cav_haz <- -0.00325; label("Log hazard ratio for progression or death per 1 ug/mL of induction-period CmeanIND in CHOP/CVP; back-solved from Figure 5 (1/(ug/mL))") # Back-solved from Figure 5 'CmeanIND [ug/mL] (only for CHOP/CVP), 425 (250-720)': P95 HR 0.384 (0.188-0.784) gives log(0.384)/295 = -0.003244, P05 HR 1.77 (1.16-2.71) gives log(1.77)/(-175) = -0.003263; least-squares slope -0.003249
    cov_tumsz_haz <- 3.16e-5; label("Log hazard ratio for progression or death per 1 mm^2 of baseline tumour burden; back-solved from Figure 5 (1/mm^2)") # Back-solved from Figure 5 'Tumour burden at baseline [mm^2], 0 (1340-18600)': P95 HR 1.8 (1.21-2.68) gives log(1.8)/18600 = 3.160e-5 (predicts P05 HR exp(3.16e-5 * 1340) = 1.043 vs printed 1.04 [1.01-1.07])
    cov_snp_fcgr2b_rs1050501_het_haz <- log(0.39); label("Log hazard ratio for progression or death with FCGR2B rs1050501 I232T heterozygote versus non-I232T; log scale; HR 0.39 (unitless)") # Figure 5 'FcgRIIB 232IT polymorphism Yes : No (n=65 : 336)': HR 0.39 (95% CI 0.169-0.9)
  })

  model({
    # Linear predictor of the Cox model. Under proportional hazards hr is
    # constant in time: h(t) = h0(t) * hr for the unreported baseline h0(t).
    # Exposure (CAV) acts only in the CHOP/CVP arm (Figure 5).
    lhr <- cov_conmed_bendamustine_haz * CONMED_BENDAMUSTINE +
      cov_cav_haz * (1 - CONMED_BENDAMUSTINE) * CAV +
      cov_tumsz_haz * TUMSZ +
      cov_snp_fcgr2b_rs1050501_het_haz * SNP_FCGR2B_RS1050501_HET
    hr <- exp(lhr)
  })
}
