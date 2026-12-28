Jang_2021_propofol <- function() {
  description <- paste(
    "Population pharmacodynamic sigmoid Emax exposure-response model relating",
    "propofol effect-site concentration (CEFFECT, ug/mL) to University of",
    "Michigan Sedation Scale (UMSS, 0-4) probabilities in 30 pediatric",
    "patients aged 3 to 6 years undergoing general anesthesia (Jang 2021,",
    "NCT03195686). The model has no pharmacokinetic component or ODE: the",
    "propofol effect-site concentration (calculated in the source study from",
    "Kim and Choi's 2015 pediatric TCI model) is supplied externally via the",
    "covariate CEFFECT. Four threshold-specific Ce50 values (1.84, 2.64,",
    "3.98, and 4.78 ug/mL for UMSS >= 1, 2, 3, and 4) and a shared Hill",
    "coefficient (5.76) define the cumulative probabilities prob_umss_ge1",
    "through prob_umss_ge4. Category-specific probabilities prob_umss0",
    "through prob_umss4 follow Jang 2021's independent-product equation",
    "(matching Figure 2B and Table 4; the five products do not sum to 1).",
    "Inter-individual variability was fixed to zero (naive pooled data",
    "approach) and no demographic covariates were included. A placeholder",
    "additive residual error is attached to prob_umss_ge1 for nlmixr2",
    "compatibility (the source fit used NONMEM Laplace Bernoulli likelihood",
    "on binarized UMSS >= n outcomes).",
    sep = " "
  )
  reference <- paste(
    "Jang YE, Ji SH, Lee JH, Kim EH, Kim JT, Kim HS.",
    "The relationship between the effect-site concentration of propofol and",
    "sedation scale in children: a pharmacodynamic modeling study.",
    "BMC Anesthesiol. 2021;21(1):222.",
    "doi:10.1186/s12871-021-01446-y. PMID:34503455. PMC8427954.",
    "Effect-site TCI PK driver in source study: Choi BM, Lee HG, Byon HJ,",
    "Lee SH, Lee EK, Kim HS. Population pharmacokinetic and pharmacodynamic",
    "model of propofol externally validated in children.",
    "J Pharmacokinet Pharmacodyn. 2015;42(2):163-177.",
    "doi:10.1007/s10928-015-9408-2.",
    sep = " "
  )
  vignette <- "Jang_2021_propofol"
  units <- list(
    time = "min",
    dosing = "(not applicable; propofol effect-site concentration is supplied as the covariate CEFFECT)",
    concentration = "ug/mL (propofol effect-site concentration via CEFFECT; model outputs are UMSS probabilities in 0-1)"
  )

  covariateData <- list(
    CEFFECT = list(
      description = "Propofol effect-site concentration (Ce) driving the sigmoid Emax UMSS sedation probabilities",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "In Jang 2021, propofol was administered in effect-site TCI mode",
        "using the ASAN pump program implementing Kim and Choi's pediatric",
        "propofol model (Choi et al. 2015), stepped from Ce = 1 to 6 ug/mL",
        "in 1 ug/mL increments with 2-min equilibration holds during",
        "anesthesia induction. Plasma propofol concentrations were not",
        "measured; the 237 (Ce, UMSS) pairs entered NONMEM directly as an",
        "exogenous regressor. Kim and Choi's model predicted Ce 24.2% higher",
        "than the Kataria model and 27.9% higher than the Paedfusor model",
        "(Figure 4); the authors recommend slightly lower target Ce values",
        "when applying these curves with those commercial TCI models."
      ),
      source_name = "Ce"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 30L,
    n_studies = 1L,
    age_range = "3-6 years",
    age_mean = "4.8 years (SD 0.95)",
    weight_mean = "19.2 kg (SD 4.8)",
    height_mean = "109.6 cm (SD 9.4)",
    sex_female_pct = 100 * 14 / 30,
    disease_state = paste(
      "Pediatric surgical patients (3-6 years) undergoing surgery under",
      "general anesthesia lasting > 1 h (Table 2: 19 otolaryngeal, 3",
      "orthopedic, 2 plastic, 3 urologic; 3 of 30 surgery types not",
      "enumerated in Table 2). Exclusion criteria: obstructive sleep apnea,",
      "expected difficult airway management, or conditions affected by",
      "propofol such as mitochondrial disease."
    ),
    dose_range = paste(
      "IV midazolam 0.1 mg/kg premedication and IV lidocaine 0.5 mg/kg,",
      "followed by propofol effect-site TCI (Kim and Choi 2015 model via",
      "ASAN pump) increased in 1 ug/mL steps from Ce = 1 to 6 ug/mL with",
      "2-min equilibration holds during anesthesia induction (prior to",
      "rocuronium 0.6 mg/kg and remifentanil)."
    ),
    regions = "South Korea (single centre, Seoul National University Hospital, Seoul)",
    n_observations = paste(
      "237 pairs of propofol effect-site concentration (Ce) and UMSS score",
      "from 30 completed patients (32 recruited, 2 excluded for incomplete",
      "data), sampled during anesthesia induction at infusion start, each",
      "UMSS increment (1 to 4), midpoint of each maintained UMSS plateau",
      "(scores 0-3), and 20 s after reaching UMSS = 4."
    ),
    biomarkers = paste(
      "University of Michigan Sedation Scale (UMSS, Table 1): 0 awake and",
      "alert, 1 minimally sedated, 2 moderately sedated, 3 deeply sedated,",
      "4 unarousable. Assessed every 20 s by a blinded pediatric",
      "anesthesiologist."
    ),
    notes = paste(
      "Prospective single-centre study registered at ClinicalTrials.gov",
      "(NCT03195686). Baseline demographics in Table 2; final PD parameter",
      "estimates in Table 3 (NONMEM 7.4.4 Laplace method via Pirana 2.9.9;",
      "1000-replicate non-parametric bootstrap via PsN 4.9.0). Naive pooled",
      "data approach with IIV fixed to zero because IIV estimates showed",
      "> 30% shrinkage without substantially improving OFV. Model",
      "prediction probability Pk = 0.770 (95% CI 0.731-0.809)."
    )
  )

  ini({
    # ---------------------------------------------------------------------
    # Final PD parameter estimates from Jang 2021 Table 3 (n = 30, 237 pairs,
    # NONMEM 7.4.4 Laplace method). The four Ce50 thresholds are stored on
    # the canonical log scale; the shared Hill coefficient is kept bare on
    # the natural estimation scale (symmetric Wald 95% CI 4.00-7.52).
    # Inter-individual variability was
    # fixed to zero in the final model (Discussion: naive pooled data
    # approach, > 30% shrinkage on IIV except Ce50UMSS >= 2 without
    # meaningful OFV reduction).
    # ---------------------------------------------------------------------
    lec50_umss1 <- log(1.84)
    label("Propofol effect-site concentration for 50% probability of UMSS >= 1 (ug/mL)") # Table 3 Ce50UMSS >= 1 = 1.84 ug/mL (RSE 8.3%, 95% CI 1.54-2.14; bootstrap median 1.85, 95% CI 1.67-2.04)
    lec50_umss2 <- log(2.64)
    label("Propofol effect-site concentration for 50% probability of UMSS >= 2 (ug/mL)") # Table 3 Ce50UMSS >= 2 = 2.64 ug/mL (RSE 8.6%, 95% CI 2.20-3.08; bootstrap median 2.66, 95% CI 2.40-2.97)
    lec50_umss3 <- log(3.98)
    label("Propofol effect-site concentration for 50% probability of UMSS >= 3 (ug/mL)") # Table 3 Ce50UMSS >= 3 = 3.98 ug/mL (RSE 4.1%, 95% CI 3.66-4.30; bootstrap median 4.00, 95% CI 3.79-4.19)
    lec50_umss4 <- log(4.78)
    label("Propofol effect-site concentration for 50% probability of UMSS >= 4 (ug/mL)") # Table 3 Ce50UMSS >= 4 = 4.78 ug/mL (RSE 2.7%, 95% CI 4.53-5.03; bootstrap median 4.81, 95% CI 4.64-4.96)
    hill <- 5.76
    label("Hill coefficient shared across all UMSS thresholds (unitless)") # Table 3 gamma = 5.76 (RSE 15.6%, 95% CI 4.00-7.52; bootstrap median 5.78, 95% CI 4.89-7.32)

    # ---------------------------------------------------------------------
    # Placeholder additive residual error on the typical-value cumulative
    # probability prob_umss_ge1. The source fit used NONMEM Laplace Bernoulli
    # likelihood on binarized UMSS >= n indicators and estimates no residual
    # error. Attached only because rxode2 / nlmixr2 require an observation
    # declaration; not from Jang 2021.
    # ---------------------------------------------------------------------
    addSd_prob_umss_ge1 <- fixed(0.001)
    label("Placeholder additive residual SD on P(UMSS >= 1); source likelihood is Bernoulli (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    # 1. Back-transformed PD structural parameters (Table 3).
    ec50_umss1 <- exp(lec50_umss1)
    ec50_umss2 <- exp(lec50_umss2)
    ec50_umss3 <- exp(lec50_umss3)
    ec50_umss4 <- exp(lec50_umss4)

    # 2. Non-negative guard on effect-site propofol concentration (ug/mL) so
    #    the non-integer Hill exponent never evaluates on a negative base.
    ce_pos <- max(CEFFECT, 0)

    # 3. Cumulative threshold probabilities P(UMSS >= n), Jang 2021 Methods
    #    equation 1 (Figure 2A): P(UMSS >= n) = Ce^gamma / (Ce50^gamma + Ce^gamma).
    prob_umss_ge1 <- ce_pos^hill / (ec50_umss1^hill + ce_pos^hill)
    prob_umss_ge2 <- ce_pos^hill / (ec50_umss2^hill + ce_pos^hill)
    prob_umss_ge3 <- ce_pos^hill / (ec50_umss3^hill + ce_pos^hill)
    prob_umss_ge4 <- ce_pos^hill / (ec50_umss4^hill + ce_pos^hill)

    # 4. Category-specific probabilities P(UMSS = n), Jang 2021 Methods
    #    equation 2 (Figure 2B): product of P(UMSS >= k) for k = 0..n (with
    #    P(UMSS >= 0) = 1 identically) and (1 - P(UMSS >= k)) for k = n+1..4.
    #    Because this independent-product form differs from cumulative
    #    differencing, the five values do not sum to 1; it reproduces
    #    Figure 2B and the Table 4 modal-score cutpoints (1.84, 2.64, 3.98,
    #    4.78 ug/mL) exactly.
    prob_umss0 <- (1 - prob_umss_ge1) * (1 - prob_umss_ge2) *
      (1 - prob_umss_ge3) * (1 - prob_umss_ge4)
    prob_umss1 <- prob_umss_ge1 * (1 - prob_umss_ge2) *
      (1 - prob_umss_ge3) * (1 - prob_umss_ge4)
    prob_umss2 <- prob_umss_ge1 * prob_umss_ge2 *
      (1 - prob_umss_ge3) * (1 - prob_umss_ge4)
    prob_umss3 <- prob_umss_ge1 * prob_umss_ge2 * prob_umss_ge3 *
      (1 - prob_umss_ge4)
    prob_umss4 <- prob_umss_ge1 * prob_umss_ge2 * prob_umss_ge3 *
      prob_umss_ge4

    # 5. Observation declaration (placeholder additive residual; see ini()
    #    comment and vignette Assumptions and deviations). All nine UMSS
    #    probabilities above are returned as columns by rxode2::rxSolve().
    prob_umss_ge1 ~ add(addSd_prob_umss_ge1)
  })
}
