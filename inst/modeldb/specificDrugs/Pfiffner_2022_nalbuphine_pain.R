Pfiffner_2022_nalbuphine_pain <- function() {
  description <- paste(
    "Sequential population PK/PD logistic random-intercept model for the",
    "probability of severe pain (Neonatal Infant Pain Score, NIPS > 4)",
    "during painful diagnostic procedures in infants aged 1-3 months",
    "receiving intravenous or intranasal nalbuphine (Pfiffner 2022,",
    "NCT03059511; n = 38 infants, 71 pooled pain assessments across venous",
    "access, urinary catheterization, and lumbar puncture). The",
    "two-compartment IV/intranasal population PK model of",
    "modellib('Pfiffner_2022_nalbuphine') is carried forward unchanged",
    "(all PK parameters fixed) to supply time-matched individual serum",
    "nalbuphine concentrations Cc. The log-odds of severe pain decreases",
    "linearly with log2(Cc): baseline severe-pain probability at 1 ug/L is",
    "79.5% (logit 1.355; random-intercept +/-1 SD spans 53.8-92.8%,",
    "corresponding to SD 1.202 and variance 1.445 on the logit scale), and",
    "the odds ratio per doubling of nalbuphine concentration is 0.49",
    "(logit slope log(0.49) = -0.7133). Output is prob_severe_pain in [0, 1].",
    sep = " "
  )
  reference <- paste(
    "Pfiffner M, Berger-Olah E, Vonbach P, Pfister M, Gotta V.",
    "Pharmacometric Analysis of Intranasal and Intravenous Nalbuphine to",
    "Optimize Pain Management in Infants.",
    "Front Pediatr. 2022;10:837492.",
    "doi:10.3389/fped.2022.837492. PMID:35311056. PMCID:PMC8926166.",
    "Pharmacokinetic layer: see modellib('Pfiffner_2022_nalbuphine').",
    sep = " "
  )
  vignette <- "Pfiffner_2022_nalbuphine"
  dosing <- c("depot", "central")

  units <- list(
    time = "h",
    dosing = "ug",
    concentration = "ug/L (nalbuphine Cc); prob_severe_pain is a probability (0-1)"
  )

  compartmentData <- list(
    depot = list(
      analyte = "nalbuphine",
      units = "ug",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "nalbuphine",
      units = "ug",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "nalbuphine",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "PK driver only (Pfiffner_2022_nalbuphine): source column WEIGHT,",
        "centered on 5 kg, allometric exponents 0.75 on CL and Q and 1 on V1.",
        "Table 1 primary analysis: IV median 4.7 kg (IQR 4.3-6.0), intranasal",
        "median 5.0 kg (IQR 4.7-5.5); eligibility >= 3.0 kg.",
        sep = " "
      ),
      source_name = "WEIGHT"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Postnatal age",
      units = "days",
      type = "continuous",
      notes = "Screened in the PK layer and not retained (P > 0.05; Supplementary Figure 2). Not included in the pooled logistic exposure-pain model."
    ),
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      notes = "Screened in the PK layer and not retained (P > 0.05; Supplementary Figure 2). Not included in the pooled logistic exposure-pain model."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 38L,
    n_studies = 1L,
    n_observations = "71 NIPS pain assessments under nalbuphine exposure across 38 infants: 20 during establishment of venous access (intranasal group only), 30 during urinary catheterization, and 21 during lumbar puncture (IV and intranasal combined)",
    age_range = "29 days to 3 months (eligibility); IV median 56 days (IQR 37-68.5), intranasal median 55 days (IQR 39-62.5)",
    age_median = "56 days (IV) / 55 days (intranasal)",
    weight_range = ">= 3.0 kg (eligibility); IV median 4.7 kg (IQR 4.3-6.0), intranasal median 5.0 kg (IQR 4.7-5.5)",
    weight_median = "4.7 kg (IV) / 5.0 kg (intranasal)",
    sex_female_pct = 39.5,
    disease_state = "Infants aged 29 days to 3 months with fever without a source undergoing painful diagnostic procedures (venous access, urinary catheterization, lumbar puncture)",
    dose_range = "Single dose of 0.05 mg/kg IV (n = 15) or 0.1 mg/kg intranasal (n = 23) nalbuphine",
    regions = "Switzerland (University Children's Hospital Zurich, 2017-2018)",
    biomarkers = "Neonatal Infant Pain Score (NIPS); severe pain defined as NIPS > 4 (analgesia target NIPS <= 4)",
    notes = paste(
      "Sequential exposure-pain response analysis (Pfiffner 2022 Results,",
      "'PMX Based Exposure-Pain Response Analyses', Figure 1 lower panels,",
      "and Figure 2). Individual time-matched concentration predictions from",
      "Pfiffner_2022_nalbuphine drove a mixed-effects logistic random-intercept",
      "regression fitted to pooled NIPS > 4 assessments. Procedures were",
      "performed 5 min before (IV), 20 min after, and 35 min after dosing",
      "(IV), or 5, 20, and 35 min after dosing (intranasal).",
      sep = " "
    )
  )

  ini({
    # ------------------------------------------------------------------
    # PK layer: identical to modellib('Pfiffner_2022_nalbuphine'), held
    # constant here because the logistic pain model was fitted sequentially
    # to individual predicted concentrations from the final PPK model.
    # ------------------------------------------------------------------
    lfdepot   <- fixed(log(0.41));  label("Intranasal bioavailability F, from Pfiffner 2022 PK fit (fraction)")                  # Pfiffner 2022 Table 2 Primary analysis 'F' = 0.41
    lka       <- fixed(log(0.81));  label("Intranasal first-order absorption rate constant ka, from Pfiffner 2022 PK fit (1/h)")  # Pfiffner 2022 Table 2 Primary analysis 'ka' = 0.81 1/h
    lcl       <- fixed(log(10.3));  label("Elimination clearance CL for a 5 kg infant, from Pfiffner 2022 PK fit (L/h)")          # Pfiffner 2022 Table 2 Primary analysis 'CL' = 10.3 L/h
    lvc       <- fixed(log(12.2));  label("Central volume V1 for a 5 kg infant, from Pfiffner 2022 PK fit (L)")                   # Pfiffner 2022 Table 2 Primary analysis 'V1' = 12.2 L
    lvp_ratio <- fixed(log(2));     label("Ratio of peripheral volume V2 to V1_TV, from Jaillon 1989 (unitless)")                 # Pfiffner 2022 Table 2 'V2: Fixed to 2 x V1'; Supplement 1 'V2wt = 2*V1_TV'
    lq        <- fixed(log(15.4));  label("Intercompartmental clearance Q for a 5 kg infant, from IV-only fit (L/h)")             # Pfiffner 2022 Table 2 'Q' = 15.4 fix
    cov_wt_cl_q <- fixed(0.75);       label("Allometric body-weight exponent on CL and Q (unitless)")                               # Pfiffner 2022 Methods; Supplement 1 '(WEIGHT/5)^0.75'
    cov_wt_vc   <- fixed(1);          label("Allometric body-weight exponent on V1 (unitless)")                                     # Pfiffner 2022 Methods; Supplement 1 '(WEIGHT/5)^1'

    etalcl ~ fixed(0.461041)        # Pfiffner 2022 Table 2 Primary analysis 'omega_CL' = 0.679; 0.679^2 = 0.461041
    etalvc ~ fixed(0.876096)        # Pfiffner 2022 Table 2 Primary analysis 'omega_V1' = 0.936; 0.936^2 = 0.876096

    # ------------------------------------------------------------------
    # PD layer: mixed-effects (random-intercept) logistic regression of
    # severe pain (NIPS > 4) on log2(Cc) (Pfiffner 2022 Results,
    # 'PMX Based Exposure-Pain Response Analyses', Figure 2).
    #
    # Baseline probability at Cc = 1 ug/L: 79.5% (95% CI: 54-96%)
    #   -> logit_ref = log(0.795 / (1 - 0.795)) = 1.35533.
    # Odds ratio for doubling nalbuphine exposure: 0.49 (95% CI: 0.21-0.86)
    #   -> logit_slope = log(0.49) = -0.71335 per unit increase in log2(Cc).
    # Random-intercept IIV expressed as +/-1 SD around baseline = 53.8-92.8%:
    #   logit(0.795) - logit(0.538) = 1.2030;
    #   logit(0.928) - logit(0.795) = 1.2010;
    #   mean SD = 1.2020 -> variance = 1.2020^2 = 1.4449.
    # ------------------------------------------------------------------
    logit_ref   <- log(0.795 / (1 - 0.795)); label("Logit of the severe-pain (NIPS > 4) probability at 1 ug/L nalbuphine (unitless)")  # Pfiffner 2022 Results: baseline probability at 1 mcg/L = 79.5% (95% CI 54-96%)
    logit_slope <- log(0.49);                label("Change in log-odds of severe pain (NIPS > 4) per doubling of nalbuphine concentration (unitless)")  # Pfiffner 2022 Results: odds ratio for doubling exposure = 0.49 (95% CI 0.21-0.86)

    etalogit_ref ~ 1.4449           # Pfiffner 2022 Results: +/-1 SD random intercept around 79.5% = 53.8-92.8% -> SD = 1.2020, variance = 1.4449

    # Bernoulli likelihood estimates no residual error; placeholder additive SD
    # lets rxode2 expose the modelled severe-pain probability directly.
    addSd_prob_severe_pain <- fixed(0.001); label("Placeholder additive residual SD on the severe-pain probability; Bernoulli likelihood has no source residual (fraction)")  # not from source; see vignette Assumptions and deviations
  })

  model({
    # PK layer (identical to Pfiffner_2022_nalbuphine)
    fdepot <- exp(lfdepot)
    ka     <- exp(lka)
    cl     <- exp(lcl + etalcl) * (WT / 5)^cov_wt_cl_q
    vc_tv  <- exp(lvc + etalvc)
    vc     <- vc_tv * (WT / 5)^cov_wt_vc
    q      <- exp(lq) * (WT / 5)^cov_wt_cl_q
    vp     <- vc_tv * exp(lvp_ratio)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot)       <- -ka * depot
    d/dt(central)     <-  ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-                               k12 * central - k21 * peripheral1

    f(depot) <- fdepot

    # Serum nalbuphine concentration (ug/L)
    Cc <- central / vc

    # Exposure-pain response logistic model (Pfiffner 2022 Results, Figure 2).
    # Guard Cc <= 1e-12 (e.g. t = 0 pre-absorption for intranasal dosing) so
    # log(Cc) stays finite; as Cc -> 0+ with negative slope, probability -> 1.
    cc_pos <- max(Cc, 1e-12)
    logit_severe_pain <- logit_ref + etalogit_ref +
      logit_slope * log(cc_pos) / log(2)
    prob_severe_pain <- expit(logit_severe_pain)

    prob_severe_pain ~ add(addSd_prob_severe_pain)
  })
}
