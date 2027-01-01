FDA_2016_blinatumomab_sponsor <- function() {
  description <- paste(
    "One-compartment population PK model with linear elimination for",
    "continuous intravenous blinatumomab (BLINCYTO, CD19/CD3 bispecific T cell",
    "engager) in pediatric and adult patients with relapsed/refractory B-cell",
    "precursor ALL, fitted by the sponsor (Amgen) to 3125 serum concentrations",
    "from 382 patients (46 children from MT103-205 and 336 adults from",
    "MT103-104, -202, -206 and -211) and reported in the FDA pediatric",
    "Clinical Pharmacology Review of BLA 125557 SDN 127 (2016). A two-class",
    "mixture on CL (88.6 percent at 1.56 L/h, 11.4 percent at 4.75 L/h, at",
    "the pediatric median creatinine clearance of 70.7 mL/min), a power",
    "effect of creatinine clearance (capped at 150 mL/min) on CL, V 6.03 L,",
    "correlated log-normal IIV on CL and on the residual-error magnitude, and",
    "a log-scale additive residual error estimated separately for the",
    "multicenter sparse-sampling studies MT103-205/-211 and the single-site",
    "studies."
  )

  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research. Pediatric Clinical Pharmacology Review (Best Pharmaceuticals",
    "for Children Act) for BLINCYTO (blinatumomab), BLA 125557 SDN 127",
    "(supplement submitted 2016-03-01 for pediatric patients and adults",
    "under 45 kg; review signed 2016-08-10, Reference ID 3970500).",
    "Pharmacometrics Review Section 4.1.2 'Applicant's Population PK",
    "Analysis', Table 7 (review p. 15). Original adult approval BLA 125557",
    "ORIG-1, 2014-12-03. URL:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/352_125557%20blinatumomab%20clinpharm%20bpca.pdf"
  )

  vignette <- "FDA_2016_blinatumomab"

  # CL in L/h and V in L (Table 7). A dose in ug gives ug/L in central; the
  # observation multiplies by 1000 so Cc is in pg/mL, the unit of every
  # concentration in the review (Table 2, Figures 1, 4 and 5).
  units <- list(time = "h", dosing = "ug", concentration = "pg/mL")

  covariateData <- list(
    CRCL = list(
      description = "Creatinine clearance, raw mL/min (not BSA-normalized): Cockcroft-Gault in adults, Schwartz in children",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect on CL, (min(CRCL, 150) / 70.7)^0.532 (Table 7 footnote",
        "a: 'CLi = CL * (CrCL/70.7)^theta; 70.7 mL/min is the median for the",
        "pediatric population'). Review p. 13: 'Creatinine clearance (CrCL)",
        "values exceeding 150 mL/min were truncated to 150 mL/min in the",
        "analysis dataset'; the model applies the same cap. Table 6 medians",
        "(range): pediatric Schwartz 70.7 (17.5-150), adult Cockcroft-Gault",
        "113 (38.5-150) mL/min."
      ),
      source_name = "CrCL (CRCL / CRCL3)"
    ),
    MIX_FAST_ELIM = list(
      description = "Mixture-model class indicator: 1 = CL subpopulation 2 (high CL, 4.75 L/h); 0 = subpopulation 1 (low CL, 1.56 L/h)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (subpopulation 1)",
      notes = paste(
        "Latent class from the sponsor's NONMEM mixture model (review p. 13,",
        "'a mixture model to identify two subpopulations with different",
        "CL'). Table 7 'Proportion in Subpopulation 1' = 0.886, so for a",
        "virtual cohort draw MIX_FAST_ELIM ~ Bernoulli(1 - 0.886 = 0.114)",
        "per subject. The review does not attribute the classes to any",
        "measured characteristic."
      ),
      source_name = "Subpopulation 1 / Subpopulation 2"
    ),
    STUDY_MT103_205_211 = list(
      description = "1 = observation from study MT103-205 (pediatric) or MT103-211 (adult); 0 = MT103-104, MT103-202 or MT103-206",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (single-site intensive-sampling studies MT103-104, -202, -206)",
      notes = paste(
        "Selects the residual-error SD (Table 7 'For study MT103-211 and/or",
        "MT103-205' = 56.7 vs 'For other studies' = 40.5 CV%). Review p. 18",
        "attributes the difference to MT103-205 and MT103-211 being",
        "multicenter studies with sparse sampling."
      ),
      source_name = "study"
    )
  )

  compartmentData <- list(
    central = list(analyte = "blinatumomab", units = "ug", specimen = "serum", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 382L,
    n_studies = 5L,
    n_observations = 3125L,
    age_range = "0.62-80 years (pediatric 0.62-16.0, median 5.0; adult 18-80, median 44)",
    weight_range = "7.5-149 kg (pediatric median 21.2; adult median 74)",
    bsa_range = "0.37-2.70 m2 (pediatric median 0.83; adult median 1.89)",
    sex_female_pct = 38.2,
    race_ethnicity = "Pediatric 91.3 percent White; adult 84.5 percent White (Table 6)",
    disease_state = "Relapsed/refractory B-cell precursor ALL (MT103-205 children; MT103-206 and -211 adults), MRD-positive ALL (MT103-202) and relapsed NHL (MT103-104)",
    age_groups = "46 children (8 infants, 32 children, 6 adolescents) and 336 adults",
    renal_function = "Creatinine clearance capped at 150 mL/min; pediatric Schwartz median 70.7 (17.5-150), adult Cockcroft-Gault median 113 (38.5-150) mL/min",
    dose_range = "Continuous IV infusion over 4 weeks per cycle; pediatric 3.75-30 ug/m2/day; adult BSA-based 5-90 ug/m2/day or fixed 9-28 ug/day",
    mixture_probabilities = c(subpopulation1_low_cl = 0.886, subpopulation2_high_cl = 0.114),
    regions = "Multinational (Amgen studies MT103-104, -202, -205, -206, -211)",
    notes = "Table 6 of the review (Applicant's Revised Pharmacometrics Report, Table 12-1). The female percentage is (21 + 125) / 382. The pediatric dataset comprised 318 serum samples (review p. 13)."
  )

  ini({
    # Structural fixed effects -- Table 7 (review p. 15), combined dataset.
    lcl <- log(1.56); label("CL of subpopulation 1 at CrCL 70.7 mL/min (L/h)") # Table 7 'Subpopulation 1 (L/h/70.7 mL/min)' = 1.56 (RSE 4.77%)
    lvc <- log(6.03); label("Volume of distribution V (L)") # Table 7 'Volume (V, L)' = 6.03 (RSE 8.13%)

    # Mixture: subpopulation 2 CL reached through the log ratio to subpopulation 1.
    cov_mix_fast_elim_cl <- log(4.75 / 1.56); label("Log ratio of subpopulation-2 to subpopulation-1 CL (unitless)") # Table 7 'Subpopulation 2 (L/h/70.7mL/min)' = 4.75 (RSE 17.6%) over subpopulation 1 = 1.56

    # Table 7 footnote a: CLi = CL * (CrCL/70.7)^theta
    cov_crcl_cl <- 0.532; label("Power exponent of creatinine clearance on CL, normalised to 70.7 mL/min (unitless)") # Table 7 'Effect of CrCL on CL (theta)' = 0.532 (RSE 11.7%)

    # IIV -- Table 7 prints %CV; read as sqrt(omega^2) x 100 (the sponsor's
    # convention for this model lineage), so omega^2 = (CV/100)^2. The
    # 'Interindividual variability correlation (R^2)' row prints 0.066, read
    # as r^2 with a positive r = sqrt(0.066) = 0.2569; covariance =
    # 0.2569 * 0.358 * 0.351 = 0.03228.
    etalcl + etaexpSd ~ c(0.128164, 0.03228, 0.123201) # Table 7 'omega CL' = 35.8 CV% (RSE 16.9%); 'eta CL, eta EPS' R^2 = 0.066 (RSE 41.9%); 'omega EPS' = 35.1 CV% (RSE 12.6%)

    # Residual error: additive on the natural-log scale, SD = CV%/100,
    # estimated per study group (review p. 13, 'separate estimates of
    # residual variability for single vs multicenter studies').
    expSd_Cc_mt103_205_211 <- 0.567; label("Log-scale residual SD, studies MT103-205 and MT103-211 (unitless)") # Table 7 'For study MT103-211 and/or MT103-205' = 56.7 CV% (RSE 3.35%)
    expSd_Cc_mt103_104_202_206 <- 0.405; label("Log-scale residual SD, studies MT103-104, -202, -206 (unitless)") # Table 7 'For other studies' = 40.5 CV% (RSE 3.88%)
  })

  model({
    # Creatinine clearance truncated at 150 mL/min as in the analysis dataset.
    crcl_capped <- min(CRCL, 150)

    cl <- exp(lcl + cov_mix_fast_elim_cl * MIX_FAST_ELIM + etalcl) * (crcl_capped / 70.7)^cov_crcl_cl
    vc <- exp(lvc)

    kel <- cl / vc
    d/dt(central) <- -kel * central

    # ug/L x 1000 = pg/mL
    Cc <- 1000 * central / vc

    expSd <- expSd_Cc_mt103_205_211 * STUDY_MT103_205_211 + expSd_Cc_mt103_104_202_206 * (1 - STUDY_MT103_205_211)
    expSdInd <- expSd * exp(etaexpSd)
    Cc ~ lnorm(expSdInd)
  })
}
