FDA_2010_olmesartan <- function() {
  description <- paste(
    "Two-compartment population PK model with first-order absorption and",
    "first-order elimination for oral olmesartan (olmesartan medoxomil) in",
    "hypertensive children 1 to < 17 years of age (sponsor Daiichi Sankyo",
    "pooled analysis of studies CS0866-A-U102 and CS0866-A-U301, as printed in",
    "the FDA pediatric clinical pharmacology review of sNDA 21-286 S-018).",
    "Total body weight is the only covariate, entered as allometric power",
    "functions referenced to 50 kg; ka is fixed at the adult value of 1.44 1/h.",
    "Companion exposure-response model: modellib('FDA_2010_olmesartan_sbp')."
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and Research.",
    "Clinical Pharmacology Review (Pediatric, Best Pharmaceuticals for Children",
    "Act), NDA 21-286 (NDA021286) pediatric supplement S-018 (SUPPL-18), Benicar",
    "(olmesartan medoxomil) tablets, Daiichi Sankyo; submission dates",
    "2009-08-05, 2009-09-22 and 2009-12-14; reviewers Divya Menon-Andersen, Ph.D.",
    "and Rajanikanth Madabushi, Ph.D., signed 2010-01-21 (indexed on Drugs@FDA",
    "under the NDA 021286 ORIG-1 approval date 2002-04-25). Sponsor population",
    "PK model: Table 2 (p. 8) and Table 3 (p. 18), 'Parameter estimates from the",
    "final PPK model (Ref: Pharmacokinetic and exposure-response analysis for",
    "CS0866-A-U102 and CS0866-A-U301)'; weight model p. 23 and Figure 9 (p. 22).",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/021286_Olmesartan_Clinpharm_BPCA.pdf.",
    "Fixed ka from Yoshihara K et al. Clin Pharmacokinet. 2005;44(12):1329-1342.",
    sep = " "
  )
  vignette <- "FDA_2010_olmesartan"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Baseline, time-fixed. The only significant covariate on CL/F and V/F",
        "(review pp. 8, 18, 21). Enters as (WT / 50)^0.75 on CL/F and Q/F and",
        "(WT / 50)^1 on V1/F and V2/F. The review prints CL/F_i = 5.11 *",
        "(WT/Median WT)**0.75 (p. 23) but never the numeric median weight nor the",
        "volume exponents: the 50 kg reference is read from the Figure 9 lowess",
        "(CL/F = 5.11 L/h at about 50 kg) and the volume and Q exponents are the",
        "standard allometric values, assumed by the maintainers."
      ),
      source_name = "TBW / WT"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "olmesartan", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "olmesartan", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "olmesartan", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = paste(
        "Tested with weight in stepwise covariate modelling; correlated with",
        "weight, and weight had the larger impact, so age was not retained",
        "(review p. 18). Figure 9 right panel shows no trend of the CL/F",
        "random effect with age once weight is in the model."
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 113L,
    n_studies = 2L,
    n_observations = 405L,
    age_range = "1 to < 17 years",
    weight_range = "about 10-145 kg (read from Figure 9; not tabulated)",
    disease_state = "Primary or secondary hypertension",
    dose_range = paste(
      "U102 single dose: 0.3 mg/kg suspension (< 6 y), 20 mg (6 to < 17 y, < 35 kg)",
      "or 40 mg (>= 35 kg) tablet. U301 once daily suspension: 0.3 mg/kg (< 6 y);",
      "low dose 2.5 / 5 mg or high dose 20 / 40 mg (6 to < 17 y, < 35 / >= 35 kg)."
    ),
    regions = "Not stated (multi-center studies)",
    notes = paste(
      "24 children (163 concentrations) from single-dose PK study CS0866-A-U102",
      "(2-5 y n = 4, mean weight 32.0 kg; 6-12 y n = 10, 70.3 kg; 13-16 y n = 10,",
      "86.3 kg) and 89 children (242 concentrations) from efficacy study",
      "CS0866-A-U301 cohorts A (about 18% Black), B (all Black) and C (< 6 y)",
      "(review pp. 5, 17-18, 29). Sponsor-fitted model; the FDA reviewer's own",
      "re-analysis 'concur[s] with those of the sponsor's' (p. 21)."
    )
  )

  ini({
    # Structural parameters, typical values for a 50 kg child
    lka <- fixed(log(1.44))
    label("Absorption rate constant, the adult estimate (1/h)") # Table 3 'Ka (h-1) 1.44 Fixed'; p. 18 footnote 2 Yoshihara 2005
    lcl <- log(5.11)
    label("Apparent clearance CL/F at 50 kg (L/h)") # Table 3 'CL (L/h) 5.11 (6)'; p. 23 CL/F_i = 5.11 * (WT/Median WT)**0.75
    lvc <- log(34.6)
    label("Apparent central volume V1/F at 50 kg (L)") # Table 3 'V1 (L) 34.6 (10)'
    lvp <- log(19.9)
    label("Apparent peripheral volume V2/F at 50 kg (L)") # Table 3 'V2 (L) 19.9 (34)'
    lq <- log(0.64)
    label("Apparent intercompartmental clearance Q/F at 50 kg (L/h)") # Table 3 'Q (L/h) 0.64 (24)'

    # Allometric exponents
    cov_wt_cl_q <- fixed(0.75)
    label("Allometric exponent of weight on CL/F and Q/F (unitless)") # p. 23 '(WT/Median WT)**0.75' on CL/F; applied to Q/F by the maintainers (assumed)
    cov_wt_vc_vp <- fixed(1)
    label("Allometric exponent of weight on V1/F and V2/F (unitless)") # not printed; p. 18 says weight affects V/F; standard value 1 assumed by the maintainers

    # IIV: %CV converted as omega^2 = log(1 + CV^2)
    etalcl ~ 0.02654066 # Table 3 IIV CL 16.4 %CV (RSE 173%)
    etalvc ~ 0.3110196 # Table 3 IIV V1 60.4 %CV (RSE 206%); Table 2 p. 8 prints 19.6 for the same row

    # Residual error: exponential (additive on the log scale) = proportional
    propSd <- 0.821
    label("Proportional (log-scale additive) residual error SD (fraction)") # Table 3 'Residual error (proportional) 0.821 (24)'; p. 18 exponential error model
  })

  model({
    ref_wt <- 50

    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * (WT / ref_wt)^cov_wt_cl_q
    vc <- exp(lvc + etalvc) * (WT / ref_wt)^cov_wt_vc_vp
    vp <- exp(lvp) * (WT / ref_wt)^cov_wt_vc_vp
    q <- exp(lq) * (WT / ref_wt)^cov_wt_cl_q

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in mg, volume in L: mg/L * 1000 = ng/mL
    Cc <- central / vc * 1000
    Cc ~ prop(propSd)
  })
}
