vanderTogt_2022_tofacitinib <- function() {
  description <- paste(
    "One-compartment population PK model with zero-order oral absorption and",
    "first-order elimination for oral tofacitinib with and without",
    "pharmacokinetic boosting by cobicistat 150 mg once daily in adults with",
    "rheumatoid arthritis or psoriatic arthritis (the PRACTICAL study,",
    "van der Togt 2022). Total apparent oral clearance is the sum of a",
    "non-renal baseline arm (14.6 L/h at 70 kg, reduced by 39.1% during",
    "cobicistat boosting) and a linear renal arm (0.0531 L/h per mL/min of",
    "baseline CKD-EPI eGFR), scaled allometrically to 70 kg (exponents 0.75",
    "on clearance and 1 on apparent volume 91.4 L). Zero-order absorption",
    "duration is fixed to 0.352 h from the FDA 2011 review (dose records",
    "require rate = -2). Cobicistat increases relative oral bioavailability by",
    "23%. Inter-individual variability is log-normal on total clearance (31%)",
    "and on relative bioavailability separately without (32.2%) and with",
    "(21%) cobicistat boosting. Residual unexplained variability is not",
    "reported in the source and is carried as fixed(0).",
    sep = " "
  )
  reference <- paste(
    "van der Togt CJT, Verhoef LM, van den Bemt BJF, den Broeder N,",
    "ter Heine R, den Broeder AA. Pharmacokinetic boosting to enable a",
    "once-daily reduced dose of tofacitinib in patients with rheumatoid",
    "arthritis and psoriatic arthritis (the PRACTICAL study).",
    "Ther Adv Musculoskelet Dis. 2022;14:1759720X221142277.",
    "doi:10.1177/1759720X221142277. PMID: 36533097. PMCID: PMC9749037.",
    sep = " "
  )
  vignette <- "vanderTogt_2022_tofacitinib"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")
  dosing <- c("central")

  compartmentData <- list(
    central = list(
      analyte = "tofacitinib",
      units = "mg",
      specimen = "plasma",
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
        "Allometric scaling to a standard body weight of 70 kg following",
        "Anderson and Holford 2008 (Methods, 'Pharmacokinetic analysis'):",
        "a priori exponents 0.75 on apparent clearance and 1 on apparent",
        "volume of distribution. Cohort mean 85 kg (SD 21, Table 1).",
        sep = " "
      ),
      source_name = "weight"
    ),
    CRCL = list(
      description = "Baseline CKD-EPI estimated glomerular filtration rate (eGFR)",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Baseline CKD-EPI eGFR (Table 1 reports 'GFR calculated by CKD-epi",
        "(ml/min/1.73 m2)' with median 88, IQR 73-90; height and BSA are not",
        "reported and no BSA de-indexing is described). Results prose states",
        "clearance increases by 0.0531 L/h per mL/min increase in eGFR",
        "above the non-renal baseline clearance of 14.6 L/h. Enters as an",
        "uncentred linear renal clearance arm inside the allometrically",
        "scaled total clearance, matching the Table 1 BSA-normalized scale.",
        sep = " "
      ),
      source_name = "eGFR"
    ),
    CONMED_COBICISTAT = list(
      description = "Concomitant cobicistat 150 mg once-daily pharmacokinetic boosting indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (tofacitinib 5 mg BID monotherapy, unboosted control)",
      notes = paste(
        "1 = boosted intervention regimen (tofacitinib 5 mg + cobicistat",
        "150 mg QD simultaneously), 0 = control regimen (tofacitinib 5 mg",
        "BID alone). Estimated from a within-subject crossover design",
        "(n = 25 completing both PK days), so it is a pure drug-drug",
        "interaction effect not confounded with dose level (the change from",
        "5 mg BID to 5 mg QD is carried by the dosing schedule, not by this",
        "indicator). Reduces non-renal baseline clearance by 39.1%, increases",
        "relative oral bioavailability by 23%, and switches the",
        "bioavailability IIV variance from 32.2% CV (unboosted) to 21% CV",
        "(boosted). Time-varying within a subject in crossover simulations.",
        sep = " "
      ),
      source_name = "cobicistat"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 27L,
    n_studies = 1L,
    age_median = "59 years (IQR 49-67)",
    weight_mean = "85 kg (SD 21)",
    sex_female_pct = 56,
    disease_state = paste(
      "Rheumatoid arthritis (17/27, 63%; 14/17 RF and/or ACPA positive) and",
      "psoriatic arthritis (10/27, 37%); disease duration median 11 years",
      "(IQR 4-18); baseline DAS28-CRP mean 3.27 (SD 1.41); 22/27 (81%)",
      "tofacitinib starters (use <= 3 months).",
      sep = " "
    ),
    renal_function = paste(
      "Baseline CKD-EPI eGFR median 88 mL/min/1.73 m^2 (IQR 73-90);",
      "baseline serum creatinine median 72 umol/L (IQR 59-87), rising to",
      "80 umol/L (IQR 74-92) during cobicistat use (Tables 1-2).",
      sep = " "
    ),
    dose_range = paste(
      "Oral tofacitinib 5 mg BID for >= 14 days (control), switched to",
      "oral tofacitinib 5 mg + cobicistat 150 mg QD simultaneously for",
      "2-6 weeks (intervention).",
      sep = " "
    ),
    co_medication = paste(
      "Concomitant csDMARDs in 8/27 (30%: methotrexate 4, leflunomide 4);",
      "CYP3A-interacting co-medications excluded or replaced prior to",
      "inclusion (simvastatin/atorvastatin replaced by pravastatin in 5,",
      "amlodipine replaced in 2, metoprolol replaced by bisoprolol in 1).",
      sep = " "
    ),
    regions = "The Netherlands (Sint Maartenskliniek, Ubbergen)",
    notes = paste(
      "Baseline demographics from van der Togt 2022 Table 1 (n = 27",
      "completing at least one PK sampling day; 30 enrolled, 25 completed",
      "both sampling days and entered the primary bioequivalence analysis).",
      "Open-label non-randomized within-group crossover study (Netherlands",
      "Trial Register NL7766). Rich steady-state plasma sampling pre-dose",
      "and at 0.5, 1, 2, 3, 4, 6, 9, 12 h (plus 24 h during intervention).",
      sep = " "
    )
  )

  ini({
    # Structural PK parameters at standard 70 kg body weight (van der Togt
    # 2022 Results, 'Pharmacokinetic parameters').
    lcl_nonrenal <- log(14.6)
    label("Baseline apparent non-renal oral clearance at 70 kg without cobicistat (L/h)") # Results 'Pharmacokinetic parameters': baseline apparent oral clearance (in absence of renal function) = 14.6 L/h (RSE 23%)

    lvc <- log(91.4)
    label("Apparent volume of distribution at 70 kg (L)") # Results 'Pharmacokinetic parameters': Volume of distribution = 91.4 L (RSE 7%)

    # Duration of zero-order oral absorption fixed from the manufacturer's
    # popPK model (FDA 2011 Clinical Pharmacology and Biopharmaceutics Review,
    # ref 21) because rapid absorption and limited early sampling prevented
    # estimation.
    ld1 <- fixed(log(0.352))
    label("Duration of zero-order oral absorption, from FDA 2011 (h)") # Results 'Pharmacokinetic parameters': fixed to 0.352 h, based on manufacturer popPK parameters (ref 21)

    # Relative oral bioavailability anchored at 1 for unboosted tofacitinib.
    lfcentral <- fixed(log(1))
    label("Relative oral bioavailability without cobicistat (fraction)") # Structural reference anchor F = 1 for unboosted control

    # A priori theory-based allometric scaling to 70 kg (Anderson & Holford
    # 2008, ref 22; Methods 'Pharmacokinetic analysis').
    cov_wt_cl <- fixed(0.75)
    label("Allometric body-weight exponent on apparent clearance (unitless)") # Methods 'Pharmacokinetic analysis': allometrically scaled to 70 kg (Anderson & Holford 2008, ref 22)

    cov_wt_vc <- fixed(1)
    label("Allometric body-weight exponent on apparent volume of distribution (unitless)") # Methods 'Pharmacokinetic analysis': allometrically scaled to 70 kg (Anderson & Holford 2008, ref 22)

    # Covariate effects on clearance and relative bioavailability.
    cov_crcl_cl_renal <- 0.0531
    label("Linear increase in apparent clearance per unit baseline eGFR (L/h/(mL/min))") # Results 'Pharmacokinetic parameters': increased by 0.0531 L/h per mL/min increase in eGFR (RSE 54%)

    cov_conmed_cobicistat_cl_nonrenal <- -0.391
    label("Fractional change in baseline non-renal clearance with cobicistat boosting (unitless)") # Results 'Pharmacokinetic parameters': Baseline clearance decreased with 39.1% (RSE 10%) as a result of boosting

    cov_conmed_cobicistat_fcentral <- 0.23
    label("Fractional increase in relative oral bioavailability with cobicistat boosting (unitless)") # Results 'Pharmacokinetic parameters': Relative oral bioavailability increased by 23% (RSE 6%) as a result of boosting

    # Inter-individual variability (log-normal variance omega^2 = log(1 + CV^2)).
    # Separate bioavailability random effects without and with cobicistat
    # boosting match the paper's regimen-specific IIV reporting and crossover
    # GMR 90% CI width (75-96% for n = 25).
    etalcl ~ 0.091759                    # Results 'Pharmacokinetic parameters': IIV in clearance = 31% (RSE 29%); log(1 + 0.31^2) = 0.091759
    etalfcentral_nocobicistat ~ 0.098657 # Results 'Pharmacokinetic parameters': IIV in relative F without boosting = 32.2% (RSE 30.9%); log(1 + 0.322^2) = 0.098657
    etalfcentral_cobicistat ~ 0.043155   # Results 'Pharmacokinetic parameters': IIV in relative F with boosting = 21% (RSE 73%); log(1 + 0.21^2) = 0.043155

    # Residual unexplained variability is not reported anywhere in the source
    # paper or its supplementary files; carried as fixed(0) rather than
    # invented.
    propSd <- fixed(0)
    label("Proportional residual error SD; 0, not reported in source (fraction)") # Not reported in van der Togt 2022 or supplements
  })

  model({
    # 1. Allometric scaling factors referenced to 70 kg (Anderson & Holford 2008).
    allom_cl <- (WT / 70)^cov_wt_cl
    allom_vc <- (WT / 70)^cov_wt_vc

    # 2. Individual PK parameters.
    # Cobicistat inhibits CYP3A-mediated non-renal baseline clearance by 39.1%
    # while leaving the renal eGFR clearance arm unchanged.
    cl_nonrenal <- exp(lcl_nonrenal) * (1 + cov_conmed_cobicistat_cl_nonrenal * CONMED_COBICISTAT)
    cl_renal <- cov_crcl_cl_renal * CRCL
    cl <- (cl_nonrenal + cl_renal) * allom_cl * exp(etalcl)

    vc <- exp(lvc) * allom_vc
    d1 <- exp(ld1)

    # 3. Micro-constant.
    kel <- cl / vc

    # 4. One-compartment disposition with zero-order oral absorption directly
    # into central. Dose records must supply rate = -2 so rxode2 applies the
    # modelled duration dur(central) = d1.
    d/dt(central) <- -kel * central
    dur(central) <- d1

    # 5. Relative oral bioavailability: +23% with cobicistat boosting and
    # regimen-specific log-normal IIV.
    eta_f <- (1 - CONMED_COBICISTAT) * etalfcentral_nocobicistat +
      CONMED_COBICISTAT * etalfcentral_cobicistat
    f(central) <- exp(lfcentral) * (1 + cov_conmed_cobicistat_fcentral * CONMED_COBICISTAT) * exp(eta_f)

    # 6. Observation: dose in mg and vc in L give mg/L; multiply by 1000 for
    # ng/mL (units of reported Cavg,ss in Results).
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
