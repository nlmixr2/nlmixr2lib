Wallenburg_2021_flucloxacillin <- function() {
  description <- "Two-compartment integral total/unbound population PK model for intravenous flucloxacillin in critically ill adults (Wallenburg 2021). The disposition is carried on the UNBOUND concentration Cu = central/V1 with linear unbound clearance and linear intercompartmental exchange; the measured TOTAL plasma concentration is reconstructed as Cc = Cu + Bmax * Cu / (Kd + Cu), a single saturable binding site whose capacity Bmax rises linearly with serum albumin. Unbound clearance is a non-renal intercept plus a linear term in 24-hour urine creatinine clearance; all clearances and volumes are allometrically scaled to a fat-free mass of 58.2 kg (exponents 0.75 and 1, fixed). Total and unbound concentrations are both observed endpoints, each with proportional residual error. Inter-individual variability on CL, V1 and Bmax, and inter-occasion variability on CL."
  reference <- "Wallenburg E, ter Heine R, de Lange DW, van Leeuwen H, Schouten JA, ten Oever J, Kolwijck E, Burger DM, Pickkers P, Gieling EM, de Maat MM, Frenzel T, Bruggemann RJ. High unbound flucloxacillin fraction in critically ill patients. J Antimicrob Chemother. 2021;76(12):3220-3228. doi:10.1093/jac/dkab314. PMCID PMC8598283. Binding equations from Methods Equations 1-2; covariate equations from Results Equations 3-4; parameter estimates from Table 2 ('urinary CLCR (final model)' column); allometric scaling from Methods 'Pharmacokinetic analysis'."
  vignette <- "Wallenburg_2021_flucloxacillin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    CRCL = list(
      description = "Creatinine clearance MEASURED from a 24-hour urine collection, raw mL/min, NOT BSA-normalized",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters unbound clearance linearly with no reference value: CL = theta_CLnon-renal + CLCR * theta_CLrenal (Results Equation 4), the 24-hour urine CLCR being the eGFR variant retained in the final model (largest OFV drop, -16.54; Table 2). The paper reports the measured clearance in mL/min without BSA normalisation (Table 1 '24 h urine CLCR (mL/min)', median 65, range 0-273), so the raw value is used. Values of 0 (anuric patients) are valid and leave only the non-renal arm.",
      source_name = "24 h urine CLCR"
    ),
    ALB = list(
      description = "Serum albumin concentration",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters the binding capacity linearly with no reference value: Bmax = theta_Bmax + serum albumin * theta_alb (Results Equation 3). Table 1: median 18 g/L (range 8-30); 28 of 33 patients had albumin below 25 g/L, and the Discussion cautions against extrapolating above 30 g/L. Changes TOTAL but not unbound concentrations.",
      source_name = "serum albumin"
    ),
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Not a covariate in its own right; enters only through the fat-free mass derived inside model() from WT, HT and SEXF (Janmahasatian equation, the fat-free mass of the cited Holford and Anderson 2017 size theory). Table 1: median 79 kg (range 53-135).",
      source_name = "total body weight"
    ),
    HT = list(
      description = "Body height",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters only through the derived fat-free mass; supplied in CENTIMETRES (model() divides by 100 for BMI). Table 1: median 176 cm (range 159-192).",
      source_name = "height"
    ),
    SEXF = list(
      description = "Biological sex indicator, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Enters only through the sex-specific coefficients of the Janmahasatian fat-free mass equation; no fitted sex effect. Table 1: 9 of 33 patients female.",
      source_name = "sex"
    ),
    OCC = list(
      description = "Occasion index for inter-occasion variability on CL",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = "Decomposed inside model() into the indicators occ1 and occ2 that select the per-occasion IOV eta on CL. The study sampled each patient on two occasions 48 h apart (Day 1 and Day 3; Methods 'Study design justification'), so OCC = 1 for the first sampling day and OCC = 2 for the second. Records outside 1-2 receive no IOV because both indicators evaluate to zero.",
      source_name = "occasion"
    )
  )

  covariatesDataExcluded <- list(
    RRT_CRRT_STATUS = list(
      description = "Continuous renal replacement therapy indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 = no CRRT",
      notes = "Tested as a covariate on clearance and not identified (Results; Discussion, n = 7 on CRRT)."
    ),
    BUN = list(
      description = "Blood urea nitrogen",
      units = "mmol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested on Bmax and not identified (Results). Table 1: median 12 mmol/L (range 3-34)."
    ),
    TBILI = list(
      description = "Total bilirubin",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested on Bmax and not identified (Results). Table 1: median 5 umol/L (range 2-81)."
    ),
    CYSC = list(
      description = "Serum cystatin C",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Entered the CKD-EPIcysC and CKD-EPIcreat-cysC eGFR candidates on clearance (Table 2), both inferior to the 24-hour urine CLCR. Table 1: median 1.46 mg/L (range 0.79-8.24)."
    )
  )

  compartmentData <- list(
    central = list(
      analyte = "flucloxacillin (unbound)",
      units = "mg",
      specimen = "plasma",
      verified = TRUE,
      notes = "Holds the UNBOUND flucloxacillin amount; dividing by V1 gives the unbound plasma concentration Cu. Methods: 'The pharmacokinetic parameters were estimated from the unbound flucloxacillin concentrations', with the total concentration reconstructed from Cu by Equations 1-2."
    ),
    peripheral1 = list(
      analyte = "flucloxacillin (unbound)",
      units = "mg",
      specimen = "plasma",
      verified = TRUE,
      notes = "Unbound-referenced peripheral compartment of the two-compartment model (Results 'A two-compartmental linear pharmacokinetic model fitted the data best'); V2 and Q are unbound parameters."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 33,
    n_studies = 1,
    age_range = "30-83 years",
    age_median = "59 years",
    weight_range = "53-135 kg",
    weight_median = "79 kg",
    height_range = "159-192 cm (median 176)",
    sex_female_pct = 27.3,
    race_ethnicity = "Not reported",
    disease_state = "Critically ill adults in the ICU treated with intravenous flucloxacillin, mostly for Staphylococcus aureus bacteraemia, skin infection, pneumonia or endocarditis; APACHE II median 19 (range 7-42), SOFA median 9 (2-24); 7 on continuous renal replacement therapy.",
    renal_function = "24-hour urine creatinine clearance median 65 mL/min (range 0-273); serum creatinine median 106 umol/L (38-352); cystatin C median 1.46 mg/L (0.79-8.24).",
    albumin = "Serum albumin median 18 g/L (range 8-30); 85% (28/33) below 25 g/L.",
    dose_range = "4-12 g/day as intermittent infusion (23 patients; every 4-6 h, infusion < 60 min) or continuous infusion (10 patients); daily doses 4 g (n = 4), 6 g (10), 8 g (1), 9 g (1), 12 g (17).",
    regions = "The Netherlands (three ICUs: Radboud university medical center and Canisius Wilhelmina Hospital, Nijmegen; Rijnstate, Arnhem)",
    notes = "Prospective observational multicentre study (NCT02993575). Sampling on two occasions 48 h apart; 238 total and 235 unbound plasma concentrations by UPLC-MS/MS with ultrafiltration at 37 C. Observed unbound fraction median 18.9% (range 7.0-71.7%), unbound concentrations 0.2-110 mg/L. Demographics in Table 1. NONMEM 7.4.1, FOCE-I; parameter precision by sampling importance resampling."
  )

  ini({
    # ------------------------------------------------------------------
    # Unbound disposition (Table 2, 'urinary CLCR (final model)' column;
    # estimate (95% CI)). All parameters are UNBOUND-referenced and are
    # the values at the standard fat-free mass of 58.2 kg (Methods: 'All
    # clearance and volume parameters were allometrically scaled to a
    # standardized fat-free mass of 58.2 kg ... with allometric exponents
    # of 0.75 and 1, respectively').
    # ------------------------------------------------------------------
    lcl_nonrenal <- log(16.7); label("Non-renal unbound clearance at CRCL = 0 (L/h)") # Table 2 final model 'theta CLnon-renal' = 16.7 L/h (11.7-23.5); Equation 4
    cov_crcl_cl <- 0.32; label("Linear slope of unbound CL on 24-h urine CRCL (L/h/(mL/min))") # Table 2 final model 'theta CLrenal' = 0.32 L/h/mL/min (0.20-0.46); Equation 4
    lvc <- log(64.3); label("Unbound central volume of distribution V1 (L)") # Table 2 final model V1 = 64.3 L (47.8-92.9)
    lq <- log(29.7); label("Unbound intercompartmental clearance Q (L/h)") # Table 2 final model Q = 29.7 L/h (21.2-40.2)
    lvp <- log(33.2); label("Unbound peripheral volume of distribution V2 (L)") # Table 2 final model V2 = 33.2 L (25.1-44.7)

    # Allometric exponents, imposed a priori (Methods 'Pharmacokinetic
    # analysis'): 0.75 for clearances (CL, Q), 1 for volumes (V1, V2).
    cov_ffm_cl_q <- fixed(0.75); label("Allometric exponent of (FFM / 58.2) on CL and Q (unitless)") # Methods: exponent 0.75 for clearance parameters, a priori
    cov_ffm_vc_vp <- fixed(1); label("Allometric exponent of (FFM / 58.2) on V1 and V2 (unitless)") # Methods: exponent 1 for volume parameters, a priori

    # ------------------------------------------------------------------
    # Saturable binding (Methods Equations 1-2; Results Equation 3).
    # Bmax and Kd are in mg/L as printed in Table 2.
    # ------------------------------------------------------------------
    lkd_pb <- log(20.3); label("Equilibrium dissociation constant Kd (mg/L)") # Table 2 final model Kd = 20.3 mg/L (15.1-28.3)
    lbmax_pb <- log(72.8); label("Intercept of the maximum binding capacity Bmax at ALB = 0 (mg/L)") # Table 2 final model 'theta Bmax' = 72.8 mg/L (38.1-114); Equation 3
    cov_alb_bmax_pb <- 3.47; label("Linear slope of Bmax on serum albumin (mg/L/(g/L))") # Table 2 final model 'theta albumin' = 3.47 (1.30-5.83); Equation 3

    # ------------------------------------------------------------------
    # Inter-individual and inter-occasion variability (Table 2 final
    # model, %). Methods: 'The inter- and intra-individual variability was
    # assumed to be log-normally distributed'; the %CV formula is not
    # stated, so the exact log-normal CV is assumed,
    # omega^2 = log(1 + CV^2). No covariance is reported.
    # ------------------------------------------------------------------
    etalcl ~ log(1 + 0.644^2) # Table 2 final model 'IIVCL' = 64.4% (45.6-90.3)
    etalvc ~ log(1 + 1.53^2) # Table 2 final model 'IIVV1' = 153% (95.5-256)
    etalbmax_pb ~ log(1 + 0.255^2) # Table 2 final model 'IIVBmax' = 25.5% (18.9-33.0)

    # IOV on CL over the two sampling occasions (Day 1 and Day 3). The
    # second occasion repeats the same variance, the analogue of NONMEM's
    # $OMEGA BLOCK(1) SAME, and is therefore fixed().
    etaiov_lcl_1 ~ log(1 + 0.290^2) # Table 2 final model 'IOVCL' = 29.0% (15.0-49.4)
    etaiov_lcl_2 ~ fixed(log(1 + 0.290^2)) # same variance as occasion 1 (SAME)

    # ------------------------------------------------------------------
    # Residual error: separate proportional models for total and unbound
    # concentrations (Results 'Flucloxacillin pharmacokinetics'); the
    # residual correlation could not be estimated. Cc (total) takes the
    # suffix-free name.
    # ------------------------------------------------------------------
    propSd <- 0.205; label("Proportional residual SD on total concentration Cc (fraction)") # Table 2 final model 'Residual error total' = 20.5% (18.5-22.9)
    propSd_Cc_unbound <- 0.217; label("Proportional residual SD on unbound concentration Cu (fraction)") # Table 2 final model 'Residual error unbound' = 21.7% (19.4-24.6)
  })

  model({
    # 1. Fat-free mass (Janmahasatian et al., Clin Pharmacokinet
    #    2005;44:1051-1065), the size descriptor of the cited Holford and
    #    Anderson 2017 allometric theory, in the sex-branch-interpolation
    #    form: male 9270*WT/(6680 + 216*BMI), female 9270*WT/(8780 + 244*BMI).
    #    The 58.2 kg reference is the literal value printed in Methods.
    bmi_i <- WT / (HT / 100)^2
    ffm_male <- 9270 * WT / (6680 + 216 * bmi_i)
    ffm_fem <- 9270 * WT / (8780 + 244 * bmi_i)
    ffm_i <- ffm_male + SEXF * (ffm_fem - ffm_male)
    allom_cl <- (ffm_i / 58.2)^cov_ffm_cl_q
    allom_v <- (ffm_i / 58.2)^cov_ffm_vc_vp

    # 2. Inter-occasion term on CL.
    occ1 <- (OCC == 1)
    occ2 <- (OCC == 2)
    iov_cl <- occ1 * etaiov_lcl_1 + occ2 * etaiov_lcl_2

    # 3. Individual unbound disposition parameters. Equation 4,
    #    CL = theta_CLnon-renal + CLCR * theta_CLrenal, scaled as a whole by
    #    the allometric clearance factor, with log-normal IIV and IOV.
    cl <- (exp(lcl_nonrenal) + cov_crcl_cl * CRCL) * allom_cl * exp(etalcl + iov_cl)
    vc <- exp(lvc + etalvc) * allom_v
    vp <- exp(lvp) * allom_v
    q <- exp(lq) * allom_cl

    # 4. Binding capacity linear in serum albumin (Equation 3) with
    #    log-normal IIV on the whole Bmax, and the dissociation constant.
    bmax_pb <- (exp(lbmax_pb) + cov_alb_bmax_pb * ALB) * exp(etalbmax_pb)
    kd_pb <- exp(lkd_pb)

    # 5. Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 6. Two-compartment ODE system on the UNBOUND amount; intravenous
    #    (intermittent or continuous) infusions enter central directly.
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 7. Observations. Equations 1-2: Ctotal = Cu + Cu * Bmax / (Kd + Cu).
    Cc_unbound <- central / vc
    Cc <- Cc_unbound + bmax_pb * Cc_unbound / (kd_pb + Cc_unbound)

    Cc ~ prop(propSd)
    Cc_unbound ~ prop(propSd_Cc_unbound)
  })
}
