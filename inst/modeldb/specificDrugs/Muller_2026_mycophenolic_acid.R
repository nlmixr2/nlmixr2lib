Muller_2026_mycophenolic_acid <- function() {
  description <- "Two-compartment population PK model with first-order absorption for mycophenolic acid (MPA) after oral mycophenolate mofetil (MMF) in a real-world therapeutic-drug-monitoring cohort of children, adolescents and young adults (1.6-23.5 years), predominantly with renal disease (kidney transplant, nephrotic syndrome) (Muller 2026). Fixed allometric scaling to 70 kg on all disposition parameters (exponent 0.75 on CL/F and Q/F, 1 on Vc/F and Vp/F); apparent clearance additionally falls with serum albumin as (44/ALB)^1.63 and rises with eGFR (Counahan-Barratt) as (eGFR/107)^0.317. ka fixed at 5.16 1/h. Exponential IIV on CL/F and Q/F, inter-occasion variability on CL/F, and a combined additive + proportional residual error. Doses are in mg of MMF; the MMF-to-MPA conversion is implicit in the apparent parameters."
  reference <- paste(
    "Muller C, Yang W, Omrani P, Hackl A, Punt NC, Hellmich M, Ehren R,",
    "Muller-Ohrem C, Fuhr U, Weber LT. Real-World Pharmacokinetics of Mycophenolic Acid",
    "and Comparison of Exposure from Young Children to Young Adults.",
    "Pharmaceutics. 2026;18(11):1351. doi:10.3390/pharmaceutics18111351.",
    "Estimates are Table 2 (final model); the model structure follows the",
    "NONMEM control file in the Supplementary Materials (Appendix).",
    sep = " "
  )
  vignette <- "Muller_2026_mycophenolic_acid"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Recorded at each TDM occasion. Fixed allometric scaling referenced to 70 kg: exponent 0.75 on CL/F and Q/F, 1 on Vc/F and Vp/F (Table S1 footnote b; control file THETA(8)-THETA(11) FIX). Cohort median 35 kg (range 8.5-177 kg; Table 1).",
      source_name = "WT"
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Recorded at each TDM occasion; enters CL/F as the power function (44 / ALB)^1.63, so higher albumin lowers apparent clearance. 44 g/L is the cohort median (Table 1). Missing values (3.7% of occasions) were imputed with the median by the authors.",
      source_name = "ALB"
    ),
    CRCL = list(
      description = "Estimated glomerular filtration rate (Counahan-Barratt equation)",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "eGFR computed with the Counahan-Barratt paediatric serum-creatinine equation (Table 1 footnote, reference 14); BSA-normalised. Enters CL/F as the power function (CRCL / 107)^0.317, 107 mL/min/1.73 m^2 being the cohort median (Table 1). The NONMEM control file carries it in the column named CRCL.",
      source_name = "eGFR (control-file column CRCL)"
    ),
    OCC = list(
      description = "TDM occasion index for inter-occasion variability on CL/F",
      units = "(count)",
      type = "categorical",
      reference_category = "n/a -- nesting level of the inter-occasion random effect",
      notes = "Each TDM occasion (a steady-state sampling day with trough, 0.5 h and 2 h samples) is one occasion. The NONMEM control file assigns one IOV eta to each of OCC = 1, 2, 3 and a fourth shared eta to every OCC >= 4, so set OCC to pmin(OCC, 4) to reproduce the fitted structure. Consumed by the ini() nesting syntax 'etaiov_lcl ~ ... | OCC', not by a model() expression. rxode2 draws the occasion effect per subject and occasion only when at least one subject has two or more OCC levels; if the whole event table has a single level, rxSolve() fails.",
      source_name = "OCC"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested in the stepwise covariate search on CL/F and Q/F but not retained; body-weight allometry absorbed the age trend (Results 3.2, Discussion 4.2).",
      source_name = "AGE"
    ),
    SEXF = list(
      description = "Biological sex (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Tested but not retained (Results 3.2).",
      source_name = "SEX"
    ),
    WBC = list(
      description = "Leucocyte count",
      units = "10^9 cells/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested but not retained (Results 3.2).",
      source_name = "LEUK"
    ),
    CONMED_CSA = list(
      description = "Concomitant cyclosporine",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no cyclosporine)",
      notes = "Tested as a linear effect; associated with 17% higher CL/F during forward inclusion but dropped in backward elimination (dOFV 6.18 < 6.63; RSE 42.2%) (Discussion 4.2).",
      source_name = "CICL"
    ),
    CONMED_TACROLIMUS = list(
      description = "Concomitant tacrolimus",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no tacrolimus)",
      notes = "Significant after albumin (dOFV -15.8) but no longer after eGFR entered the CL/F model (Discussion 4.2).",
      source_name = "TACR"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "mycophenolate mofetil", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "mycophenolic acid", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "mycophenolic acid", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 169L,
    n_studies = 1L,
    n_observations = 1368L,
    n_occasions = 456L,
    age_range = "1.6-23.5 years",
    age_median = "10.9 years",
    weight_range = "8.5-177 kg",
    weight_median = "35 kg",
    sex_female_pct = 39.6,
    disease_state = "Paediatric and young-adult outpatients of a paediatric nephrology unit receiving MMF: kidney transplant recipients (40.2%), nephrotic syndrome (33.7%), IgA nephritis (9.5%), autoimmune disease (SLE / lupus nephritis / other, 8.3%), other transplants, haemolytic uraemic syndrome and other renal diseases. Median eGFR 107 (11.6-255) mL/min/1.73 m^2; median albumin 44 (16-53) g/L.",
    dose_range = "Oral MMF twice daily, 100-1500 mg per 12 h (median 500 mg; 204-2190 mg/m^2/day, median 800); two adolescents received enteric-coated mycophenolate sodium. Concomitant cyclosporine on 16.7% and tacrolimus on 38.4% of occasions.",
    regions = "University Hospital of Cologne, Germany (single centre)",
    notes = "Retrospective TDM data: steady-state samples at trough, 0.5 h and 2 h post-dose on 456 occasions (1-4+ per patient); all concentrations above the LLOQ of 0.03 mg/L (LC-MS/MS). Demographics from Table 1. Fitted in NONMEM 7.5 with FOCE-I."
  )

  ini({
    lka <- fixed(log(5.16)); label("First-order absorption rate constant ka (1/h)") # Table 2 'ka (/h) 5.16 FIX'; control file THETA(3) 5.16 FIX; value from Zhao 2010 (paper ref 19, see Zhao_2010_mycophenolic_acid)
    lcl <- log(13.5); label("Apparent clearance CL/F for a 70 kg patient at ALB 44 g/L and eGFR 107 mL/min/1.73 m^2 (L/h)") # Table 2 CL/F = 13.5 L/h (RSE 5.20%)
    lvc <- log(5.09); label("Apparent central volume Vc/F for a 70 kg patient (L)") # Table 2 Vc/F = 5.09 L (RSE 36.9%)
    lq <- log(40.6); label("Apparent intercompartmental clearance Q/F for a 70 kg patient (L/h)") # Table 2 Q/F = 40.6 L/h (RSE 17.5%)
    lvp <- log(142); label("Apparent peripheral volume Vp/F for a 70 kg patient (L)") # Table 2 Vp/F = 142 L (RSE 8.60%)

    cov_wt_cl <- fixed(0.75); label("Allometric exponent of body weight on CL/F (unitless)") # Table S1 footnote b; control file THETA(8) 0.75 FIX
    cov_wt_vc <- fixed(1); label("Allometric exponent of body weight on Vc/F (unitless)") # Table S1 footnote b; control file THETA(9) 1 FIX
    cov_wt_q <- fixed(0.75); label("Allometric exponent of body weight on Q/F (unitless)") # Table S1 footnote b; control file THETA(10) 0.75 FIX
    cov_wt_vp <- fixed(1); label("Allometric exponent of body weight on Vp/F (unitless)") # Table S1 footnote b; control file THETA(11) 1 FIX

    cov_alb_cl <- 1.63; label("Power exponent of (44 / albumin) on CL/F (unitless)") # Table 2 'Effect of albumin on CL/F' = 1.63 (RSE 9.40%); form (44/ALB)^THETA(12) from the Table 2 footnote and control file
    cov_crcl_cl <- 0.317; label("Power exponent of (eGFR / 107) on CL/F (unitless)") # Table 2 'Effect of eGFR on CL/F' = 0.317 (RSE 24.8%); form (CRCL/107)^THETA(13)

    etalcl ~ 0.09063 # Table 2 IIV CL/F 30.8% CV; omega^2 = log(1 + 0.308^2)
    etalq ~ 0.1561 # Table 2 IIV Q/F 41.1% CV; omega^2 = log(1 + 0.411^2)
    etaiov_lcl ~ 0.07496 | OCC # Table 2 IOV CL/F 27.9% CV; omega^2 = log(1 + 0.279^2); control file ETA(6)-ETA(9) with BLOCK(1) SAME, OCC >= 4 sharing one eta

    propSd <- 0.46; label("Proportional residual error (fraction)") # Table 2 'Proportional error 46.0%'; control file THETA(6) 'Prop.RE (sd)'
    addSd <- 0.215; label("Additive residual error (mg/L)") # Table 2 'Additive error (mg/L) 0.215'; control file THETA(7) 'Add.RE (sd)'
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl + etalcl + etaiov_lcl) * (WT / 70)^cov_wt_cl * (44 / ALB)^cov_alb_cl * (CRCL / 107)^cov_crcl_cl
    vc <- exp(lvc) * (WT / 70)^cov_wt_vc
    q <- exp(lq + etalq) * (WT / 70)^cov_wt_q
    vp <- exp(lvp) * (WT / 70)^cov_wt_vp

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d / dt(depot) <- -ka * depot
    d / dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d / dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Control file $ERROR: W = SQRT(THETA(6)^2 * IPRED^2 + THETA(7)^2), i.e.
    # the variances of the two components add (nlmixr2 combined2).
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd) + combined2()
  })
}
