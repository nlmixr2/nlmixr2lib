Moes_2014_tacrolimus <- function() {
  description <- "Two-compartment population PK model for oral twice-daily tacrolimus (Prograft) in adult renal transplant recipients (Moes 2014), with first-order absorption after a lag time, first-order elimination, bioavailability fixed at 0.23 and peripheral volume fixed at 500 L, a CYP3A5 expresser effect on CL/F (+52% for CYP3A5*1 carriers), a hematocrit power effect on CL/F (reference 34.1%), and higher bioavailability (+31.4%) at a prednisolone dose <= 25 mg/day. Log-normal IIV on CL, Vc and bioavailability, two-occasion inter-occasion variability on bioavailability, and proportional residual error on whole-blood concentrations."
  reference <- "Moes DJAR, Swen JJ, den Hartigh J, van der Straaten T, van der Heide JJH, Sanders JS, Bemelman FJ, de Fijter JW, Guchelaar HJ. Effect of CYP3A4*22, CYP3A5*3, and CYP3A Combined Genotypes on Cyclosporine, Everolimus, and Tacrolimus Pharmacokinetics in Renal Transplantation. CPT Pharmacometrics Syst Pharmacol. 2014;3(2):e100. doi:10.1038/psp.2013.78"
  vignette <- "Moes_2014_cyp3a_immunosuppressants"
  units <- list(time = "h", dosing = "mg", concentration = "ug/L")

  covariateData <- list(
    CYP3A5_EXPR = list(
      description = "CYP3A5 expresser indicator: 1 = at least one CYP3A5*1 allele (*1/*1 or *1/*3), 0 = *3/*3",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (CYP3A5 *3/*3 nonexpresser)",
      notes = "Control stream column CYP3A53 coded 1 = no increased-activity allele, 2 = one, 3 = two; the effect applies when CYP3A53 > 1, so CYP3A5_EXPR = as.integer(CYP3A53 > 1). Cohort: 79 *3/*3, 18 *1/*3, 4 *1/*1 (Table 2).",
      source_name = "CYP3A53"
    ),
    HCT = list(
      description = "Hematocrit",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = "The control stream uses hematocrit as a fraction, (HT/0.341)**THETA(10); the canonical column is in percent, so the reference is 34.1%. Time-varying. Cohort 0.34 +/- 0.04 L/L (Table 1).",
      source_name = "HT"
    ),
    PRED_DOSE = list(
      description = "Concomitant oral prednisolone daily dose",
      units = "mg/day",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying; tapered after transplantation from 50 mg twice daily intravenously to 10 mg/day orally (Methods). Collapsed inside model() to a low-dose indicator at <= 25 mg/day, which raises bioavailability by 31.4% (control stream PREDGROUP 1 = '>25 mg', 2 = '=25 mg', effect applied when PREDGROUP > 1; Table 4 row 'DDPR <= 25 mg').",
      source_name = "PREDGROUP"
    ),
    OCC = list(
      description = "Integer sampling-occasion index (1-2) for the inter-occasion variability on bioavailability",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = "The control stream defines two occasions (OCC = 1, 2: the first two therapeutic-drug-monitoring AUC profiles after transplantation, multiplexing ETA(4) and ETA(5)). OCC outside 1-2 (for example 0) switches the IOV off.",
      source_name = "OCC"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "tacrolimus", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "tacrolimus", units = "mg", specimen = "whole blood", verified = TRUE),
    peripheral1 = list(analyte = "tacrolimus", units = "mg", specimen = "whole blood", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 101L,
    n_studies = 1L,
    n_observations = 921L,
    age_range = "15-77 years",
    age_mean_sd = "51 +/- 14 years (Results text; Table 1 reports 50 +/- 14 years)",
    weight_range = "40-114 kg",
    weight_mean_sd = "76 +/- 14 kg (Table 1; the Results text reports 76 +/- 9 kg)",
    sex_female_pct = 44.6,
    race_ethnicity = c(Caucasian = 77, Mediterranean = 13, Asian = 9, Black = 1),
    disease_state = "Adult renal transplant recipients on tacrolimus (Prograft) + prednisolone + mycophenolate mofetil after basiliximab induction, studied at the first two therapeutic-drug-monitoring moments after transplantation (1-66 weeks, median 2 weeks).",
    dose_range = "Oral tacrolimus started at a fixed 5 mg twice daily and adjusted by AUC0-12h therapeutic drug monitoring (target 160 ug*h/L for the first 6 weeks, 120 ug*h/L thereafter); per-administration dose 4.2 +/- 1.7 mg (0.5-12 mg) (Table 1).",
    regions = "The Netherlands (Leiden University Medical Center).",
    hematocrit = "0.34 +/- 0.04 L/L (Table 1).",
    cyp3a_genotype = "CYP3A4*22: 92 *1/*1, 7 *1/*22, 2 *22/*22; CYP3A5*3: 79 *3/*3, 18 *1/*3, 4 *1/*1 (Table 2). Only CYP3A5 was retained in the final model.",
    assay = "Whole-blood tacrolimus by LC-MS/MS (Methods 'Bioanalytics').",
    sampling_design = "Steady-state AUC profiles (0-6 h) at the first two monitoring occasions; 9 +/- 2 samples per patient (Table 1).",
    notes = "Baseline characteristics from Table 1 and the Results 'Clinical details' paragraph (56 men, 45 women)."
  )

  ini({
    # Structural parameters: Moes 2014 Table 4 'Final model' column.
    # Bioavailability is fixed at 0.23, so CL, Vc, Q and Vp are the values the
    # model divides the bioavailable dose by (the paper labels them CL/F etc.).
    lka <- log(0.55); label("Absorption rate constant (1/h)") # Table 4 Final model Ka = 0.55 1/h (RSE 8%)
    lcl <- log(6.27); label("Clearance in a CYP3A5 nonexpresser at hematocrit 34.1% (L/h)") # Table 4 Final model CL/F = 6.27 L/h (RSE 6%)
    lvc <- log(25.5); label("Central volume of distribution (L)") # Table 4 Final model Vc/F = 25.5 L (RSE 20%)
    lq <- log(21); label("Intercompartmental clearance (L/h)") # Table 4 Final model Q/F = 21 L/h (RSE 11%)
    lvp <- fixed(log(500)); label("Peripheral volume of distribution (L)") # Table 4 'Vp/F (l) (fixed)' = 500; control stream $THETA 500 FIXED POPV3
    ltlag <- log(0.81); label("Absorption lag time (h)") # Table 4 Final model Lagtime = 0.81 h (RSE 7%)
    lfdepot <- fixed(log(0.23)); label("Oral bioavailability at prednisolone > 25 mg/day (fraction)") # Table 4 'F (fixed)' = 0.23; control stream $THETA 0.23 FIXED POPBIOAVAL

    # Covariate effects: Table 4 Final model; functional forms from the
    # control stream $PK block (supplementary model 3).
    cov_cyp3a5_expr_cl <- 0.52; label("Fractional increase in CL for CYP3A5*1 carriers (fraction)") # Table 4 'CYP3A5*3 on CL/F' = 0.52 (RSE 26%); $PK TVVCL = THETA(3)*(1+COV1), COV1 = THETA(8) if CYP3A53 > 1
    cov_hct_cl <- -0.587; label("Power exponent of hematocrit / 34.1% on CL (unitless)") # Table 4 'HTC on CL/F + IOV F' = -0.587 (RSE 35%); $PK TVCL = TVVCL*((HT/0.341)**THETA(10))
    cov_pred_dose_low_fdepot <- 0.314; label("Fractional increase in bioavailability at prednisolone <= 25 mg/day (fraction)") # Table 4 'DDPR <= 25 mg (IOV F)' = 0.314 (RSE 27%); $PK F1 = THETA(4)*EXP(ETA(3)+IOV)*(1+COV2), COV2 = THETA(9) if PREDGROUP > 1

    # IIV: Table 4 Final model, reported as CV%; omega^2 = log(1 + CV^2).
    # The control stream estimates a CL-Vc-F covariance block ($OMEGA
    # BLOCK(3)) whose final off-diagonals the paper does not report, so the
    # block is encoded diagonal.
    etalcl ~ log(1 + 0.391^2) # Table 4 Final model 'IIV CL/F (CV%)' = 39.1 (shrinkage 27%)
    etalvc ~ log(1 + 1.249^2) # Table 4 Final model 'IIV Vc/F (CV%)' = 124.9 (shrinkage 18%)
    etalfdepot ~ log(1 + 0.392^2) # Table 4 Final model 'IIV F (CV%)' = 39.2 (shrinkage 35%)

    # Inter-occasion variability on bioavailability, two occasions (control
    # stream $OMEGA BLOCK(1) followed by one BLOCK(1) SAME).
    etaiov_lfdepot_1 ~ log(1 + 0.293^2) # Table 4 Final model 'IOV F (CV%)' = 29.3 (shrinkage 25%)
    etaiov_lfdepot_2 ~ fixed(log(1 + 0.293^2)) # $OMEGA BLOCK(1) SAME

    # Residual error ($ERROR Y = F + F*ERR(1)); Table 4 reports it in %.
    propSd <- 0.174; label("Proportional residual SD (fraction)") # Table 4 Final model 'sigma1 (proportional error)' = 17.4 (RSE 5%)
  })

  model({
    # Low-dose prednisolone indicator (control stream PREDGROUP 2, '<= 25 mg')
    pred_low <- 0
    if (PRED_DOSE <= 25) pred_low <- 1

    # Two-occasion IOV on bioavailability
    iov_fdepot <- (OCC == 1) * etaiov_lfdepot_1 + (OCC == 2) * etaiov_lfdepot_2

    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * (1 + cov_cyp3a5_expr_cl * CYP3A5_EXPR) * (HCT / 34.1)^cov_hct_cl
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp)
    tlag <- exp(ltlag)
    fdepot <- exp(lfdepot + etalfdepot + iov_fdepot) * (1 + cov_pred_dose_low_fdepot * pred_low)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- fdepot
    alag(depot) <- tlag

    # Dose in mg and volume in L give mg/L; x 1000 reports ug/L.
    Cc <- central / vc * 1000
    Cc ~ prop(propSd)
  })
}
