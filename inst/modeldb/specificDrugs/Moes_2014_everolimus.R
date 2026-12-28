Moes_2014_everolimus <- function() {
  description <- "Two-compartment population PK model for oral everolimus (Certican) in stable adult renal transplant recipients 6-24 months after transplantation on everolimus + prednisolone (Moes 2014), with first-order absorption after a lag time, first-order elimination, bioavailability fixed at 1, an ideal-body-weight power effect on Vc/F (reference 65.75 kg), and an apparent dose-clearance relationship (a therapeutic-drug-monitoring titration effect, reference 2.5 mg per administration = 5 mg/day). Log-normal IIV on CL, Vc and ka, four-occasion inter-occasion variability on ka and bioavailability, and assay-specific residual error (proportional for LC-MS/MS; combined additive + proportional for fluorescence polarization immunoassay)."
  reference <- "Moes DJAR, Swen JJ, den Hartigh J, van der Straaten T, van der Heide JJH, Sanders JS, Bemelman FJ, de Fijter JW, Guchelaar HJ. Effect of CYP3A4*22, CYP3A5*3, and CYP3A Combined Genotypes on Cyclosporine, Everolimus, and Tacrolimus Pharmacokinetics in Renal Transplantation. CPT Pharmacometrics Syst Pharmacol. 2014;3(2):e100. doi:10.1038/psp.2013.78"
  vignette <- "Moes_2014_cyp3a_immunosuppressants"
  units <- list(time = "h", dosing = "mg", concentration = "ug/L")

  covariateData <- list(
    IBW = list(
      description = "Ideal body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on Vc/F normalised to the population median 65.75 kg, written as in the control stream: (65.75 / IBW)^cov_ibw_vc with cov_ibw_vc = -0.96, so Vc/F rises with IBW. Supplementary Table V formula (Robinson 1983 variant): men 52 kg + 1.9 kg per inch over 5 feet, women 49 kg + 1.7 kg per inch over 5 feet. Cohort IBW 67 +/- 8 kg (Table 1).",
      source_name = "IWT"
    ),
    DOSE_EVEROLIMUS_MGD = list(
      description = "Total daily everolimus dose",
      units = "mg/day",
      type = "continuous",
      reference_category = NULL,
      notes = "The control stream uses the per-administration dose DOSE (mg) in TVCL = THETA(3) * (DOSE/2.5)**THETA(8); for the twice-daily regimen this equals (DOSE_EVEROLIMUS_MGD / 5)^0.34. The paper attributes the relationship to strict AUC-targeted therapeutic drug monitoring (patients with low clearance were titrated to lower doses), not to nonlinear PK. Keep the column consistent with the simulated amt (amt = DOSE_EVEROLIMUS_MGD / 2 for twice-daily dosing). Cohort per-administration dose 2.49 +/- 0.79 mg (0.75-5.25 mg) (Table 1).",
      source_name = "DOSE"
    ),
    IMMUNOASSAY = list(
      description = "Per-sample bioanalytical assay indicator: 1 = fluorescence polarization immunoassay (FPIA), 0 = LC-MS/MS",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (LC-MS/MS)",
      notes = "Control stream column DVID (1 = LC-MS/MS, 2 = FPIA); IMMUNOASSAY = DVID - 1. Selects the residual-error model only: proportional error for LC-MS/MS, combined proportional + additive error for FPIA. Structural predictions do not depend on it.",
      source_name = "DVID"
    ),
    OCC = list(
      description = "Integer sampling-occasion index (1-4) for the inter-occasion variability on ka and bioavailability",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = "The control stream defines four occasions by the planned post-transplant visit week WEEK = 32, 52, 78 and 104 (indicators multiplexing ETA(4)-ETA(7) on ka and ETA(8)-ETA(11) on F1); OCC = 1 ... 4 in that order. OCC outside 1-4 (for example 0) switches the IOV off.",
      source_name = "WEEK"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "everolimus", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "everolimus", units = "mg", specimen = "whole blood", verified = TRUE),
    peripheral1 = list(analyte = "everolimus", units = "mg", specimen = "whole blood", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 97L,
    n_studies = 1L,
    n_observations = 1807L,
    age_range = "22-71 years",
    age_mean_sd = "51 +/- 13 years",
    weight_range = "50-129 kg",
    weight_mean_sd = "79 +/- 15 kg",
    sex_female_pct = 36.1,
    race_ethnicity = c(Caucasian = 86, Mediterranean = 5, Asian = 7, Black = 2),
    disease_state = "Stable adult renal transplant recipients converted at 6 months after transplantation (after a rejection-free biopsy) from cyclosporine + prednisolone + mycophenolate to everolimus + prednisolone duotherapy, studied from 6 to 24 months after transplantation in a prospective, open, randomized multicentre study.",
    dose_range = "Oral everolimus started at 3 mg twice daily and adjusted by AUC0-12h therapeutic drug monitoring (target 120 ug*h/L); per-administration dose 2.49 +/- 0.79 mg (0.75-5.25 mg) (Table 1).",
    regions = "The Netherlands (multicentre).",
    hematocrit = "0.38 +/- 0.04 L/L (Table 1).",
    ideal_body_weight = "67 +/- 8 kg (Table 1).",
    cyp3a_genotype = "CYP3A4*22: 87 *1/*1, 8 *1/*22, 1 *22/*22, 1 not genotyped; CYP3A5*3: 81 *3/*3, 12 *1/*3, 3 *1/*1, 1 not genotyped (Table 2). Neither genotype was retained in the final model.",
    assay = "Whole-blood everolimus by LC-MS/MS or fluorescence polarization immunoassay (FPIA), with a separate residual error per assay (Methods 'Bioanalytics'; Results).",
    sampling_design = "Steady-state AUC0-12h profiles (0-6 h, 0-4 h at some visits) at planned visits 32, 52, 78 and 104 weeks after transplantation; 19 +/- 8 samples per patient (Table 1).",
    notes = "Baseline characteristics from Table 1 and the Results 'Clinical details' paragraph (62 men, 35 women)."
  )

  ini({
    # Structural parameters: Moes 2014 Table 4 'Final model' column.
    # Bioavailability is fixed at 1, so CL, Vc, Q and Vp are apparent oral values.
    lka <- log(7); label("Absorption rate constant (1/h)") # Table 4 Final model Ka = 7 1/h (RSE 16.3%)
    lcl <- log(16.7); label("Apparent clearance at a 2.5 mg per-administration (5 mg/day) dose (L/h)") # Table 4 Final model CL/F = 16.7 L/h (RSE 4%)
    lvc <- log(140); label("Apparent central volume of distribution at IBW 65.75 kg (L)") # Table 4 Final model Vc/F = 140 L (RSE 5%)
    lq <- log(43.1); label("Apparent intercompartmental clearance (L/h)") # Table 4 Final model Q/F = 43.1 L/h (RSE 6%)
    lvp <- log(343); label("Apparent peripheral volume of distribution (L)") # Table 4 Final model Vp/F = 343 L (RSE 20%)
    ltlag <- log(0.71); label("Absorption lag time (h)") # Table 4 Final model Lagtime = 0.71 h (RSE 3%)
    lfdepot <- fixed(log(1)); label("Oral bioavailability (fraction)") # Table 4 'F (fixed)' = 1; control stream $THETA 1 FIXED POPBIOAVAL

    # Covariate effects: Table 4 Final model; functional forms from the
    # control stream $PK block (supplementary model 2).
    cov_ibw_vc <- -0.96; label("Power exponent of 65.75 kg / IBW on Vc (unitless)") # Table 4 'IBW on Vc/F' = -0.96 (RSE 28%); $PK TV2 = (65.75/IWT)**THETA(9)
    cov_dose_everolimus_cl <- 0.34; label("Power exponent of daily dose / 5 mg on CL (TDM titration effect) (unitless)") # Table 4 'Dose CL/F (TDM effect)' = 0.34 (RSE 28%); $PK TVCL = THETA(3)*(DOSE/2.5)**THETA(8)

    # IIV: Table 4 Final model, reported as CV%; omega^2 = log(1 + CV^2).
    # The control stream estimates a CL-Vc covariance ($OMEGA BLOCK(2)) whose
    # final value the paper does not report, so the block is encoded diagonal.
    etalcl ~ log(1 + 0.289^2) # Table 4 Final model 'IIV CL/F (CV%)' = 28.9 (shrinkage 9%)
    etalvc ~ log(1 + 0.306^2) # Table 4 Final model 'IIV Vc/F (CV%)' = 30.6 (shrinkage 14%)
    etalka ~ log(1 + 1.11^2) # Table 4 Final model 'IIV Ka (CV%)' = 111 (shrinkage 35%)

    # Inter-occasion variability on ka and bioavailability, four occasions
    # each (control stream $OMEGA BLOCK(1) followed by three BLOCK(1) SAME).
    etaiov_lka_1 ~ log(1 + 1.273^2) # Table 4 Final model 'IOV Ka (CV%)' = 127.3 (shrinkage 38%)
    etaiov_lka_2 ~ fixed(log(1 + 1.273^2)) # $OMEGA BLOCK(1) SAME
    etaiov_lka_3 ~ fixed(log(1 + 1.273^2)) # $OMEGA BLOCK(1) SAME
    etaiov_lka_4 ~ fixed(log(1 + 1.273^2)) # $OMEGA BLOCK(1) SAME
    etaiov_lfdepot_1 ~ log(1 + 0.263^2) # Table 4 Final model 'IOV F (CV%)' = 26.3 (shrinkage 6%)
    etaiov_lfdepot_2 ~ fixed(log(1 + 0.263^2)) # $OMEGA BLOCK(1) SAME
    etaiov_lfdepot_3 ~ fixed(log(1 + 0.263^2)) # $OMEGA BLOCK(1) SAME
    etaiov_lfdepot_4 ~ fixed(log(1 + 0.263^2)) # $OMEGA BLOCK(1) SAME

    # Residual error by assay ($ERROR: DVID 1 Y = F + F*EPS(1); DVID 2
    # Y = F + F*EPS(2) + EPS(3)). Table 4 reports the proportional errors in %.
    propSd_Cc_lcms <- 0.145; label("Proportional residual SD, LC-MS/MS samples (fraction)") # Table 4 Final model 'sigma1 (proportional error) LCMS' = 14.5 (RSE 7.6%)
    propSd_Cc_immuno <- 0.066; label("Proportional residual SD, FPIA samples (fraction)") # Table 4 Final model 'sigma2 (proportional error) FPIA' = 6.6 (RSE 14.1%)
    addSd_Cc_immuno <- 1.06; label("Additive residual SD, FPIA samples (ug/L)") # Table 4 Final model 'sigma3 (additive error) FPIA' = 1.06 (RSE 14%)
  })

  model({
    # Four-occasion IOV on ka and bioavailability
    iov_ka <- (OCC == 1) * etaiov_lka_1 + (OCC == 2) * etaiov_lka_2 +
      (OCC == 3) * etaiov_lka_3 + (OCC == 4) * etaiov_lka_4
    iov_fdepot <- (OCC == 1) * etaiov_lfdepot_1 + (OCC == 2) * etaiov_lfdepot_2 +
      (OCC == 3) * etaiov_lfdepot_3 + (OCC == 4) * etaiov_lfdepot_4

    ka <- exp(lka + etalka + iov_ka)
    cl <- exp(lcl + etalcl) * (DOSE_EVEROLIMUS_MGD / 5)^cov_dose_everolimus_cl
    vc <- exp(lvc + etalvc) * (65.75 / IBW)^cov_ibw_vc
    q <- exp(lq)
    vp <- exp(lvp)
    tlag <- exp(ltlag)
    fdepot <- exp(lfdepot + iov_fdepot)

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

    # Assay-specific residual error (combined errors add as variances, as
    # in the control stream's independent EPS(2) and EPS(3)).
    propSd <- propSd_Cc_immuno * IMMUNOASSAY + propSd_Cc_lcms * (1 - IMMUNOASSAY)
    addSd <- addSd_Cc_immuno * IMMUNOASSAY
    Cc ~ add(addSd) + prop(propSd)
  })
}
