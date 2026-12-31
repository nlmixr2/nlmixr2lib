Moes_2014_cyclosporine <- function() {
  description <- "Two-compartment population PK model for oral cyclosporine (Neoral) in adult renal transplant recipients during the first 6 months after transplantation (Moes 2014), with first-order elimination, absorption through one transit compartment sharing the absorption rate constant ka, bioavailability fixed at 0.5, body-weight power effects on CL/F and Vc/F (reference 76 kg), a CYP3A4*22 carrier effect on CL/F (-15%), and a high-dose prednisolone (>= 20 mg/day) effect lowering both ka (-45%) and bioavailability (-12%). Log-normal IIV on ka, CL and Vc, five-occasion inter-occasion variability on bioavailability, and additive residual error on log-transformed whole-blood concentrations."
  reference <- "Moes DJAR, Swen JJ, den Hartigh J, van der Straaten T, van der Heide JJH, Sanders JS, Bemelman FJ, de Fijter JW, Guchelaar HJ. Effect of CYP3A4*22, CYP3A5*3, and CYP3A Combined Genotypes on Cyclosporine, Everolimus, and Tacrolimus Pharmacokinetics in Renal Transplantation. CPT Pharmacometrics Syst Pharmacol. 2014;3(2):e100. doi:10.1038/psp.2013.78"
  vignette <- "Moes_2014_cyp3a_immunosuppressants"
  units <- list(time = "h", dosing = "mg", concentration = "ug/L")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effects on CL/F (exponent 0.3) and Vc/F (exponent 0.61), both normalised to 76 kg (control stream $PK: (BW/76)**THETA(7) and (BW/76)**THETA(8)). Cohort mean 77 +/- 15 kg, range 41-141 kg (Table 1 / Results).",
      source_name = "BW"
    ),
    SNP_CYP3A4_RS35599367 = list(
      description = "CYP3A4*22 (rs35599367) carrier indicator: 1 = *1/*22 or *22/*22, 0 = *1/*1",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (CYP3A4 *1/*1 non-carrier)",
      notes = "Control stream column CYP3A4 coded 1 = no decreased-activity allele, 2 = one, 3 = two; the effect applies when CYP3A4 > 1, so SNP_CYP3A4_RS35599367 = as.integer(CYP3A4 > 1). Cohort: 264 *1/*1, 32 *1/*22, 2 *22/*22, 0 not genotyped (Table 2).",
      source_name = "CYP3A4"
    ),
    PRED_DOSE = list(
      description = "Concomitant oral prednisolone daily dose",
      units = "mg/day",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying; tapered after transplantation from 50 mg twice daily intravenously to 10 mg/day orally (Methods). Collapsed inside model() to a high-dose indicator at >= 20 mg/day (control stream: IF(DDPR.GE.20)HPR=1), which lowers ka and bioavailability.",
      source_name = "DDPR"
    ),
    OCC = list(
      description = "Integer sampling-occasion index (1-5) for the inter-occasion variability on bioavailability",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = "The control stream defines five occasions by the planned post-transplant visit week WK1 = 1, 2, 6, 12 and 26 (indicators WEEK1 ... WEEK26 multiplexing ETA(4) ... ETA(8)); OCC = 1 ... 5 in that order. Each occasion is one steady-state AUC0-12h profile. OCC outside 1-5 (for example 0) switches the IOV off.",
      source_name = "WK1"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "cyclosporine", units = "mg", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "cyclosporine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "cyclosporine", units = "mg", specimen = "whole blood", verified = TRUE),
    peripheral1 = list(analyte = "cyclosporine", units = "mg", specimen = "whole blood", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 298L,
    n_studies = 1L,
    n_observations = 6800L,
    age_range = "18-73 years",
    age_mean_sd = "51 +/- 13 years",
    weight_range = "41-141 kg",
    weight_mean_sd = "77 +/- 15 kg",
    sex_female_pct = 37.2,
    race_ethnicity = c(Caucasian = 88, Mediterranean = 3, Asian = 6, Black = 2, Other = 1),
    disease_state = "Adult renal transplant recipients on cyclosporine (Neoral) + prednisolone + mycophenolate sodium after basiliximab induction, in the run-in phase of a prospective, open, randomized multicentre study (up to 6 months after transplantation).",
    dose_range = "Oral cyclosporine started at 4 mg/kg twice daily and adjusted by AUC0-12h therapeutic drug monitoring (target 5400 ug*h/L for the first 6 weeks, 3250 ug*h/L thereafter); per-administration dose 177 +/- 78 mg (50-500 mg) (Table 1).",
    regions = "The Netherlands (multicentre).",
    hematocrit = "0.36 +/- 0.05 L/L (Table 1).",
    cyp3a_genotype = "CYP3A4*22: 264 *1/*1, 32 *1/*22, 2 *22/*22; CYP3A5*3: 239 *3/*3, 48 *1/*3, 9 *1/*1, 2 not genotyped (Table 2).",
    assay = "Whole-blood cyclosporine by fluorescence polarization immunoassay (FPIA) only (Methods 'Bioanalytics').",
    sampling_design = "Steady-state AUC0-12h profiles (samples up to 6 h, up to 12 h in some patients) at planned visits 1, 5, 12 and 24 weeks after transplantation; 23 +/- 6 samples per patient (Table 1).",
    notes = "Baseline characteristics from Table 1 and the Results 'Clinical details' paragraph (187 men, 111 women)."
  )

  ini({
    # Structural parameters: Moes 2014 Table 4 'Final model' column.
    # Bioavailability is fixed at 0.5, so CL, Vc, Q and Vp are the values the
    # model divides the bioavailable dose by (the paper labels them CL/F etc.).
    lka <- log(2.16); label("Absorption rate constant shared by depot -> transit and transit -> central, PRED_DOSE < 20 mg/day (1/h)") # Table 4 Final model Ka = 2.16 1/h (RSE 9%)
    lcl <- log(15.6); label("Clearance at 76 kg in a CYP3A4*22 non-carrier (L/h)") # Table 4 Final model CL/F = 15.6 L/h (RSE 1.8%)
    lvc <- log(56); label("Central volume of distribution at 76 kg (L)") # Table 4 Final model Vc/F = 56 L (RSE 5%)
    lq <- log(13); label("Intercompartmental clearance (L/h)") # Table 4 Final model Q/F = 13 L/h (RSE 7%)
    lvp <- log(90.4); label("Peripheral volume of distribution (L)") # Table 4 Final model Vp/F = 90.4 L (RSE 9%)
    lfdepot <- fixed(log(0.5)); label("Oral bioavailability, PRED_DOSE < 20 mg/day (fraction)") # Table 4 'F (fixed)' = 0.5; control stream $THETA (.5 FIX) POPBIOAVAL

    # Covariate effects: Table 4 Final model; functional forms from the
    # control stream $PK block (supplementary model 1).
    cov_wt_cl <- 0.3; label("Power exponent of body weight / 76 kg on CL (unitless)") # Table 4 'BW on CL/F' = 0.3 (RSE 32.7%); $PK (BW/76)**THETA(7)
    cov_wt_vc <- 0.61; label("Power exponent of body weight / 76 kg on Vc (unitless)") # Table 4 'BW on Vc/F' = 0.61 (RSE 36%); $PK (BW/76)**THETA(8)
    cov_snp_cyp3a4_rs35599367_cl <- -0.15; label("Fractional change in CL for CYP3A4*22 carriers (fraction)") # Table 4 'CYP3A4*22 on CL/F' = -0.15 (RSE 21%); $PK TVCL*(1+COV1), COV1 = THETA(14) if CYP3A4 > 1
    cov_pred_dose_high_fdepot <- -0.12; label("Fractional change in bioavailability at prednisolone >= 20 mg/day (fraction)") # Table 4 'DDPR >= 20 mg' under F = -0.12 (RSE 17.3%); $PK TVF1 = THETA(6)*(1+THETA(9)*HPR)
    cov_pred_dose_high_ka <- -0.45; label("Fractional change in ka at prednisolone >= 20 mg/day (fraction)") # Table 4 'DDPR >= 20 mg' under Ka = -0.45 (RSE 11%); $PK TVKA = THETA(1)*(1+THETA(13)*HPR)

    # IIV: Table 4 Final model, reported as CV%; omega^2 = log(1 + CV^2).
    # The control stream estimates a CL-Vc covariance ($OMEGA BLOCK(2)) whose
    # final value the paper does not report, so the block is encoded diagonal.
    etalka ~ log(1 + 0.49^2) # Table 4 Final model 'IIV Ka (CV%)' = 49 (shrinkage 23%)
    etalcl ~ log(1 + 0.226^2) # Table 4 Final model 'IIV CL/F (CV%)' = 22.6 (shrinkage 10%)
    etalvc ~ log(1 + 0.423^2) # Table 4 Final model 'IIV Vc/F (CV%)' = 42.3 (shrinkage 19%)

    # Inter-occasion variability on bioavailability, five occasions (control
    # stream $OMEGA BLOCK(1) followed by four BLOCK(1) SAME).
    etaiov_lfdepot_1 ~ log(1 + 0.217^2) # Table 4 Final model 'IOV F (CV%)' = 21.7 (shrinkage 29%)
    etaiov_lfdepot_2 ~ fixed(log(1 + 0.217^2)) # $OMEGA BLOCK(1) SAME
    etaiov_lfdepot_3 ~ fixed(log(1 + 0.217^2)) # $OMEGA BLOCK(1) SAME
    etaiov_lfdepot_4 ~ fixed(log(1 + 0.217^2)) # $OMEGA BLOCK(1) SAME
    etaiov_lfdepot_5 ~ fixed(log(1 + 0.217^2)) # $OMEGA BLOCK(1) SAME

    # Residual error: additive on the log-transformed concentration
    # ($ERROR Y = LOG(F) + ERR(1)), i.e. log-normal in linear space.
    expSd <- 0.297; label("Additive residual SD on the log concentration scale (unitless)") # Table 4 Final model 'sigma1 (additive error)' = 0.297 (RSE 12.6%)
  })

  model({
    # High-dose prednisolone indicator (control stream: IF(DDPR.GE.20)HPR=1)
    pred_high <- 0
    if (PRED_DOSE >= 20) pred_high <- 1

    # Five-occasion IOV on bioavailability
    iov_fdepot <- (OCC == 1) * etaiov_lfdepot_1 + (OCC == 2) * etaiov_lfdepot_2 +
      (OCC == 3) * etaiov_lfdepot_3 + (OCC == 4) * etaiov_lfdepot_4 +
      (OCC == 5) * etaiov_lfdepot_5

    ka <- exp(lka + etalka) * (1 + cov_pred_dose_high_ka * pred_high)
    cl <- exp(lcl + etalcl) * (WT / 76)^cov_wt_cl *
      (1 + cov_snp_cyp3a4_rs35599367_cl * SNP_CYP3A4_RS35599367)
    vc <- exp(lvc + etalvc) * (WT / 76)^cov_wt_vc
    q <- exp(lq)
    vp <- exp(lvp)
    fdepot <- exp(lfdepot + iov_fdepot) * (1 + cov_pred_dose_high_fdepot * pred_high)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # One transit compartment between dose and central compartment, both
    # transfers at rate ka (control stream ADVAN5: K14 = KA, K42 = K14).
    d/dt(depot) <- -ka * depot
    d/dt(transit1) <- ka * depot - ka * transit1
    d/dt(central) <- ka * transit1 - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- fdepot

    # Dose in mg and volume in L give mg/L; x 1000 reports ug/L (the control
    # stream's S2 = V2/1000).
    Cc <- central / vc * 1000
    Cc ~ lnorm(expSd)
  })
}
