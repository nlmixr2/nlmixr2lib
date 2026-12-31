Fukuda_2013_morphine <- function() {
  description <- "Two-compartment population PK model for intravenous morphine in children aged 6-15 years undergoing adenotonsillectomy (Fukuda 2013). All clearances allometrically scaled to a 70 kg reference with fixed exponents (0.75 on CL and Q, 1 on V1 and V2); clearance is 17% lower (factor 0.83) in children homozygous for loss-of-function OCT1 (SLC22A1) alleles (OCT1*2-*5/*2-*5, no active allele) than in wild-type and heterozygous children. Between-subject variability on clearance only; proportional residual error. Time in minutes."
  reference <- "Fukuda T, Chidambaran V, Mizuno T, Venkatasubramanian R, Ngamprasertwong P, Olbrecht V, Esslinger HR, Vinks AA, Sadhasivam S. OCT1 genetic variants influence the pharmacokinetics of morphine in children. Pharmacogenomics. 2013;14(10):1141-1151. doi:10.2217/pgs.13.94"
  vignette <- "Fukuda_2013_morphine"
  units <- list(time = "min", dosing = "mg", concentration = "ng/mL")
  dosing <- "central"

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric scaling (Eq. 2) to a 70 kg standard adult: fixed exponent 0.75 on CL and Q, 1 on V1 and V2 (Table 5; Results 'allometric scaling on clearance and volume with fixed exponents of 0.75 and 1'). Cohort weight mean 40.0 +/- 15.1, 39.9 +/- 14.5 and 33.1 +/- 8.4 kg in the wild-type, heterozygous and homozygous OCT1 groups (Table 4).",
      source_name = "BW"
    ),
    OCT1_ASG1 = list(
      description = "OCT1 (SLC22A1) activity group 1 indicator (1 = one active allele; 0 = otherwise)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 together with OCT1_ASG2 = 0 (no active OCT1 allele)",
      notes = "Fukuda 2013 'heterozygotes' (OCT1*1/*2-*5; n = 52; Tables 2 and 4). Fukuda 2013 pools heterozygotes with wild-type children, so in this model OCT1_ASG1 and OCT1_ASG2 matter only through oct1_asg0 = 1 - OCT1_ASG1 - OCT1_ASG2, which flags the homozygotes for defective alleles (OCT1*2-*5/*2-*5, no active allele; n = 9) who carry the CL factor 0.83. Defective alleles are *2 (Met420del), *3 (Arg61Cys), *4 (Gly401Ser) and *5 (Met420del + Gly465Arg) per Table 1; *1 carries none of the four variants.",
      source_name = "OCT1 genotype group"
    ),
    OCT1_ASG2 = list(
      description = "OCT1 (SLC22A1) activity group 2 indicator (1 = two active alleles; 0 = otherwise)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 together with OCT1_ASG1 = 0 (no active OCT1 allele)",
      notes = "Fukuda 2013 'wild-type' (OCT1*1/*1; n = 85; Tables 2 and 4). See OCT1_ASG1 for how the pair enters the model.",
      source_name = "OCT1 genotype group"
    )
  )

  covariatesDataExcluded <- list(
    RACE_BLACK = list(
      description = "African-American race indicator (1 = African-American)",
      units = "(binary)",
      type = "binary",
      notes = "Race effect on CL was tested (supplement Table 2 runs 15-16) but was not significant once the OCT1 effect was included (dOFV -0.49), so it is not in the final model."
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Not a covariate in the final model; explored only graphically through weight-stratified post hoc clearances (Figure 3)."
    )
  )

  compartmentData <- list(
    central = list(
      analyte = "morphine",
      units = "mg",
      specimen = "plasma",
      verified = TRUE,
      notes = "Central compartment (NONMEM ADVAN3 TRANS4, volume V1). Intravenous bolus dose site; morphine measured in EDTA plasma by LC-MS/MS (LLOQ 0.25 ng/mL)."
    ),
    peripheral1 = list(
      analyte = "morphine",
      units = "mg",
      specimen = "tissue",
      verified = TRUE,
      notes = "Peripheral compartment (volume V2, intercompartmental clearance Q)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 146L,
    n_studies = 1L,
    age_range = "6-15 years (mean 9.2-9.4 years by OCT1 group)",
    weight_range = "mean 33.1-40.0 kg by OCT1 group (SD 8.4-15.1 kg)",
    sex_female_pct = 58.9,
    race_ethnicity = c(Caucasian = 77.4, `African-American` = 19.2, Other = 3.4),
    disease_state = "Children (ASA physical status 1-2) undergoing elective outpatient adenotonsillectomy for obstructive sleep apnea or recurrent adenotonsillitis",
    dose_range = "Single intraoperative intravenous morphine bolus 0.2 mg/kg (0.1 mg/kg in children with obstructive sleep apnea)",
    regions = "United States (Cincinnati Children's Hospital Medical Center; NCT01140724)",
    genotypes = "OCT1*1/*1 wild-type 85, OCT1*1/*2-*5 heterozygotes 52, OCT1*2-*5/*2-*5 homozygotes 9 (Tables 2 and 4)",
    notes = "Table 4: 60 male / 86 female; 113 Caucasian, 28 African-American, 5 other; obstructive sleep apnea in 76 of 146. 329 morphine concentrations (2-4 per child: before and 5 min, 10-15 min and 30-45 min after the bolus; pre-dose samples excluded) used for the NONMEM 7.2 FOCE-I analysis."
  )

  ini({
    # Table 5, 'Final model with OCT-dependent CL' column. All values are for a
    # standard adult weighing 70 kg (Table 5 footnote). Time in minutes.
    lcl <- log(1.2); label("Clearance CL for a 70 kg reference (L/min)") # Table 5 'CL (l/min)' = 1.2 (9.9 %CV)
    lvc <- log(3.9); label("Central volume V1 for a 70 kg reference (L)") # Table 5 'V1 (l)' = 3.9 (38.5 %CV)
    lq <- log(1.6); label("Intercompartmental clearance Q for a 70 kg reference (L/min)") # Table 5 'Q (l/min)' = 1.6 (32.1 %CV)
    lvp <- log(21.2); label("Peripheral volume V2 for a 70 kg reference (L)") # Table 5 'V2 (l)' = 21.2 (22.3 %CV)

    # OCT1 effect: multiplicative factor on CL for homozygotes of defective
    # alleles (no active allele), relative to wild-type + heterozygotes.
    cov_oct1_asg0_cl <- log(0.83); label("Log multiplicative effect on CL of no active OCT1 allele (unitless)") # Table 5 'Factor for OCT1 homozygotes' = 0.83 (6.2 %CV)

    # Allometric exponents, fixed (Table 5 gamma rows; Results 'fixed exponents
    # of 0.75 and 1').
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of body weight on CL and Q (unitless)") # Table 5 'gamma CL' = 0.75 and 'gamma Q' = 0.75
    cov_wt_vc <- fixed(1); label("Allometric exponent of body weight on V1 and V2 (unitless)") # Table 5 'gamma V1' = 1 and 'gamma V2' = 1

    # IIV on CL only (Results; supplement Table 2 run 10). Table 5 'Omega on
    # CL' = 0.173 is read as the SD of eta (variance 0.173^2 = 0.029929); see
    # the vignette Assumptions and deviations for the shrinkage evidence.
    etalcl ~ 0.029929 # Table 5 'Omega on CL' = 0.173 (14.3 %CV), read as SD; 0.173^2

    # Proportional residual error, read on the same scale as Omega (SD).
    propSd <- 0.2478; label("Proportional residual error (fraction)") # Table 5 'Residual error, Proportional' = 0.2478 (9.7 %CV), read as SD
  })

  model({
    # No active OCT1 allele (OCT1*2-*5/*2-*5 homozygote)
    oct1_asg0 <- 1 - OCT1_ASG1 - OCT1_ASG2

    # Allometric size (Eq. 2, 70 kg reference)
    fsize_cl <- (WT / 70)^cov_wt_cl
    fsize_v <- (WT / 70)^cov_wt_vc

    cl <- exp(lcl + etalcl + cov_oct1_asg0_cl * oct1_asg0) * fsize_cl
    vc <- exp(lvc) * fsize_v
    q <- exp(lq) * fsize_cl
    vp <- exp(lvp) * fsize_v

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # mg / L x 1000 = ng/mL
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
