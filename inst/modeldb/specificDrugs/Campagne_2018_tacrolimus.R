Campagne_2018_tacrolimus <- function() {
  description <- "Two-compartment population PK model for oral tacrolimus (whole blood) in stable adult Black and White kidney transplant recipients at least 6 months post-transplant (Campagne 2018), with first-order absorption after a lag time, first-order elimination, a CYP3A5*3/*6/*7 metabolic-composite effect on apparent clearance (intermediate metabolizers x1.45, extensive metabolizers x2.25 relative to poor metabolizers), total body weight on apparent central volume ((TBW/85.9)^1), log-normal between-subject variability on CL/F, V/F, CLp/F and ka, and proportional residual error."
  reference <- "Campagne O, Mager DE, Brazeau D, Venuto RC, Tornatore KM. Tacrolimus Population Pharmacokinetics and Multiple CYP3A5 Genotypes in Black and White Renal Transplant Recipients. J Clin Pharmacol. 2018;58(9):1184-1195. doi:10.1002/jcph.1118"
  vignette <- "Campagne_2018_tacrolimus"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(analyte = "tacrolimus", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "tacrolimus", units = "mg", specimen = "whole blood", verified = TRUE),
    peripheral1 = list(analyte = "tacrolimus", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed (single 12-h PK study per patient). Power effect on V/F with the exponent fixed at 1, centred at the cohort median 85.9 kg (Campagne 2018 Results 'Population pharmacokinetic modeling' equation and Table 2 footnote: V/Fi = theta_V/F x (TBW/85.9)).",
      source_name = "TBW"
    ),
    CYP3A5_STAR1_HET = list(
      description = "CYP3A5*3/*6/*7 metabolic composite: intermediate metabolizer (cIM_CYP3A5)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (paired with CYP3A5_STAR1_HOM = 0: composite poor metabolizer, cPM_CYP3A5)",
      notes = "Time-fixed germline genotype. Campagne 2018 typed CYP3A5*3 (rs776746), *6 (rs10264272) and *7 (rs41303343); a chromosome carrying any of the three has no functional CYP3A5 (Figure 1). Intermediate metabolizer = heterozygous at one or more loci with the other chromosome functional (*1/*3, *1/*6, *1/*7). The double-heterozygote case (e.g. *3 and *6 both heterozygous, cis or trans not resolvable by the assay) was conservatively assigned to the intermediate group (Figure 1D), so code such patients CYP3A5_STAR1_HET = 1. Multiplies CL/F by 1.45 (Table 2 theta2; H1 in the paper's equation). 24/67 patients (36%) in the cohort (Table 1).",
      source_name = "H1 (cIM_CYP3A5)"
    ),
    CYP3A5_STAR1_HOM = list(
      description = "CYP3A5*3/*6/*7 metabolic composite: extensive metabolizer (cEM_CYP3A5)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (paired with CYP3A5_STAR1_HET = 0: composite poor metabolizer, cPM_CYP3A5)",
      notes = "Time-fixed germline genotype. Extensive metabolizer = two fully functional chromosomes, i.e. no *3, *6 or *7 allele (Campagne 2018 Figure 1A). Multiplies CL/F by 2.25 (Table 2 theta3; H2 in the paper's equation). 8/67 patients (12%), all Black (Table 1). Mutually exclusive with CYP3A5_STAR1_HET.",
      source_name = "H2 (cEM_CYP3A5)"
    )
  )

  covariatesDataExcluded <- list(
    RACE_BLACK = list(
      description = "Self-identified Black / African American race (documented for two prior generations)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (White)",
      notes = "Significant on CL/F until the CYP3A5*3/*6/*7 composite was added, with which it was highly correlated; not retained in the final model (Campagne 2018 Discussion).",
      source_name = "race"
    ),
    DIS_DIAB = list(
      description = "Presence of diabetes",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no diabetes)",
      notes = "Significant on ka in the forward step and removed at backward elimination (P < 0.01 retention criterion; Campagne 2018 Results).",
      source_name = "diabetes"
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "mg/dL",
      type = "continuous",
      reference_category = NULL,
      notes = "Visual trend on CLp/F; not retained (Campagne 2018 Results).",
      source_name = "serum creatinine"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 67L,
    n_studies = 1L,
    n_observations = 594L,
    age_median = "46 years",
    weight_median = "85.9 kg (reference weight for V/F)",
    sex_female_pct = 43.3,
    race_ethnicity = c(Black = 52, White = 48),
    disease_state = "Clinically stable adult kidney transplant recipients at least 6 months post-transplant on oral tacrolimus and mycophenolic acid maintenance immunosuppression (mean time post-transplant 2.3-3.4 years across metabolizer groups).",
    dose_range = "Oral tacrolimus twice daily at the patient's steady-state maintenance dose; mean study dose 5.7 (extensive), 3.9 (intermediate) and 2.5 (poor metabolizers) mg (Table 1); population mean 3.4 mg.",
    regions = "United States (Erie County Medical Center / University at Buffalo transplant center, Buffalo, NY).",
    cyp3a5_composite = c(extensive = 12, intermediate = 36, poor = 52),
    notes = "Single-centre 12-hour intensive PK study at steady state; 594 whole-blood tacrolimus concentrations, all above the limit of quantification, measured by ARCHITECT chemiluminescent microparticle immunoassay. 91% of White patients were composite poor metabolizers and 83% of Black patients composite intermediate or extensive metabolizers (Results). ABCB1 1236, 2677 and 3435 polymorphisms, sex, age, albumin, eGFR, hematocrit and time post-transplant were tested and not retained."
  )

  ini({
    # Campagne 2018 Table 2 final-model estimates. Reference patient:
    # composite CYP3A5 poor metabolizer, TBW 85.9 kg. Clearances L/h, volumes L.
    lcl <- log(19.7); label("Apparent clearance CL/F, CYP3A5 composite poor metabolizer (L/h)") # Table 2 'CL/F theta_CL/F' 19.7 L/h (RSE 6.30%)
    lvc <- log(234); label("Apparent central volume V/F at TBW 85.9 kg (L)") # Table 2 'V/F theta_V/F' 234 L (RSE 10.2%)
    lq <- log(52.6); label("Apparent intercompartmental clearance CLp/F (L/h)") # Table 2 'CLp/F theta_CLp/F' 52.6 L/h (RSE 9.50%)
    lvp <- log(403); label("Apparent peripheral volume Vp/F (L)") # Table 2 'Vp/F theta_Vp/F' 403 L (RSE 20.1%)
    lka <- log(4.21); label("Absorption rate constant ka (1/h)") # Table 2 'ka theta_ka' 4.21 1/h (RSE 20.3%)
    ltlag <- log(0.828); label("Absorption lag time (h)") # Table 2 'Lag time theta_lag' 0.828 h (RSE 3.80%)

    # CYP3A5*3/*6/*7 metabolic composite on CL/F (Table 2 footnote:
    # CL/Fi = theta_CL/F x theta2^H1 x theta3^H2).
    cov_cyp3a5_het_cl <- 1.45; label("CL/F factor, CYP3A5 composite intermediate metabolizer (unitless)") # Table 2 'CIM_CYP3A5 theta2' 1.45 (RSE 9.90%)
    cov_cyp3a5_hom_cl <- 2.25; label("CL/F factor, CYP3A5 composite extensive metabolizer (unitless)") # Table 2 'CEM_CYP3A5 theta3' 2.25 (RSE 13.6%)

    # TBW on V/F: exponent fixed at 1 (Discussion 'allometric coefficient of 1').
    cov_wt_vc <- fixed(1); label("Power exponent of (TBW / 85.9 kg) on V/F (unitless)") # Results equation V/Fi = 234 x (TBW/85.9)^1; Table 2 footnote

    # Between-subject variability, Table 2 CV%; omega^2 = log(1 + CV^2).
    # No correlation between random effects was significant (Results).
    etalcl ~ log(1 + 0.370^2) # Table 2 'BSV CL/F eta1' 37.0 CV%
    etalvc ~ log(1 + 0.767^2) # Table 2 'BSV V/F eta2' 76.7 CV%
    etalq ~ log(1 + 0.486^2) # Table 2 'BSV CLp/F eta3' 48.6 CV%
    etalka ~ log(1 + 0.694^2) # Table 2 'BSV ka eta4' 69.4 CV%

    propSd <- 0.09; label("Proportional residual error (fraction)") # Table 2 'Proportional error epsilon1' 9.00%
  })

  model({
    cl <- exp(lcl + etalcl) *
      cov_cyp3a5_het_cl^CYP3A5_STAR1_HET *
      cov_cyp3a5_hom_cl^CYP3A5_STAR1_HOM
    vc <- exp(lvc + etalvc) * (WT / 85.9)^cov_wt_vc
    q <- exp(lq + etalq)
    vp <- exp(lvp)
    ka <- exp(lka + etalka)
    tlag <- exp(ltlag)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    alag(depot) <- tlag

    # Dose in mg and volume in L give mg/L; x 1000 gives ng/mL (whole blood).
    Cc <- central / vc * 1000
    Cc ~ prop(propSd)
  })
}
