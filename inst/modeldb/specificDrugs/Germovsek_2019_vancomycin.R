Germovsek_2019_vancomycin <- function() {
  description <- "One-compartment population PK model for intravenous vancomycin (intermittent 1-h infusions and continuous infusion) in neonates and young infants with suspected or confirmed late-onset sepsis (Germovsek 2019). Clearance and volume are allometrically scaled to a 70-kg adult (fixed exponents 0.75 and 1), and clearance carries the fixed Rhodin 2009 sigmoid maturation on postmenstrual age (TM50 47.7 weeks, Hill 3.4); correlated log-normal IIV on CL and V, proportional residual error."
  reference <- "Germovsek E, Osborne L, Gunaratnam F, Lounis SA, Bossacoma Busquets F, Standing JF, Sinha AK. Development and external evaluation of a population pharmacokinetic model for continuous and intermittent administration of vancomycin in neonates and infants using prospectively collected data. J Antimicrob Chemother. 2019;74(4):1003-1011. doi:10.1093/jac/dky525. PMID 30668696. Maturation constants from Rhodin MM, Anderson BJ, Peters AM, et al. Human renal function maturation: a quantitative description using weight and postmenstrual age. Pediatr Nephrol. 2009;24:67-76. doi:10.1007/s00467-008-0997-5."
  vignette <- "Germovsek_2019_vancomycin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # Vancomycin is infused straight into the sampled plasma compartment
  # (Methods 'Dosing and sampling procedure').
  compartmentData <- list(
    central = list(analyte = "vancomycin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric scaling referenced to 70 kg with fixed exponents 0.75 on CL and 1 on V (Methods 'Population pharmacokinetic analysis': 'allometric weight scaling (with a fixed exponent)'; Table 3 units L/h/70kg and L/70kg). The paper does not print the exponents; 0.75 is the allometric coefficient of the cited Rhodin 2009 maturation model and 1 the standard volume exponent. Where weight was missing the authors predicted it from postmenstrual age (Sumpter and Holford 2011). Cohort weight not tabulated.",
      source_name = "WT"
    ),
    PAGE = list(
      description = "Postmenstrual age (gestational age at birth + postnatal age)",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = "Drives the fixed Rhodin 2009 sigmoid maturation of clearance, PMA^3.4 / (PMA^3.4 + 47.7^3.4), included a priori with parameters fixed to the cited study (Methods 'Population pharmacokinetic analysis', ref 31). The maturation fraction is not normalised to a term neonate, so the typical CL of Table 3 is that of a fully mature 70-kg adult. Supplied in WEEKS (the register default is months). Development cohort GA 29 (23.7-41.9) weeks, PNA 30 (1-156) days (Table 2).",
      source_name = "PMA"
    )
  )

  covariatesDataExcluded <- list(
    PNA = list(
      description = "Postnatal age",
      units = "days",
      type = "continuous",
      notes = "Tested univariately after WT and PMA; not retained (Results 'Population pharmacokinetic modelling'). Development cohort 30 (1-156) days (Table 2)."
    ),
    CREAT = list(
      description = "Serum creatinine (compensated Jaffe), standardised for postmenstrual age",
      units = "umol/L",
      type = "continuous",
      notes = "Significant at p = 0.05 but not at the p = 0.01 backward-deletion threshold, so not retained (Discussion). Development cohort 31.0 (18-98) umol/L at start of therapy (Table 2)."
    ),
    CONMED_INOTROPE = list(
      description = "Concomitant inotrope administration",
      units = "(binary)",
      type = "binary",
      notes = "Tested univariately; not retained (Results 'Population pharmacokinetic modelling')."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 54L,
    n_studies = 1L,
    n_observations = 183L,
    age_range = "Gestational age at birth 23.7-41.9 weeks (median 29); postnatal age 1-156 days (median 30) at inclusion",
    weight_range = "Not reported",
    race_ethnicity = "Not tabulated; the single-centre local population was approximately 30-40% Bangladeshi in ethnic origin (Discussion)",
    disease_state = "Newborn infants on a neonatal unit receiving vancomycin for suspected or confirmed late-onset sepsis; congenital malformations excluded. 4 of 54 (7.4%) had positive blood cultures (CoNS).",
    dose_range = "Intermittent: 15 mg/kg as a 1-h peripheral infusion every 24 h (PMA < 29 weeks), 12 h (29-35 weeks) or 8 h (> 35 weeks) per BNFc. Continuous: 15 mg/kg loading dose over 1 h, then 30, 25 or 15 mg/kg per 24 h for serum creatinine < 64, 64-100 or > 100-150 umol/L (Table 1).",
    regions = "United Kingdom (Royal London Hospital, Barts Health NHS Trust)",
    notes = "Model development: 54 infants (23 intermittent / 31 continuous) with 81 / 102 concentrations, September 2014 to August 2015. External evaluation (no refit, MAXEVAL=0): 34 infants (9 / 25) with 23 / 84 concentrations, February to June 2016 (Table 2). Peak ~1 h after the end of infusion and pre-dose trough for intermittent dosing; a random concentration 12 h after the start for continuous dosing. Homogeneous enzyme immunoassay (COBAS), linear range 1.7-80 mg/L; the 3 BLQ samples were set to LLOQ/2."
  )

  ini({
    # Typical values for a fully mature 70-kg individual (Table 3; Abstract
    # 'CL 5.7 (0.3) L/h/70kg, V 39.3 (3.7) L/70kg').
    lcl <- log(5.7); label("Clearance CL, mature 70-kg adult (L/h)") # Table 3 'CL (L/h/70kg)' 5.7 (SE 0.26)
    lvc <- log(39.3); label("Volume of distribution V, 70 kg (L)") # Table 3 'V (L/70kg)' 39.3 (SE 3.7)

    # A priori size and maturation (Methods 'Population pharmacokinetic
    # analysis': fixed allometric exponent; PMA maturation with parameters
    # fixed to Rhodin 2009, ref 31).
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of WT on CL (unitless)") # Methods 'fixed exponent'; Rhodin 2009 Abstract 'allometric coefficient of 3/4'
    cov_wt_vc <- fixed(1); label("Allometric exponent of WT on V (unitless)") # Methods 'fixed exponent'; Table 3 'L/70kg'
    tmat50_cl <- fixed(47.7); label("Postmenstrual age at half-maximal maturation of CL (week)") # Rhodin 2009 Abstract 'Half of the adult value is reached at 47.7 post-menstrual weeks'
    h_pma_cl <- fixed(3.4); label("Hill coefficient of maturation of CL (unitless)") # Rhodin 2009 Abstract 'Hill coefficient of 3.40'

    # IIV: Table 3 BSV rows are NONMEM omega^2 variances (Discussion:
    # 'approximately 30%' = sqrt(0.10)); covariance 0.04 -> correlation 0.4.
    etalcl + etalvc ~ c(0.10, 0.04, 0.10) # Table 3 'BSV in CL' 0.10, 'Covariance between BSV in CL and BSV in V' 0.04, 'BSV in V' 0.10

    # Residual error: Table 3 'Proportional RUV' 0.09 read as the NONMEM
    # sigma^2 variance, on the same scale as the BSV rows -> SD sqrt(0.09) = 0.3.
    propSd <- 0.3; label("Proportional residual SD (fraction)") # Table 3 'Proportional RUV' 0.09 (variance) -> sqrt = 0.30
  })

  model({
    # Fixed Rhodin 2009 sigmoid maturation on postmenstrual age (weeks)
    fmat_cl <- PAGE^h_pma_cl / (PAGE^h_pma_cl + tmat50_cl^h_pma_cl)

    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl * fmat_cl
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc

    kel <- cl / vc
    d/dt(central) <- -kel * central

    # Dose in mg, V in L -> mg/L
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
