Williams_2022_fentanyl <- function() {
  description <- paste(
    "Two-compartment population PK model for intravenous fentanyl in pediatric",
    "patients recovering after congenital heart surgery, including allometric",
    "body-weight scaling and effects of postnatal age, STS-EACTS (STAT)",
    "surgical severity category, and CYP3A5 metabolizer status."
  )
  reference <- paste(
    "Williams ML, Kannankeril PJ, Breeyear JH, Edwards TL, Van Driest SL,",
    "Choi L. Effect of CYP3A5 and CYP3A4 Genetic Variants on Fentanyl",
    "Pharmacokinetics in a Pediatric Population. Clin Pharmacol Ther.",
    "2022;111(4):896-908. doi:10.1002/cpt.2506. PMID 34877660; PMCID PMC8940650."
  )
  vignette <- "Williams_2022_fentanyl"
  units <- list(time = "h", dosing = "ug", concentration = "ng/mL")

  covariateData <- list(
    WT = list(
      description        = "Body weight",
      units              = "kg",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Body weight at enrollment (median 7.7 kg, IQR 5.3-16.9 kg, range 1.9-138.0 kg; Williams 2022 Table 1). Fixed allometric scaling centered at 70 kg on CL and Q (exponent 0.75) and on Vc and Vp (exponent 1).",
      source_name        = "wt"
    ),
    PNA = list(
      description        = "Postnatal age",
      units              = "months",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Postnatal age at enrollment in months (median 9.0 months, IQR 3.8-58.5 months, range 0.1-270.9 months; Williams 2022 Table 1). Standardized by dividing by 9 months in (PNA / 9)^cov_pna_cl.",
      source_name        = "age"
    ),
    SCORE_STAT = list(
      description        = "STS-EACTS (STAT) Congenital Heart Surgery Mortality Category",
      units              = "(score)",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Time-fixed integer surgical severity category (1-5; O'Brien et al. 2009) from Williams 2022 Table 1 (1: 37.8%, 2: 28.6%, 3: 12.9%, 4: 17.1%, 5: 3.7%). Entered as (SCORE_STAT)^cov_score_stat_cl with category 1 as low-risk reference.",
      source_name        = "STAT"
    ),
    CYP3A5_STAR1_HET = list(
      description        = "CYP3A5*1 heterozygous (intermediate metabolizer) indicator",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0 (non-heterozygote; paired with CYP3A5_STAR1_HOM = 0 for poor metabolizer *3/*3, *3/*6, or *6/*6)",
      notes              = "Time-fixed germline genotype typing CYP3A5*3 (rs776746) and CYP3A5*6 (rs10264272); alleles without *3 or *6 are defined as *1. 1 = intermediate metabolizer (*1/*3 or *1/*6, n = 76 [17.5%]); 0 = otherwise. Paired with CYP3A5_STAR1_HOM inside model() to reconstruct the paper's 1/2/3 metabolizer status coding: cyp3a5_status = 3 - CYP3A5_STAR1_HET - 2 * CYP3A5_STAR1_HOM (1 = normal, 2 = intermediate, 3 = poor).",
      source_name        = "CYP3A5"
    ),
    CYP3A5_STAR1_HOM = list(
      description        = "CYP3A5*1/*1 homozygous (normal metabolizer) indicator",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0 (non-homozygous *1/*1; paired with CYP3A5_STAR1_HET = 0 for poor metabolizer *3/*3, *3/*6, or *6/*6)",
      notes              = "Time-fixed germline genotype typing CYP3A5*3 (rs776746) and CYP3A5*6 (rs10264272); alleles without *3 or *6 are defined as *1. 1 = normal metabolizer (*1/*1, n = 10 [2.3%]); 0 = otherwise. Paired with CYP3A5_STAR1_HET inside model() to reconstruct the paper's 1/2/3 metabolizer status coding: cyp3a5_status = 3 - CYP3A5_STAR1_HET - 2 * CYP3A5_STAR1_HOM (1 = normal, 2 = intermediate, 3 = poor).",
      source_name        = "CYP3A5"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description        = "Female sex indicator",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0 (male)",
      notes              = "Screened during covariate modeling (226/434 [52%] male, Table 1); not retained in the final model (Williams 2022 Methods and Results)."
    ),
    CREAT = list(
      description        = "Serum creatinine",
      units              = "mg/dL",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Extracted from EHR and screened during covariate modeling; not retained in the final model (Williams 2022 Methods and Results)."
    ),
    GA = list(
      description        = "Gestational age",
      units              = "weeks",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Tested via a Holford et al. maturation model against postnatal age; did not yield any improvement in objective function over age and was not retained (Williams 2022 Methods and Results)."
    ),
    SNP_CYP3A4_RS2242480_VAR_COUNT = list(
      description        = "CYP3A4*1G (rs2242480) variant allele count",
      units              = "(count)",
      type               = "count",
      reference_category = NULL,
      notes              = "Evaluated on CL in Table 2 ('CYP3A4*1G Model': theta4 = 0.03, 95% CI [-0.11, 0.17], 1.03-fold change for 2 alleles); not statistically significant and not retained in the final model."
    )
  )

  compartmentData <- list(
    central     = list(analyte = "fentanyl", units = "ug", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "fentanyl", units = "ug", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species        = "human",
    n_subjects     = 434L,
    n_studies      = 1L,
    age_range      = "0.1-270.9 months",
    age_median     = "9.0 months (IQR 3.8-58.5 months)",
    weight_range   = "1.9-138.0 kg",
    weight_median  = "7.7 kg (IQR 5.3-16.9 kg)",
    sex_female_pct = 47.9,
    race_ethnicity = c(
      White = 82.3,
      Black = 12.0,
      Asian = 1.4,
      American_Indian_or_Alaska_Native = 0.5,
      Other = 1.4,
      Unknown = 2.5
    ),
    disease_state  = "Pediatric patients with congenital heart disease receiving postoperative ICU care after corrective or palliative cardiac surgery (excluding ECMO and in-hospital mortality)",
    dose_range     = "Intravenous bolus and continuous infusion per ICU clinical care (4131 dosing events across 434 patients; median 7 [IQR 5-11, range 1-56] events per patient)",
    regions        = "USA (Vanderbilt University Medical Center)",
    notes          = "Demographics from Williams 2022 Table 1 (N = 434 subjects, 1937 remnant plasma fentanyl concentrations, 21% BLOQ at LLOQ 0.05 ng/mL, ULOQ 50 ng/mL). STAT category: 1 (37.8%), 2 (28.6%), 3 (12.9%), 4 (17.1%), 5 (3.7%). CYP3A5 metabolizer status (*3/*6): normal 10 (2.3%), intermediate 76 (17.5%), poor 348 (80.2%). Other screened covariates not retained: race, ancestry PCs 1-5, cardiopulmonary bypass time, CYP3A inducers/inhibitors, ABCB1 rs1045642."
  )

  ini({
    # Structural PK parameters at 70 kg reference (Williams 2022 Table 2, Final Model)
    lcl <- log(46.6);  label("Clearance at 70 kg, 9 months, STAT 1, CYP3A5 normal metabolizer (L/h)")  # Table 2 Final Model: theta1 = 46.6 (SE 6.2, 95% CI [34.4, 58.8]) L/h
    lvc <- log(277.5); label("Central volume of distribution at 70 kg (L)")                            # Table 2 Final Model: theta5 = 277.5 (SE 19.4, 95% CI [239.5, 315.5]) L
    lq  <- log(20.7);  label("Intercompartmental clearance at 70 kg (L/h)")                            # Table 2 Final Model: theta6 = 20.7 (SE 1.5, 95% CI [17.8, 23.6]) L/h
    lvp <- log(528.8); label("Peripheral volume of distribution at 70 kg (L)")                         # Table 2 Final Model: theta7 = 528.8 (SE 37.3, 95% CI [455.7, 601.9]) L

    # Allometric scaling exponents (Williams 2022 Methods & Table 2 Final Model, per Holford et al. 2013)
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of body weight on CL (unitless)")               # Methods & Table 2 Final Model: (wt/70)^0.75
    cov_wt_q  <- fixed(0.75); label("Allometric exponent of body weight on Q (unitless)")                # Methods & Table 2 Final Model: (wt/70)^0.75
    cov_wt_vc <- fixed(1);    label("Allometric exponent of body weight on Vc (unitless)")               # Methods & Table 2 Final Model: (wt/70)^1
    cov_wt_vp <- fixed(1);    label("Allometric exponent of body weight on Vp (unitless)")               # Methods & Table 2 Final Model: (wt/70)^1

    # Covariate effect exponents on CL (Williams 2022 Table 2, Final Model)
    cov_pna_cl        <-  0.04; label("Power exponent of postnatal age (months/9) on CL (unitless)")     # Table 2 Final Model: theta2 = 0.04 (SE 0.01, 95% CI [0.02, 0.06])
    cov_score_stat_cl <- -0.06; label("Power exponent of STAT surgical severity category on CL (unitless)") # Table 2 Final Model: theta3 = -0.06 (SE 0.05, 95% CI [-0.16, 0.04])
    cov_cyp3a5_cl     <- -0.25; label("Power exponent of CYP3A5 metabolizer status on CL (unitless)")    # Table 2 Final Model: theta4 = -0.25 (SE 0.12, 95% CI [-0.49, -0.01])

    # Inter-individual variability (diagonal lognormal variance = log(1 + CV^2); Table 2 Final Model)
    etalcl ~ log(1 + 0.479^2)  # Table 2 Final Model: 'omega_CL (%CV)' = 47.9% (SE 2.1%, 95% CI [43.8, 52.0]); variance = 0.2066
    etalvc ~ log(1 + 0.593^2)  # Table 2 Final Model: 'omega_V1 (%CV)' = 59.3% (SE 5.5%, 95% CI [48.5, 70.1]); variance = 0.3013
    etalq  ~ log(1 + 0.700^2)  # Table 2 Final Model: 'omega_Q (%CV)' = 70.0% (SE 8.8%, 95% CI [52.8, 87.2]); variance = 0.3988
    etalvp ~ log(1 + 0.700^2)  # Table 2 Final Model: 'omega_V2 (%CV)' = 70.0% (SE 5.8%, 95% CI [58.6, 81.4]); variance = 0.3988

    # Combined proportional and additive residual error (Williams 2022 Table 2, Final Model)
    propSd <- 0.449; label("Proportional residual error (fraction)")                                   # Table 2 Final Model: sigma_prop = 44.9% CV (SE 1.6%, 95% CI [41.8, 48.0])
    addSd  <- 0.02;  label("Additive residual error (ng/mL)")                                          # Table 2 Final Model: sigma_add = 0.02 ng/mL (SE <0.01, 95% CI [0.01, 0.03])
  })

  model({
    # 1. Reconstruct paper's 1/2/3 CYP3A5 metabolizer status from paired binary genotype indicators:
    #    1 = normal (*1/*1), 2 = intermediate (*1/*3 or *1/*6), 3 = poor (*3/*3, *3/*6, *6/*6)
    cyp3a5_status <- 3 - CYP3A5_STAR1_HET - 2 * CYP3A5_STAR1_HOM

    # 2. Individual PK parameters (Williams 2022 Results equations & Table 2 Final Model)
    cl <- exp(lcl + etalcl) *
      (WT / 70)^cov_wt_cl *
      (PNA / 9)^cov_pna_cl *
      (SCORE_STAT)^cov_score_stat_cl *
      (cyp3a5_status)^cov_cyp3a5_cl
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    q  <- exp(lq + etalq) * (WT / 70)^cov_wt_q
    vp <- exp(lvp + etalvp) * (WT / 70)^cov_wt_vp

    # 3. Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 4. Two-compartment ODE system (IV dosing into central in ug; volumes in L)
    d/dt(central)     <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # 5. Plasma concentration (ug/L == ng/mL) and combined residual error
    Cc <- central / vc
    Cc ~ prop(propSd) + add(addSd)
  })
}
