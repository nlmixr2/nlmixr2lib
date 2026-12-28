Xin_2021_teprotumumab <- function() {
  description <- "Two-compartment population PK model with linear elimination for teprotumumab (anti-IGF-1R IgG1, CHO-derived) in adults with active thyroid eye disease and advanced solid tumours, with a female-sex effect on the central volume (Xin 2021)"
  reference <- paste(
    "Xin Y, Xu F, Gao Y, Bhatt N, Chamberlain J, Sile S, Hammel S, Holt RJ,",
    "Ramanathan S. Pharmacokinetics and Exposure-Response Relationship of",
    "Teprotumumab, an Insulin-Like Growth Factor-1 Receptor-Blocking",
    "Antibody, in Thyroid Eye Disease. Clin Pharmacokinet.",
    "2021;60(8):1029-1040. doi:10.1007/s40262-021-01003-3",
    sep = " "
  )
  vignette <- "Xin_2021_teprotumumab"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    central = list(analyte = "teprotumumab", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "teprotumumab", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    SEXF = list(
      description = "Sex (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Exponential effect on Vc: Vc = 3.94 * exp(-0.191 * SEXF). Table 2 prints 'Influence of sex on Vc' = -0.191 and the Results give the typical Vc as 3.25 L for women and 3.94 L for men; 3.94 * exp(-0.191) = 3.256 L reproduces the printed 3.25 L, whereas a linear 3.94 * (1 - 0.191) = 3.19 L does not, which fixes the exponential form. Male is the reference because the typical Vc of 3.94 L is the male value.",
      source_name = "sex"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      notes = "Screened in the stepwise covariate analysis and not retained ('sex but not weight was identified as a significant covariate on ... Vc', Discussion). Dosing is weight-based (mg/kg), so body weight sets the dose in mg but does not enter the PK parameters. Table 1 median 74.8 kg (range 45.8-169)."
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened, not retained (Results, Final Population PK Results). Table 1 median 52 years (18-80)."
    ),
    CRCL = list(
      description = "Baseline creatinine clearance (not BSA-normalised)",
      units = "mL/min",
      type = "continuous",
      notes = "Screened, not retained. Table 1 median 104 mL/min (41.6-278)."
    ),
    TBILI = list(
      description = "Baseline total bilirubin",
      units = "umol/L",
      type = "continuous",
      notes = "Screened, not retained. Table 1 median 8 umol/L (2.74-24.3)."
    ),
    AST = list(
      description = "Baseline aspartate aminotransferase",
      units = "U/L",
      type = "continuous",
      notes = "Screened, not retained. Table 1 median 21 U/L (11-221)."
    ),
    ALT = list(
      description = "Baseline alanine aminotransferase",
      units = "U/L",
      type = "continuous",
      notes = "Screened, not retained. Table 1 median 20 U/L (7-174)."
    ),
    SMOKE = list(
      description = "Current tobacco user",
      units = "(binary)",
      type = "binary",
      notes = "Screened, not retained (Discussion: 'smoking was not a covariate impacting teprotumumab pharmacokinetics'). Table 1: missing/non-user/user 36/63/20. Race and ethnicity were screened on the same footing and are likewise absent."
    ),
    DIS_CANCER = list(
      description = "Oncology (advanced solid tumour or lymphoma) patient versus thyroid eye disease patient",
      units = "(binary)",
      type = "binary",
      notes = "Deliberately not included: the Discussion reports roughly 35% lower observed CL in thyroid eye disease than in oncology patients but states that adding disease status did not change the identified covariates, did not improve the fit to the two thyroid eye disease studies and left thyroid eye disease exposures very similar. The typical values therefore describe the pooled population (36 oncology, 83 thyroid eye disease)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 119L,
    n_studies = 3L,
    n_observations = 1060L,
    age_range = "18-80 years",
    age_median = "52 years",
    weight_range = "45.8-169 kg",
    weight_median = "74.8 kg",
    sex_female_pct = 60.5,
    race_ethnicity = c(White = 86.6, Black = 8.4, Asian = 2.5, Other = 2.5),
    disease_state = "Active moderate-to-severe thyroid eye disease (n = 83, phase II NCT01868997 and phase III NCT03461211) pooled with advanced solid tumours or lymphoma (n = 36, phase I NCT00400361, CHO-derived material only)",
    dose_range = "3-16 mg/kg IV every week or every 3 weeks (phase I); 10 mg/kg IV then 20 mg/kg IV every 3 weeks for 7 further infusions (phase II/III), 60-90 min infusions",
    regions = "Not reported",
    notes = "Table 1 of Xin 2021 (final population PK dataset). 462 concentrations from 36 oncology subjects and 598 from 83 thyroid eye disease subjects; 8.8% of samples below the LLOQ were omitted. Concentrations were modelled on the log scale with FOCE-I in NONMEM 7.3. Only 2 of 83 thyroid eye disease patients were confirmed ADA positive, with no titre and no PK impact."
  )

  ini({
    # Table 2 'Final population PK model' column.
    lcl <- log(0.334); label("Clearance CL (L/day)") # Table 2: CL = 0.334 L/day (0.324-0.345)
    lvc <- log(3.94); label("Central volume of distribution Vc in males (L)") # Table 2: Vc = 3.94 L (3.65-4.26)
    lq <- log(0.859); label("Intercompartmental clearance Q (L/day)") # Table 2: Q = 0.859 L/day (0.85-0.869)
    lvp <- log(4.21); label("Peripheral volume of distribution Vp (L)") # Table 2: Vp = 4.21 L (4.14-4.27)

    cov_sexf_vc <- -0.191; label("Log-scale effect of female sex on Vc (unitless)") # Table 2: Influence of sex on Vc = -0.191 (-0.246 to -0.136); Results: female Vc 3.25 L

    # IIV printed as %. No CV definition is given, so the log-normal
    # CV = sqrt(exp(omega^2) - 1) convention is used; the CL-Vc covariance
    # is printed on the variance scale and is used as printed.
    etalcl + etalvc ~ c(
      log(1 + 0.430^2),
      0.0763, log(1 + 0.277^2)
    ) # Table 2: IIV on CL 43.0%, IIV on Vc 27.7%, Covariance between CL and Vc 0.0763
    etalq ~ log(1 + 0.478^2) # Table 2: IIV on Q 47.8%
    etalvp ~ log(1 + 0.254^2) # Table 2: IIV Vp 25.4%

    # Log-transformed concentrations with an additive residual on the log
    # scale (Methods), reported as a percentage.
    expSd <- 0.180; label("Additive residual error on log concentration, log-scale SD (unitless)") # Table 2: Residual error = 18.0%
  })

  model({
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + cov_sexf_vc * SEXF + etalvc)
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d / dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d / dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ lnorm(expSd)
  })
}
