Zhao_2024_relatlimab_final <- function() {
  description <- "Two-compartment population PK model for intravenous relatlimab (anti-LAG-3 IgG4) with nivolumab, with parallel linear time-varying (sigmoid Emax in time) and Michaelis-Menten clearance; parsimonious final covariate model of Zhao 2024 (adults with advanced melanoma and other solid tumors)"
  reference <- "Zhao Y, Hu Z, Bathena SP, Keidel S, Miller-Moslin K, Statkevich P, Bello A, Roy A, Suryawanshi S. Model-Informed Clinical Pharmacology Profile of a Novel Fixed-Dose Combination of Nivolumab and Relatlimab in Adult and Adolescent Patients with Solid Tumors. Clin Cancer Res. 2024;30(14):3050-3058. doi:10.1158/1078-0432.CCR-23-2396. Supporting source: US FDA Multi-disciplinary Review and Evaluation, BLA 761234 (Opdualag), 2022, Table 77 (the applicant's copy of the same final-model estimates)."
  vignette <- "Zhao_2024_nivolumab_relatlimab"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    central = list(analyte = "relatlimab", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "relatlimab", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power scaling on CL0, VC and VP with reference 75 kg (Table S3 Note 1). The full model's weight effect on Q (RSE 64%) was removed in the final model.",
      source_name = "WTB"
    ),
    CRCL = list(
      description = "Baseline estimated glomerular filtration rate (BSA-normalized)",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Power scaling on CL0 with reference 90 mL/min/1.73 m^2. Source column BGFR; stored under the canonical CRCL as in the sibling nivolumab models.",
      source_name = "BGFR"
    ),
    ALB = list(
      description = "Baseline serum albumin",
      units = "g/dL",
      type = "continuous",
      reference_category = NULL,
      notes = "Power scaling on CL0 with reference 4 g/dL.",
      source_name = "BALB"
    ),
    LDH = list(
      description = "Baseline serum lactate dehydrogenase activity",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters CL0 as (log(LDH) / log(235))^cov_ldh_cl, centred on the 235 U/L (LDH/ULN = 0.8) reference subject; the source's LDHULN_REF constant is not printed. See Zhao_2024_relatlimab_full.R and the vignette Assumptions and deviations. With only LDH/ULN available, LDH = LDHN x 293.75 U/L.",
      source_name = "BLDH"
    ),
    SEXF = list(
      description = "Biological sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Exponential effects on CL0 and VC if female.",
      source_name = "SEX"
    ),
    ECOG_GE1 = list(
      description = "Baseline ECOG performance status > 0 indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ECOG PS = 0)",
      notes = "Exponential effect on CL0 and an additive effect on EMAX of the time-varying CL.",
      source_name = "PS"
    ),
    FORM_RELATLIMAB_SAV = list(
      description = "Drug-product indicator: 1 = relatlimab and nivolumab given from single-agent vials (sequential or coadministered), 0 = nivolumab/relatlimab fixed-dose combination (FDC)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (FDC)",
      notes = "Exponential effect on CL0 (Table S3 CL_SAV). The monotherapy effect was dropped in the final model, so relatlimab monotherapy is coded 0 here.",
      source_name = "DP"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "In the full model (Table S2 CL_AGE = -0.0715, RSE 84.1%); removed from the final model because RSE > 50% (Supplementary Information)."
    ),
    RACE_BLACK = list(
      description = "African American race indicator",
      units = "(binary)",
      type = "binary",
      notes = "In the full model (Table S2 CL_RACE-AA = -0.120, RSE 84.3%); removed from the final model."
    ),
    RACE_ASIAN = list(
      description = "Asian race indicator",
      units = "(binary)",
      type = "binary",
      notes = "In the full model (Table S2 CL_RACE-ASIAN = -0.0862, RSE 102%); removed from the final model."
    ),
    PRIOR_CHECKPOINT_INHIBITOR = list(
      description = "Prior anti-PD-(L)1 immunotherapy indicator (melanoma patients)",
      units = "(binary)",
      type = "binary",
      notes = "In the full model (Table S2 CL_Prior-IO MEL = -0.0675, RSE 56.7%); removed from the final model."
    ),
    TUMTP_OTHER = list(
      description = "Other (non-melanoma) solid tumor indicator",
      units = "(binary)",
      type = "binary",
      notes = "In the full model (Table S2 CL_OTHER TUMOR = 0.0675, RSE 67.8%); removed from the final model."
    ),
    CONMED_NIVOLUMAB = list(
      description = "Nivolumab co-administration indicator",
      units = "(binary)",
      type = "binary",
      notes = "The full model's monotherapy effect (Table S2 CL_MONO = 0.0351, RSE 354%) was removed from the final model."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1713L,
    n_studies = 2L,
    n_observations = 10015L,
    age_range = "17 - 92 years (median 62; mean 60.7, SD 13.1)",
    age_median = "62 years",
    weight_range = "37 - 170 kg (median 76.5; mean 78.0, SD 18.3)",
    weight_median = "76.5 kg",
    sex_female_pct = 38.4,
    race_ethnicity = c(White = 94.8, `Black/African American` = 1.0, Asian = 2.4, Other = 1.5, Missing = 0.3),
    disease_state = "Unresectable or metastatic melanoma (first-line n = 456; prior anti-PD-1 treated n = 791) and other advanced solid tumors (n = 466)",
    dose_range = "Relatlimab 20 - 800 mg Q2W as monotherapy or with nivolumab (single-agent vials or FDC 80/20 to 240/240 mg Q2W), and FDC 480/160 to 480/1,440 mg Q4W; 60-minute intravenous infusions",
    regions = "Global (RELATIVITY-047 and RELATIVITY-020)",
    ecog_distribution = "PS 0 63.4%, PS 1 35.1%, PS 2 0.8%, missing 0.7%",
    renal_function = "Baseline eGFR median 88.5 (range 25.7 - 159) mL/min/1.73 m^2",
    albumin = "Baseline albumin median 4 (range 2 - 6) g/dL",
    ldh = "Baseline LDH median 230 (range 60 - 7,464) U/L",
    notes = "Same analysis dataset as Zhao_2024_relatlimab_full.R (Table 1 of Zhao 2024). The final model removed every full-model covariate with RSE > 50%; the paper reports that the full and final PK parameters were comparable and used the full model for its simulations."
  )

  ini({
    # Structural parameters (Table S3, final relatlimab model; reference
    # subject as in Table S3 Note 1). mL/h -> L/day: x 24 / 1000.
    lcl <- log(6.97 * 24 / 1000); label("Baseline linear clearance CL0_REF at the reference covariates (L/day)") # Table S3: CL0_REF = 6.97 mL/h
    lvc <- log(4.13);             label("Central volume of distribution VC_REF (L)")                               # Table S3: VC_REF = 4.13 L
    lq  <- log(25.5 * 24 / 1000); label("Intercompartmental clearance Q_REF (L/day)")                              # Table S3: Q_REF = 25.5 mL/h
    lvp <- log(2.97);             label("Peripheral volume of distribution VP_REF (L)")                            # Table S3: VP_REF = 2.97 L

    lvmax <- log(0.0776 * 24); label("Maximum nonlinear elimination rate VMAX (mg/day)") # Table S3: VMAX = 0.0776 mg/h
    lkm   <- log(1.47);        label("Michaelis-Menten constant KM (ug/mL)")             # Table S3: KM = 1.47 mg/L

    cov_wt_cl <- 0.722; label("Power exponent of WT on CL0 (unitless)") # Table S3: CL_WTB = 0.722
    cov_wt_vc <- 0.370; label("Power exponent of WT on VC (unitless)")  # Table S3: VC_WTB = 0.370
    cov_wt_vp <- 0.633; label("Power exponent of WT on VP (unitless)")  # Table S3: VP_WTB = 0.633

    cl_t50       <- 3.19e3 / 24; label("Time at which the change in CL is 50%% of EMAX (day)")    # Table S3: T50 = 3.19E+03 h
    cl_time_max  <- -0.0492;     label("Maximal change in log CL with time, EMAX_REF (unitless)") # Table S3: EMAX = -0.0492
    cl_time_hill <- 4.03;        label("Hill / sigmoidicity exponent of time on CL (unitless)")   # Table S3: Hill = 4.03

    cov_crcl_cl                <-  0.234; label("Power exponent of eGFR (CRCL) on CL0 (unitless)")                          # Table S3: CL_BGFR = 0.234
    cov_alb_cl                 <- -0.868; label("Power exponent of ALB on CL0 (unitless)")                                  # Table S3: CL_BALB = -0.868
    cov_ldh_cl                 <-  0.991; label("Power exponent on log(LDH)/log(235) for CL0 (unitless)")                   # Table S3: CL_BLDH = 0.991
    cov_sexf_cl                <- -0.199; label("Exponential coefficient of female sex on CL0 (unitless)")                  # Table S3: CL_SEX = -0.199
    cov_ecog_ge1_cl            <-  0.120; label("Exponential coefficient of ECOG PS > 0 on CL0 (unitless)")                 # Table S3: CL_PS = 0.120
    cov_form_relatlimab_sav_cl <-  0.156; label("Exponential coefficient of single-agent-vial drug product on CL0 (unitless)") # Table S3: CL_SAV = 0.156

    cov_sexf_vc <- -0.154; label("Exponential coefficient of female sex on VC (unitless)") # Table S3: VC_SEX = -0.154

    cov_ecog_ge1_cl_time_max <- -0.148; label("Additive effect of ECOG PS > 0 on EMAX (unitless)") # Table S3: EMAX_PS = -0.148

    etalcl + etalvc ~ c(0.144,
                        0.0462, 0.0633) # Table S3: omega2 CL = 0.144, CL:V1 = 0.0462 (corr 0.484), omega2 V1 = 0.0633
    etalvp ~ 0.170                       # Table S3: omega2 V2 = 0.170 (SD 0.412)
    etalvmax ~ 0.203                     # Table S3: omega2 Vmax = 0.203 (SD 0.451)
    etacl_time_max ~ 0.101               # Table S3: omega2 EMAX = 0.101 (SD 0.318); additive on EMAX

    # Table S3 prints the additive error as '357' with units ug/mL; FDA review
    # Table 77 prints 0.357 ug/mL for the same estimate (SE 0.00895, RSE 2.51%).
    addSd  <- 0.357; label("Additive residual error (ug/mL)")       # FDA BLA 761234 review Table 77: 0.357 ug/mL (Table S3 prints 357)
    propSd <- 0.204; label("Proportional residual error (fraction)") # Table S3: Proportional Error = 0.204
  })
  model({
    cl_base <- exp(lcl + etalcl) *
      (WT / 75)^cov_wt_cl *
      (CRCL / 90)^cov_crcl_cl *
      (ALB / 4)^cov_alb_cl *
      (log(LDH) / log(235))^cov_ldh_cl *
      exp(cov_sexf_cl * SEXF +
        cov_ecog_ge1_cl * ECOG_GE1 +
        cov_form_relatlimab_sav_cl * FORM_RELATLIMAB_SAV)

    vc <- exp(lvc + etalvc) * (WT / 75)^cov_wt_vc * exp(cov_sexf_vc * SEXF)
    q  <- exp(lq)
    vp <- exp(lvp + etalvp) * (WT / 75)^cov_wt_vp

    # Time-varying linear clearance; t is time since the first dose.
    cl_time_max_i <- cl_time_max + cov_ecog_ge1_cl_time_max * ECOG_GE1 + etacl_time_max
    cl <- cl_base * exp(cl_time_max_i * t^cl_time_hill / (cl_t50^cl_time_hill + t^cl_time_hill))

    vmax <- exp(lvmax + etalvmax)
    km   <- exp(lkm)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    Cc <- central / vc

    d/dt(central)     <- -kel * central - vmax * Cc / (km + Cc) - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    Cc ~ add(addSd) + prop(propSd)
  })
}
