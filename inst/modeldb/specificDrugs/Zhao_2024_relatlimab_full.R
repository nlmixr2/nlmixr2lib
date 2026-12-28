Zhao_2024_relatlimab_full <- function() {
  description <- "Two-compartment population PK model for intravenous relatlimab (anti-LAG-3 IgG4) given alone or with nivolumab, with parallel linear time-varying (sigmoid Emax in time) and Michaelis-Menten clearance; full covariate model used for all model applications in Zhao 2024 (adults with advanced melanoma and other solid tumors)"
  reference <- "Zhao Y, Hu Z, Bathena SP, Keidel S, Miller-Moslin K, Statkevich P, Bello A, Roy A, Suryawanshi S. Model-Informed Clinical Pharmacology Profile of a Novel Fixed-Dose Combination of Nivolumab and Relatlimab in Adult and Adolescent Patients with Solid Tumors. Clin Cancer Res. 2024;30(14):3050-3058. doi:10.1158/1078-0432.CCR-23-2396. Supporting source: US FDA Multi-disciplinary Review and Evaluation, BLA 761234 (Opdualag), 2022, Tables 77-78 and Figure 14 (the applicant's copy of the same analysis)."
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
      notes = "Power scaling on CL0, VC, Q and VP with reference 75 kg (Supplementary Information equations; Table S2 Note 1). Source column WTB / BBWT.",
      source_name = "WTB"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Power scaling on CL0 with reference 60 years (Supplementary Information equations). Also defines the adolescent band (12-17 years) on which the paper's extrapolated adolescent effects act; the estimation dataset had no adolescents (youngest patient 17 years per Table 1, though the Methods state none was enrolled).",
      source_name = "AGE"
    ),
    CRCL = list(
      description = "Baseline estimated glomerular filtration rate (BSA-normalized)",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Power scaling on CL0 with reference 90 mL/min/1.73 m^2 (Supplementary Information equations, eGFRB_REF). Source column BGFR / eGFRB; stored under the canonical CRCL as in the sibling nivolumab models. The estimating equation is not named in the source.",
      source_name = "BGFR"
    ),
    ALB = list(
      description = "Baseline serum albumin",
      units = "g/dL",
      type = "continuous",
      reference_category = NULL,
      notes = "Power scaling on CL0 with reference 4 g/dL (Supplementary Information equations, ALBB_REF).",
      source_name = "BALB"
    ),
    LDH = list(
      description = "Baseline serum lactate dehydrogenase activity",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters CL0 as a power of a ratio of logs, (log(LDH) / log(235))^cov_ldh_cl, the BMS form also used in Sanghavi_2020_ipilimumab.R. The source prints the term as (log(LDHN * LDHULN_REF) / log(LDHULN_REF))^CL_LDHN with LDHN = LDH / ULN, but never prints LDHULN_REF, and states the reference subject has LDHN = 0.8, which the printed denominator would not make the reference. The maintainers therefore centre the term on the Figure 2 reference subject, 235 U/L (= LDHN 0.8), so CL0_REF is CL0 at the stated reference. A user holding only LDH normalized to the ULN can supply LDH = LDHN x 293.75 U/L (235 / 0.8). See the vignette Assumptions and deviations.",
      source_name = "BLDH"
    ),
    SEXF = list(
      description = "Biological sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Exponential effects on CL0 and VC 'if female' (Supplementary Information equations). Same orientation as the canonical SEXF.",
      source_name = "SEX"
    ),
    ECOG_GE1 = list(
      description = "Baseline ECOG performance status > 0 indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ECOG PS = 0)",
      notes = "Exponential effect on CL0 and an additive effect on EMAX of the time-varying CL 'if PS > 0' (Supplementary Information equations).",
      source_name = "PS"
    ),
    RACE_BLACK = list(
      description = "African American race indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (White / other)",
      notes = "Exponential effect on CL0 'if African American' (Table S2 CL_RACE-AA). Not retained in the final model (Zhao_2024_relatlimab_final.R).",
      source_name = "RACE"
    ),
    RACE_ASIAN = list(
      description = "Asian race indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (White / other)",
      notes = "Exponential effect on CL0 'if Asian' (Table S2 CL_RACE-ASIAN). Not retained in the final model.",
      source_name = "RACE"
    ),
    PRIOR_CHECKPOINT_INHIBITOR = list(
      description = "Prior anti-PD-(L)1 immunotherapy indicator (melanoma patients)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (first-line melanoma)",
      notes = "One level of the source's three-level patient-population covariate POP (1L MEL = reference, prior-IO MEL, OTHER tumor types). Set to 1 for adult melanoma patients previously treated with anti-PD-(L)1 therapy. The model applies the effect only when TUMTP_OTHER = 0 so the two indicators stay mutually exclusive.",
      source_name = "POP"
    ),
    TUMTP_OTHER = list(
      description = "Other (non-melanoma) solid tumor indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (melanoma)",
      notes = "The 'OTHER' level of the patient-population covariate POP: any solid tumor other than melanoma in RELATIVITY-020 (n = 466 of 1,713; Table 1, composition not itemised).",
      source_name = "POP"
    ),
    CONMED_NIVOLUMAB = list(
      description = "Nivolumab co-administration indicator (1 = relatlimab given with nivolumab, 0 = relatlimab monotherapy)",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (combination with nivolumab)",
      notes = "The source codes the contrast as monotherapy (CL_MONO applied 'if monotherapy'); this model applies it as exp(cov_conmed_nivolumab_cl * (1 - CONMED_NIVOLUMAB)), so the reference subject has CONMED_NIVOLUMAB = 1. Relatlimab monotherapy was 21 of 1,713 patients (Table 1).",
      source_name = "MONO"
    ),
    FORM_RELATLIMAB_SAV = list(
      description = "Drug-product indicator: 1 = relatlimab and nivolumab given from single-agent vials (sequential or coadministered), 0 = nivolumab/relatlimab fixed-dose combination (FDC)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (FDC)",
      notes = "Exponential effect on CL0 'if drug product is SAV' (Table S2 CL_SAV); Figure 2 'Drug product SAV:FDC (n = 1,279:413)'. Set to 0 for relatlimab monotherapy, which carries its own effect through CONMED_NIVOLUMAB.",
      source_name = "DP"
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
    notes = "Table 1 of Zhao 2024 (relatlimab analysis dataset): RELATIVITY-047 (CA224047, n = 332 with PK) and RELATIVITY-020 (CA224020, n = 1,381 with PK). Adolescents were eligible but none were enrolled. Combination therapy 98.8%, monotherapy 1.2%; relatlimab ADA-positive 11.2%."
  )

  ini({
    # Structural parameters (Table S2, full relatlimab model). Reference
    # subject: 60-year-old white male, 75 kg, first-line melanoma, eGFR 90
    # mL/min/1.73 m^2, albumin 4 g/dL, LDH/ULN 0.8 (235 U/L), PS 0, receiving
    # the nivolumab/relatlimab FDC. Clearances are printed in mL/h and are
    # converted to L/day (x 24 / 1000) because this model keeps time in days.
    lcl <- log(7.00 * 24 / 1000); label("Baseline linear clearance CL0_REF at the reference covariates (L/day)") # Table S2: CL0_REF = 7.00 mL/h
    lvc <- log(4.13);             label("Central volume of distribution VC_REF (L)")                               # Table S2: VC_REF = 4.13 L
    lq  <- log(24.5 * 24 / 1000); label("Intercompartmental clearance Q_REF (L/day)")                              # Table S2: Q_REF = 24.5 mL/h
    lvp <- log(2.88);             label("Peripheral volume of distribution VP_REF (L)")                            # Table S2: VP_REF = 2.88 L

    # Parallel Michaelis-Menten elimination. VMAX printed in mg/h, converted to
    # mg/day; KM printed in mg/L (= ug/mL).
    lvmax <- log(0.0751 * 24); label("Maximum nonlinear elimination rate VMAX (mg/day)")                         # Table S2: VMAX = 0.0751 mg/h
    lkm   <- log(1.37);        label("Michaelis-Menten constant KM (ug/mL)")                                     # Table S2: KM = 1.37 mg/L

    # Body-weight power exponents (reference 75 kg).
    cov_wt_cl <- 0.740; label("Power exponent of WT on CL0 (unitless)") # Table S2: CL_WTB = 0.740
    cov_wt_vc <- 0.367; label("Power exponent of WT on VC (unitless)")  # Table S2: VC_WTB = 0.367
    cov_wt_q  <- 0.281; label("Power exponent of WT on Q (unitless)")   # Table S2: Q_WTB = 0.281
    cov_wt_vp <- 0.653; label("Power exponent of WT on VP (unitless)")  # Table S2: VP_WTB = 0.653

    # Time-varying linear clearance, CL0 * exp(EMAX * t^HILL / (T50^HILL + t^HILL)).
    # T50 printed in hours (3.19E+03 h = 132.9 days, 'approximately 133 days').
    cl_t50       <- 3.19e3 / 24; label("Time at which the change in CL is 50%% of EMAX (day)")         # Table S2: T50 = 3.19E+03 h
    cl_time_max  <- -0.0530;     label("Maximal change in log CL with time, EMAX_REF (unitless)")      # Table S2: EMAX = -0.0530
    cl_time_hill <- 4.00;        label("Hill / sigmoidicity exponent of time on CL (unitless)")        # Table S2: Hill = 4.00

    # Covariate effects on CL0: power on continuous covariates, exponential
    # on indicators (Supplementary Information CL0_TV equation).
    cov_age_cl                        <- -0.0715; label("Power exponent of AGE on CL0 (unitless)")                                          # Table S2: CL_AGE = -0.0715
    cov_crcl_cl                       <-  0.209;  label("Power exponent of eGFR (CRCL) on CL0 (unitless)")                                  # Table S2: CL_BGFR = 0.209
    cov_alb_cl                        <- -0.758;  label("Power exponent of ALB on CL0 (unitless)")                                          # Table S2: CL_BALB = -0.758
    cov_ldh_cl                        <-  1.12;   label("Power exponent on log(LDH)/log(235) for CL0 (unitless)")                           # Table S2: CL_BLDH = 1.12
    cov_sexf_cl                       <- -0.211;  label("Exponential coefficient of female sex on CL0 (unitless)")                          # Table S2: CL_SEX = -0.211
    cov_race_black_cl                 <- -0.120;  label("Exponential coefficient of African American race on CL0 (unitless)")               # Table S2: CL_RACE-AA = -0.120
    cov_race_asian_cl                 <- -0.0862; label("Exponential coefficient of Asian race on CL0 (unitless)")                          # Table S2: CL_RACE-ASIAN = -0.0862
    cov_ecog_ge1_cl                   <-  0.100;  label("Exponential coefficient of ECOG PS > 0 on CL0 (unitless)")                         # Table S2: CL_PS = 0.100
    cov_prior_checkpoint_inhibitor_cl <- -0.0675; label("Exponential coefficient of prior-IO melanoma on CL0 (unitless)")                   # Table S2: CL_Prior-IO MEL = -0.0675
    cov_tumtp_other_cl                <-  0.0675; label("Exponential coefficient of other (non-melanoma) tumors on CL0 (unitless)")         # Table S2: CL_OTHER TUMOR = 0.0675
    cov_conmed_nivolumab_cl           <-  0.0351; label("Exponential coefficient of relatlimab monotherapy (CONMED_NIVOLUMAB = 0) on CL0 (unitless)") # Table S2: CL_MONO = 0.0351
    cov_form_relatlimab_sav_cl        <-  0.164;  label("Exponential coefficient of single-agent-vial drug product on CL0 (unitless)")      # Table S2: CL_SAV = 0.164

    # Covariate effect on VC.
    cov_sexf_vc <- -0.155; label("Exponential coefficient of female sex on VC (unitless)") # Table S2: VC_SEX = -0.155

    # Adolescent (12-17 years) extrapolation. No adolescent received
    # relatlimab; for the adolescent dose simulations the paper applied the
    # nivolumab model's estimated adolescent effects to linear relatlimab CL
    # and VC (Methods 'Simulations to inform adolescent pediatric dose
    # recommendations'; Discussion). Fixed here at the nivolumab estimates.
    cov_ado_cl <- fixed(-0.449); label("Exponential coefficient of adolescent age (12-17 y) on linear CL0, borrowed from nivolumab (unitless)") # Table S4: CL_ADO = -0.449 (nivolumab), applied to relatlimab per Methods
    cov_ado_vc <- fixed(-0.171); label("Exponential coefficient of adolescent age (12-17 y) on VC, borrowed from nivolumab (unitless)")        # Table S4: VC_ADO = -0.171 (nivolumab), applied to relatlimab per Methods

    # Additive covariate effect on EMAX.
    cov_ecog_ge1_cl_time_max <- -0.145; label("Additive effect of ECOG PS > 0 on EMAX (unitless)") # Table S2: EMAX_PS = -0.145

    # Inter-individual variability (Table S2 'Random Effects', variance with
    # SD in parentheses; CL:V1 covariance with correlation 0.413). V1 = VC,
    # V2 = VP. EMAX carries an additive normal eta.
    etalcl + etalvc ~ c(0.131,
                        0.0364, 0.0594) # Table S2: omega2 CL = 0.131, CL:V1 = 0.0364 (corr 0.413), omega2 V1 = 0.0594
    etalvp ~ 0.188                       # Table S2: omega2 V2 = 0.188 (SD 0.434)
    etalvmax ~ 0.219                     # Table S2: omega2 Vmax = 0.219 (SD 0.468)
    etacl_time_max ~ 0.103               # Table S2: omega2 EMAX = 0.103 (SD 0.321); additive on EMAX

    # Residual error: combined additive + proportional, both reported as
    # standard deviations (FDA review Table 77 lists them as THETAs).
    addSd  <- 0.317; label("Additive residual error (ug/mL)")      # Table S2: Additive Error = 0.317 ug/mL
    propSd <- 0.206; label("Proportional residual error (fraction)") # Table S2: Proportional Error = 0.206
  })
  model({
    # Prior-IO melanoma and other tumor types are levels of one patient-
    # population factor; the prior-IO effect is applied to melanoma only.
    prior_io_mel <- PRIOR_CHECKPOINT_INHIBITOR * (1 - TUMTP_OTHER)
    mono <- 1 - CONMED_NIVOLUMAB
    # Adolescent indicator (12-17 years). The borrowed adolescent effects
    # were not part of the estimation; they reproduce the paper's adolescent
    # extrapolation (Table S9).
    ado <- (AGE >= 12) * (1 - (AGE >= 18))

    cl_base <- exp(lcl + etalcl) *
      (WT / 75)^cov_wt_cl *
      (AGE / 60)^cov_age_cl *
      (CRCL / 90)^cov_crcl_cl *
      (ALB / 4)^cov_alb_cl *
      (log(LDH) / log(235))^cov_ldh_cl *
      exp(cov_sexf_cl * SEXF +
        cov_ecog_ge1_cl * ECOG_GE1 +
        cov_race_black_cl * RACE_BLACK +
        cov_race_asian_cl * RACE_ASIAN +
        cov_prior_checkpoint_inhibitor_cl * prior_io_mel +
        cov_tumtp_other_cl * TUMTP_OTHER +
        cov_form_relatlimab_sav_cl * FORM_RELATLIMAB_SAV +
        cov_conmed_nivolumab_cl * mono +
        cov_ado_cl * ado)

    vc <- exp(lvc + etalvc) * (WT / 75)^cov_wt_vc * exp(cov_sexf_vc * SEXF + cov_ado_vc * ado)
    q  <- exp(lq) * (WT / 75)^cov_wt_q
    vp <- exp(lvp + etalvp) * (WT / 75)^cov_wt_vp

    # Time-varying linear clearance; t is time since the first dose.
    cl_time_max_i <- cl_time_max + cov_ecog_ge1_cl_time_max * ECOG_GE1 + etacl_time_max
    cl <- cl_base * exp(cl_time_max_i * t^cl_time_hill / (cl_t50^cl_time_hill + t^cl_time_hill))

    vmax <- exp(lvmax + etalvmax)
    km   <- exp(lkm)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Dose in mg and volumes in L -> central / vc is mg/L = ug/mL.
    Cc <- central / vc

    d/dt(central)     <- -kel * central - vmax * Cc / (km + Cc) - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    Cc ~ add(addSd) + prop(propSd)
  })
}
