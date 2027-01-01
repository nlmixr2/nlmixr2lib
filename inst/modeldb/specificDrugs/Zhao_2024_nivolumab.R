Zhao_2024_nivolumab <- function() {
  description <- "Two-compartment population PK model for intravenous nivolumab (anti-PD-1 IgG4) given alone or with relatlimab, with time-varying clearance (sigmoid Emax in time) and adolescent / pediatric effects on CL and VC; full model of Zhao 2024 (adults and children with melanoma and other solid tumors)"
  reference <- "Zhao Y, Hu Z, Bathena SP, Keidel S, Miller-Moslin K, Statkevich P, Bello A, Roy A, Suryawanshi S. Model-Informed Clinical Pharmacology Profile of a Novel Fixed-Dose Combination of Nivolumab and Relatlimab in Adult and Adolescent Patients with Solid Tumors. Clin Cancer Res. 2024;30(14):3050-3058. doi:10.1158/1078-0432.CCR-23-2396. Supporting source: US FDA Multi-disciplinary Review and Evaluation, BLA 761234 (Opdualag), 2022, Table 78 and Figure 21 Note 5 (weight effects on Q and VP)."
  vignette <- "Zhao_2024_nivolumab_relatlimab"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    central = list(analyte = "nivolumab", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "nivolumab", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power scaling on CL0 and VC with reference 75 kg (Table S4). Q shares the CL exponent and VP the VC exponent: FDA BLA 761234 review Figure 21 Note 5, 'The effect of WTB was also added on Q and VP, and their estimates were fixed to be similar to that CL and VC, respectively.'",
      source_name = "WTB"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Power scaling on CL0 with reference 60 years (Table S4 CL_AGE), and defines the two pediatric patient-population levels inside model(): pediatric < 12 years and adolescent 12-17 years (Methods; Supplementary Figure S2). Adults are >= 18 years.",
      source_name = "AGE"
    ),
    CRCL = list(
      description = "Baseline estimated glomerular filtration rate (BSA-normalized)",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Power scaling on CL0 with reference 90 mL/min/1.73 m^2 (Table S4 Note 1). Source column BGFR; stored under the canonical CRCL as in the sibling nivolumab models.",
      source_name = "BGFR"
    ),
    ALB = list(
      description = "Baseline serum albumin",
      units = "g/dL",
      type = "continuous",
      reference_category = NULL,
      notes = "Power scaling on CL0 with reference 4 g/dL (Table S4 CL_BALB).",
      source_name = "BALB"
    ),
    SEXF = list(
      description = "Biological sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Exponential effects on CL0 (CL_FEMALE) and VC (VC_SEX) if female; Supplementary Figure S2 'Female:Male'.",
      source_name = "SEX"
    ),
    ECOG_GE1 = list(
      description = "Baseline ECOG performance status > 0 indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ECOG PS = 0)",
      notes = "Exponential effect on CL0 (CL_PS) and an additive effect on EMAX (EMAX_PS).",
      source_name = "PS"
    ),
    RACE_BLACK = list(
      description = "African American race indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (White / other)",
      notes = "Exponential effect on CL0 (Table S4 CL_RAAA).",
      source_name = "RACE"
    ),
    RACE_ASIAN = list(
      description = "Asian race indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (White / other)",
      notes = "Exponential effect on CL0 (Table S4 CL_RAAS).",
      source_name = "RACE"
    ),
    PRIOR_CHECKPOINT_INHIBITOR = list(
      description = "Prior anti-PD-(L)1 immunotherapy indicator (adult melanoma patients)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (adult first-line melanoma)",
      notes = "The 'Adult Prior IO MEL' level of the patient-population covariate (Table S4 CL_IOMEL and EMAX_IOMEL). The model applies it only to adults with TUMTP_OTHER = 0.",
      source_name = "POP"
    ),
    TUMTP_OTHER = list(
      description = "Other (non-melanoma) solid tumor indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (melanoma)",
      notes = "The 'Adult Other' level of the patient-population covariate: NSCLC (727) and other tumor types (484) in adults (Table S1). On CL0 (CL_OTH) the effect applies to adults only, since children and adolescents carry their own CL effects; on EMAX (EMAX_OTH) pediatric patients of any tumor type are pooled with Adult Other (FDA review Figure 21 Note 7; Supplementary Figure S2 'Other:Adult 1L MEL (N = 1261:936)' = 1,211 adult other + 50 pediatric).",
      source_name = "POP"
    ),
    CONMED_RELATLIMAB = list(
      description = "Relatlimab co-administration indicator (1 = nivolumab given with relatlimab, 0 = nivolumab monotherapy)",
      units = "(binary)",
      type = "binary",
      reference_category = "CL0: 1 (combination); EMAX: 0 (monotherapy)",
      notes = "Two printed contrasts use opposite reference levels: CL_MONO applies to nivolumab monotherapy relative to the FDC reference, so it enters as exp(cov_conmed_relatlimab_cl * (1 - CONMED_RELATLIMAB)); EMAX_COMBO applies to combination therapy relative to the monotherapy EMAX reference (Table S4 Note 1), so it enters as cov_conmed_relatlimab_cl_time_max * CONMED_RELATLIMAB.",
      source_name = "COMBO"
    ),
    FORM_RELATLIMAB_SAV = list(
      description = "Drug-product indicator: 1 = nivolumab and relatlimab given from single-agent vials (sequential or coadministered), 0 = FDC or nivolumab monotherapy",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (FDC)",
      notes = "Exponential effect on CL0 (Table S4 CL_SAV); Supplementary Figure S2 'SAV:FDC (N = 1261:413)'. Set to 0 for nivolumab monotherapy, which carries its own effect through CONMED_RELATLIMAB.",
      source_name = "DP"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 2974L,
    n_studies = 10L,
    n_observations = 17680L,
    age_range = "1 - 92 years (median 62; mean 60.2, SD 14.1); pediatric (< 18 years) n = 50: 26 under 12 years and 24 adolescents",
    age_median = "62 years",
    weight_range = "9.3 - 170 kg (median 75.3; mean 76.9, SD 19.0)",
    weight_median = "75.3 kg",
    sex_female_pct = 38.6,
    race_ethnicity = c(White = 91.7, `Black/African American` = 2.4, Asian = 3.9, Other = 1.7, Missing = 0.3),
    disease_state = "Adult first-line melanoma (n = 936), adult prior anti-PD-1 treated melanoma (n = 777), adult NSCLC and other solid tumors (n = 1,211), and pediatric patients with recurrent or refractory non-hematological solid tumors (n = 50)",
    dose_range = "Nivolumab monotherapy (0.1 - 10 mg/kg and flat doses across seven legacy studies and ADVL1412) and nivolumab with relatlimab as single-agent vials or FDC (80/20 to 480/1,440 mg); intravenous infusions",
    regions = "Global",
    ecog_distribution = "PS 0 53.9%, PS 1 44.6%, PS 2 1.0%, missing 0.4%",
    renal_function = "Baseline eGFR median 88 (range 25.7 - 202) mL/min/1.73 m^2",
    albumin = "Baseline albumin median 4 (range 1.9 - 6) g/dL",
    notes = "Supplementary Table S1 of Zhao 2024. Studies: RELATIVITY-047 (n = 658), RELATIVITY-020 (n = 1,341), MDX1106-01 (CA209001), MDX1106-03 (CA209003), ONO 4538-01 (CA209005), CA209017, ONO 4538-02 (CA209051), CA209057 and CA209063 (n = 915 together), and ADVL1412 (CA209070, pediatric, n = 60 enrolled). Drug product: nivolumab monotherapy 43.7%, SAV coadministration 19.5%, SAV sequential 22.9%, FDC 13.9%."
  )

  ini({
    # Structural parameters (Table S4, full nivolumab model). Reference
    # subject: adult first-line melanoma, receiving the nivolumab/relatlimab
    # FDC, 60-year-old white male, eGFR 90 mL/min/1.73 m^2, albumin 4 g/dL,
    # 75 kg, PS 0. mL/h -> L/day: x 24 / 1000.
    lcl <- log(9.72 * 24 / 1000); label("Baseline clearance CL0_REF at the reference covariates (L/day)") # Table S4: CL0_REF = 9.72 mL/h
    lvc <- log(4.02);             label("Central volume of distribution VC_REF (L)")                       # Table S4: VC_REF = 4.02 L
    lq  <- log(31.4 * 24 / 1000); label("Intercompartmental clearance Q_REF (L/day)")                      # Table S4: Q_REF = 31.4 mL/h
    lvp <- log(2.68);             label("Peripheral volume of distribution VP_REF (L)")                    # Table S4: VP_REF = 2.68 L

    # Body-weight power exponents (reference 75 kg). Q uses cov_wt_cl and VP
    # uses cov_wt_vc (FDA review Figure 21 Note 5).
    cov_wt_cl <- 0.543; label("Power exponent of WT on CL0, also applied to Q (unitless)") # Table S4: CL_WTB = 0.543
    cov_wt_vc <- 0.586; label("Power exponent of WT on VC, also applied to VP (unitless)") # Table S4: VC_WTB = 0.586

    # Time-varying clearance. EMAX_REF is for an adult first-line melanoma
    # patient on nivolumab monotherapy with PS 0 (Table S4 Note 1).
    cl_t50       <- 2.05e3 / 24; label("Time at which the change in CL is 50%% of EMAX (day)")    # Table S4: T50 = 2.05E+03 h
    cl_time_max  <- -0.198;      label("Maximal change in log CL with time, EMAX_REF (unitless)") # Table S4: EMAX_REF = -0.198
    cl_time_hill <- 2.94;        label("Hill / sigmoidicity exponent of time on CL (unitless)")   # Table S4: HILL = 2.94

    # Covariate effects on CL0.
    cov_age_cl                        <- -0.101;   label("Power exponent of AGE on CL0 (unitless)")                                     # Table S4: CL_AGE = -0.101
    cov_crcl_cl                       <-  0.122;   label("Power exponent of eGFR (CRCL) on CL0 (unitless)")                             # Table S4: CL_BGFR = 0.122
    cov_alb_cl                        <- -0.965;   label("Power exponent of ALB on CL0 (unitless)")                                     # Table S4: CL_BALB = -0.965
    cov_sexf_cl                       <- -0.164;   label("Exponential coefficient of female sex on CL0 (unitless)")                     # Table S4: CL_FEMALE = -0.164
    cov_ecog_ge1_cl                   <-  0.135;   label("Exponential coefficient of ECOG PS > 0 on CL0 (unitless)")                    # Table S4: CL_PS = 0.135
    cov_race_black_cl                 <-  0.0360;  label("Exponential coefficient of African American race on CL0 (unitless)")          # Table S4: CL_RAAA = 0.0360
    cov_race_asian_cl                 <- -0.114;   label("Exponential coefficient of Asian race on CL0 (unitless)")                     # Table S4: CL_RAAS = -0.114
    cov_prior_checkpoint_inhibitor_cl <- -0.172;   label("Exponential coefficient of adult prior-IO melanoma on CL0 (unitless)")        # Table S4: CL_IOMEL = -0.172
    cov_tumtp_other_cl                <- -0.00499; label("Exponential coefficient of adult other tumors on CL0 (unitless)")             # Table S4: CL_OTH = -0.00499
    cov_ado_cl                        <- -0.449;   label("Exponential coefficient of adolescent age (12-17 y) on CL0 (unitless)")       # Table S4: CL_ADO = -0.449
    cov_child_cl                      <- -0.966;   label("Exponential coefficient of pediatric age (< 12 y) on CL0 (unitless)")         # Table S4: CL_PED = -0.966
    cov_form_relatlimab_sav_cl        <-  0.0328;  label("Exponential coefficient of single-agent-vial drug product on CL0 (unitless)") # Table S4: CL_SAV = 0.0328
    cov_conmed_relatlimab_cl          <-  0.0499;  label("Exponential coefficient of nivolumab monotherapy (CONMED_RELATLIMAB = 0) on CL0 (unitless)") # Table S4: CL_MONO = 0.0499

    # Covariate effects on VC.
    cov_sexf_vc  <- -0.134; label("Exponential coefficient of female sex on VC (unitless)")                 # Table S4: VC_SEX = -0.134
    cov_ado_vc   <- -0.171; label("Exponential coefficient of adolescent age (12-17 y) on VC (unitless)")   # Table S4: VC_ADO = -0.171
    cov_child_vc <- -0.382; label("Exponential coefficient of pediatric age (< 12 y) on VC (unitless)")     # Table S4: VC_PED = -0.382

    # Additive covariate effects on EMAX.
    cov_ecog_ge1_cl_time_max                   <- -0.0971;  label("Additive effect of ECOG PS > 0 on EMAX (unitless)")                         # Table S4: EMAX_PS = -0.0971
    cov_conmed_relatlimab_cl_time_max          <- -0.00830; label("Additive effect of combination with relatlimab on EMAX (unitless)")         # Table S4: EMAX_COMBO = -0.00830
    cov_prior_checkpoint_inhibitor_cl_time_max <-  0.179;   label("Additive effect of adult prior-IO melanoma on EMAX (unitless)")             # Table S4: EMAX_IOMEL = 0.179
    cov_tumtp_other_cl_time_max                <- -0.0332;  label("Additive effect of adult other tumors or pediatric age on EMAX (unitless)") # Table S4: EMAX_OTH = -0.0332

    # Inter-individual variability (Table S4: variance with SD in parentheses;
    # CL:VC covariance with correlation 0.510). EMAX carries an additive eta.
    etalcl + etalvc ~ c(0.122,
                        0.0465, 0.0683) # Table S4: omega2 CL = 0.122, CL:VC = 0.0465 (corr 0.510), omega2 VC = 0.0683
    etacl_time_max ~ 0.0797              # Table S4: omega2 EMAX = 0.0797 (SD 0.282); additive on EMAX

    # Proportional residual error as an SD (FDA review Table 78: PERR is a
    # THETA with the residual variance fixed to 1).
    propSd <- 0.200; label("Proportional residual error (fraction)") # Table S4: Proportional Error = 0.200
  })
  model({
    # Patient-population levels: pediatric < 12 y, adolescent 12-17 y, and
    # adults (>= 18 y) split into first-line melanoma (reference), prior-IO
    # melanoma and other tumors.
    child <- 1 - (AGE >= 12)
    ado   <- (AGE >= 12) * (1 - (AGE >= 18))
    adult <- (AGE >= 18)
    adult_other  <- adult * TUMTP_OTHER
    prior_io_mel <- adult * PRIOR_CHECKPOINT_INHIBITOR * (1 - TUMTP_OTHER)
    mono <- 1 - CONMED_RELATLIMAB

    cl_base <- exp(lcl + etalcl) *
      (WT / 75)^cov_wt_cl *
      (AGE / 60)^cov_age_cl *
      (CRCL / 90)^cov_crcl_cl *
      (ALB / 4)^cov_alb_cl *
      exp(cov_sexf_cl * SEXF +
        cov_ecog_ge1_cl * ECOG_GE1 +
        cov_race_black_cl * RACE_BLACK +
        cov_race_asian_cl * RACE_ASIAN +
        cov_prior_checkpoint_inhibitor_cl * prior_io_mel +
        cov_tumtp_other_cl * adult_other +
        cov_ado_cl * ado +
        cov_child_cl * child +
        cov_form_relatlimab_sav_cl * FORM_RELATLIMAB_SAV +
        cov_conmed_relatlimab_cl * mono)

    vc <- exp(lvc + etalvc) *
      (WT / 75)^cov_wt_vc *
      exp(cov_sexf_vc * SEXF + cov_ado_vc * ado + cov_child_vc * child)
    q  <- exp(lq) * (WT / 75)^cov_wt_cl
    vp <- exp(lvp) * (WT / 75)^cov_wt_vc

    # Time-varying clearance; t is time since the first dose. Pediatric
    # patients share the Adult Other EMAX level.
    cl_time_max_i <- cl_time_max +
      cov_ecog_ge1_cl_time_max * ECOG_GE1 +
      cov_conmed_relatlimab_cl_time_max * CONMED_RELATLIMAB +
      cov_prior_checkpoint_inhibitor_cl_time_max * prior_io_mel +
      cov_tumtp_other_cl_time_max * (adult_other + child + ado) +
      etacl_time_max
    cl <- cl_base * exp(cl_time_max_i * t^cl_time_hill / (cl_t50^cl_time_hill + t^cl_time_hill))

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central)     <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # Dose in mg and volumes in L -> central / vc is mg/L = ug/mL.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
