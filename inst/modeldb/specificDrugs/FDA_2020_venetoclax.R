FDA_2020_venetoclax <- function() {
  description <- paste(
    "Two-compartment population PK model with first-order absorption and",
    "first-order elimination for oral venetoclax in adult patients with acute",
    "myeloid leukemia (AML), fitted by the sponsor (AbbVie) across 771",
    "patients from five AML studies (M14-212, M14-358, M14-387, VIALE-A /",
    "M15-656, and VIALE-C / M16-043) and reviewed in the FDA",
    "Multi-disciplinary Review for sNDA 208573 S-20/S-21 (2020). Built from",
    "the legacy CLL/SLL/NHL/healthy-volunteer venetoclax model as prior,",
    "with all parameters re-estimated except F1 and the OATP inhibitor",
    "effect on CL/F, and two new AML covariates added: Asian race on",
    "relative bioavailability (x1.67) and concomitant azacitidine on",
    "apparent central volume V2/F (x1.24). Apparent clearance is lowered by",
    "moderate (x0.814) and strong (x0.175) CYP3A inhibitors and by OATP",
    "inhibitors (x0.853, fixed); V2/F is lower in females (x0.721) and",
    "higher in patients vs healthy volunteers (x1.93). Relative",
    "bioavailability follows a power function of dose (reference 400 mg,",
    "exponent -0.217) and is x1.25 when taken fed with unspecified fat",
    "content vs the low-fat-meal reference. Log-normal IIV on CL/F, V2/F",
    "and F1; combined proportional and additive residual error."
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation",
    "and Research (CDER). NDA/BLA Multi-disciplinary Review and Evaluation,",
    "Supplemental NDA 208573 S-20 and S-21 (VENCLEXTA, venetoclax),",
    "Approval Date October 16, 2020. Section 6 (pp. 37-50) and Section",
    "18.4.1 Table 55 (p. 228; Sponsor Population PK and Exposure-Response",
    "Analyses Report, Table 7).",
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/2020/208573Orig1s020,%20s021.pdf",
    sep = " "
  )
  vignette <- "FDA_2020_venetoclax"
  units <- list(
    time = "day",
    dosing = "mg",
    concentration = "ug/mL"
  )

  covariateData <- list(
    DOSE = list(
      description = "Administered venetoclax dose (mg) of the current dose record.",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Use case (a) of the DOSE register entry: drives the dose",
        "nonlinearity on relative bioavailability, F1 x (DOSE / 400)^-0.217",
        "(Table 55 'Dose nonlinearity (exponential)' = -0.217, footnote f:",
        "'Reference 400 mg'; power form inherited from the legacy venetoclax",
        "model). Supply DOSE on both dose and observation records. AML",
        "analysis doses ranged from a 10 mg ramp-up dose to 1200 mg QD",
        "(designated cohort doses: 400 mg 54.5%, 600 mg 29.1%, 800 mg 15.1%,",
        "1200 mg 1.4%; Table 54)."
      ),
      source_name = "Dose"
    ),
    FED_LOWFAT = list(
      description = "Low-fat-meal indicator for the dose record: 1 = dosed after a low-fat meal (reference), 0 = dosed under fed conditions without specification of fat content.",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (low-fat meal; Table 55 footnote e: 'Reference low-fat meal', F1 factor 1)",
      notes = paste(
        "Table 55 prints F1 = 1 (fixed, footnote e 'Reference low-fat meal')",
        "and theta_F1,fed = 1.25 (footnote g 'Relative bioavailability under",
        "fed conditions without specification of fat-content'). Applied as",
        "cov_fed_fdepot^(1 - FED_LOWFAT). Fasting, moderate-fat and high-fat",
        "factors are not reported in this FDA review, so this model applies",
        "to fed administration (standard clinical dosing: taken with a meal).",
        "Set FED_LOWFAT = 0 for typical AML trial dosing where meal fat",
        "content was not specified (gives F1 = 1.25 before dose and race",
        "adjustments)."
      ),
      source_name = "fed"
    ),
    RACE_ASIAN = list(
      description = "Asian race indicator: 1 = Asian, 0 = non-Asian.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-Asian)",
      notes = paste(
        "New covariate added in the AML population PK analysis (Section",
        "18.4.1, p. 227 and Table 55): theta_F1,Asian = 1.67 (95% CI",
        "1.51-1.83), i.e., 67% higher relative bioavailability in Asian",
        "patients (n = 123, 16.0%; mostly enrolled in Asian countries: China",
        "5.6%, Japan 5.5%, South Korea 2.1%, Taiwan 0.91%) vs non-Asian",
        "patients (n = 636, 82.5%; 12 missing, 1.6%; Table 54)."
      ),
      source_name = "Asian"
    ),
    CONMED_CYP3A4_INH_MOD = list(
      description = "Moderate CYP3A inhibitor coadministered (without a strong CYP3A inhibitor): 1 = yes, 0 = no.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no moderate or strong CYP3A inhibitor; weak/mild CYP3A inhibitors carry no effect)",
      notes = paste(
        "Table 55 'theta CL/F,moderateCYP3Ainhibitor' = 0.814 (95% CI",
        "0.776-0.852), reducing CL/F by ~19%. Mutually exclusive with",
        "CONMED_CYP3A4_INH_STRONG. In Table 54, 228 of 771 AML patients",
        "(29.6%) had a moderate CYP3A inhibitor as their maximum CYP3A",
        "inhibitor."
      ),
      source_name = "moderateCYP3Ainhibitor"
    ),
    CONMED_CYP3A4_INH_STRONG = list(
      description = "Strong CYP3A inhibitor coadministered: 1 = yes, 0 = no.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no strong CYP3A inhibitor)",
      notes = paste(
        "Table 55 'theta CL/F,strongCYP3Ainhibitor' = 0.175 (95% CI",
        "0.163-0.187), reducing CL/F by ~82.5% (review prose p. 230 quotes",
        "81% reduction across post-hoc estimates). Mutually exclusive with",
        "CONMED_CYP3A4_INH_MOD. In Table 54, 110 of 771 AML patients (14.3%)",
        "received a strong CYP3A inhibitor (9.1% posaconazole, 5.2%",
        "non-posaconazole; Figure 14 shows comparable effects for both)."
      ),
      source_name = "strongCYP3Ainhibitor"
    ),
    CONMED_OATP1B_INH = list(
      description = "OATP inhibitor coadministered: 1 = yes, 0 = no.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no OATP inhibitor)",
      notes = paste(
        "Table 55 'theta CL/F,OATPinhibitor' = 0.853 (fixed), retained from",
        "the legacy venetoclax population PK model (where it represents",
        "OATP1B3 inhibition)."
      ),
      source_name = "OATPinhibitor"
    ),
    SEXF = list(
      description = "Sex: 1 = female, 0 = male.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male; Table 55 footnote c: 'Reference Male')",
      notes = paste(
        "Table 55 'theta V2/F,Sex' = 0.721 (95% CI 0.664-0.778): apparent",
        "central volume is 27.9% lower in female than male patients. 320 of",
        "771 AML patients (41.5%) were female (Table 54)."
      ),
      source_name = "Sex"
    ),
    DIS_HEALTHY = list(
      description = "Healthy-volunteer indicator: 1 = healthy volunteer (reference in the prior), 0 = patient.",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (healthy volunteer; Table 55 footnote d: 'Reference healthy volunteers (in the prior)')",
      notes = paste(
        "Table 55 'theta V2/F,patient' = 1.93 (95% CI 1.54-2.32): apparent",
        "central volume is 1.93-fold higher in patients than in healthy",
        "volunteers, applied as cov_dis_patient_vc^(1 - DIS_HEALTHY). Set",
        "DIS_HEALTHY = 0 for all AML patients."
      ),
      source_name = "patient"
    ),
    CONMED_AZACITIDINE = list(
      description = "Concomitant azacitidine coadministration indicator: 1 = receiving venetoclax + azacitidine, 0 = no azacitidine.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no azacitidine: decitabine, low-dose cytarabine, or monotherapy)",
      notes = paste(
        "New covariate added in the AML population PK analysis (Section",
        "18.4.1, p. 227 and Table 55): theta_V2/F,AZA = 1.24 (95% CI",
        "1.14-1.34), increasing apparent central volume V2/F by 24% without",
        "changing total exposure (AUCss). Tabulated as a per-subject",
        "treatment-arm indicator in Table 54 (419/771 [54.4%] Yes: 127 in",
        "M14-358 and 292 in M15-656/VIALE-A; 352/771 [45.7%] No)."
      ),
      source_name = "AZA"
    )
  )

  # Evaluated in the AML covariate analysis (Table 54 and Section 18.4.1,
  # p. 230) and not retained in the final model. Documentation only; none
  # of these covariates is referenced in model().
  covariatesDataExcluded <- list(
    AGE = list(
      description = "Baseline age.",
      units = "years",
      type = "continuous",
      notes = "Evaluated; no effect on venetoclax total exposure (Section 18.4.1, p. 230). Median 75.0 years (range 19-93; Table 54)."
    ),
    WT = list(
      description = "Baseline body weight.",
      units = "kg",
      type = "continuous",
      notes = "Evaluated; not identified as a significant covariate on CL/F or exposure (Section 6.2.1 p. 43; Section 18.4.1 p. 230). Median 74.5 kg (range 32.6-168; Table 54)."
    ),
    CRCL = list(
      description = "Baseline Cockcroft-Gault creatinine clearance.",
      units = "mL/min",
      type = "continuous",
      notes = "Evaluated across normal (29.1%), mild (41.6%), moderate (28.4%), and severe renal impairment (0.8%, n = 6); no significant effect on venetoclax PK (Section 6.2.1, Section 18.4.1 p. 230). Median 74.0 mL/min (range 17.0-230; Table 54)."
    ),
    HEPIMP = list(
      description = "Baseline hepatic impairment per NCI-ODWG criteria.",
      units = "(binary)",
      type = "binary",
      notes = "Evaluated across normal (75.6%), mild (19.3%), moderate (4.2%), and severe hepatic impairment (0.3%, n = 2); mild to moderate hepatic impairment had no effect on exposure (Section 18.4.1 p. 230; Table 54)."
    ),
    ALB = list(
      description = "Baseline serum albumin.",
      units = "g/L",
      type = "continuous",
      notes = "Summarized in Table 54 (labeled 'Albumin (g/dL)' with median 33.8, range 18.0-346 -- numerical values are on the g/L scale); not retained in the final model."
    ),
    ALT = list(
      description = "Baseline alanine aminotransferase.",
      units = "U/L",
      type = "continuous",
      notes = "Summarized in Table 54 (median 17.0, range 1.00-179 U/L); not retained in the final model."
    ),
    AST = list(
      description = "Baseline aspartate aminotransferase.",
      units = "U/L",
      type = "continuous",
      notes = "Summarized in Table 54 (median 19.0, range 4.00-177 U/L); not retained in the final model."
    ),
    TBILI = list(
      description = "Baseline total bilirubin.",
      units = "mg/dL",
      type = "continuous",
      notes = "Summarized in Table 54 (median 0.63, range 0.05-4.50 mg/dL); not retained in the final model."
    ),
    CONMED_CYP3A4_INH_WEAK = list(
      description = "Concomitant mild/weak CYP3A inhibitor indicator.",
      units = "(binary)",
      type = "binary",
      notes = "Evaluated (418/771, 54.2% had mild CYP3A inhibitor as maximum CYP3A inhibitor in Table 54); no effect on CL/F or exposure (Section 18.4.1 p. 230; Figure 13)."
    ),
    CONMED_PGP_INH = list(
      description = "Concomitant P-glycoprotein inhibitor indicator.",
      units = "(binary)",
      type = "binary",
      notes = "Evaluated (66/771, 8.6% in Table 54); no effect on venetoclax exposure (Section 18.4.1 p. 230)."
    ),
    CONMED_DECITABINE = list(
      description = "Concomitant decitabine indicator.",
      units = "(binary)",
      type = "binary",
      notes = "Evaluated (85/771, 11.0% in Table 54); no effect on venetoclax PK (Section 18.4.1 p. 230). Low-dose cytarabine (232/771, 30.1%) was also evaluated and had no effect."
    )
  )

  compartmentData <- list(
    depot = list(analyte = "venetoclax", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "venetoclax", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "venetoclax", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 771L,
    n_studies = 5L,
    n_observations = "4575 plasma venetoclax concentrations across 5 AML trials (M14-212 n = 32, M14-358 n = 212, M14-387 n = 92, M15-656/VIALE-A n = 293, M16-043/VIALE-C n = 142)",
    age_range = "19-93 years (median 75.0, mean 74.6, SD 7.15; 53.1% >= 75 years)",
    weight_range = "32.6-168 kg (median 74.5, mean 75.7, SD 17.6)",
    sex_female_pct = 41.5,
    race_ethnicity = c(
      White = 78.9,
      Asian = 16.0,
      Black = 2.7,
      `Native Hawaiian or Pacific Islander` = 0.4,
      `American Indian or Alaska Native` = 0.3,
      Multiple = 0.3,
      Missing = 1.6
    ),
    disease_state = "Adults with acute myeloid leukemia (newly diagnosed AML ineligible for intensive chemotherapy in M14-358, M14-387, VIALE-A, VIALE-C; relapsed/refractory or unfit AML in M14-212)",
    dose_range = "Oral venetoclax 10 mg ramp-up up to 1200 mg QD (designated cohort doses: 400 mg 54.5%, 600 mg 29.1%, 800 mg 15.1%, 1200 mg 1.4%) taken with a meal",
    renal_function = "Cockcroft-Gault CrCl median 74.0 mL/min (range 17.0-230): normal 29.1% (n = 224), mild impairment 41.6% (n = 321), moderate 28.4% (n = 219), severe 0.8% (n = 6), missing 0.1% (n = 1)",
    hepatic_function = "NCI-ODWG criteria: normal 75.6% (n = 583), mild impairment 19.3% (n = 149), moderate 4.2% (n = 32), severe 0.3% (n = 2), missing 0.7% (n = 5)",
    co_medication = "Azacitidine 54.4% (419), decitabine 11.0% (85), low-dose cytarabine 30.1% (232); maximum CYP3A inhibitor: none 2.0% (15), mild 54.2% (418), moderate 29.6% (228), strong 14.3% (110: 9.1% posaconazole, 5.2% non-posaconazole); P-gp inhibitor 8.6% (66)",
    regions = "Global multicenter: Japan 5.5% (42), China 5.6% (43), Rest of World 89.0% (686); Asian patients from Asian countries (China, Japan, South Korea, Taiwan) n = 105 (or 108 in Figure 4), US/Canada/Australia n = 15",
    notes = paste(
      "Baseline demographics from FDA Multi-disciplinary Review Section",
      "18.4.1 Table 54 (pp. 224-227; Applicant Population PK and",
      "Exposure-Response Analyses Report Table 5). Fitted by the sponsor",
      "(AbbVie) using the legacy CLL/SLL/NHL/healthy-volunteer venetoclax",
      "model as prior."
    )
  )

  ini({
    # Structural PK parameters (FDA Review Section 18.4.1, Table 55, p. 228,
    # 'Estimate' column; Applicant Report Table 7). Time in day, dose in mg,
    # concentration in ug/mL (= mg/L).
    lcl <- log(452); label("Apparent oral clearance CL/F (L/day)") # Table 55 'CL/F (L/day)' = 452 (RSE 3.10%, 95% CI 425-479)
    lvc <- log(110); label("Apparent central volume of distribution V2/F in healthy male reference (L)") # Table 55 'V2/F (L)' = 110 (RSE 12.2%, 95% CI 83.7-136)
    lq <- log(93.1); label("Apparent intercompartmental clearance Q/F (L/day)") # Table 55 'Q/F (L/day)' = 93.1 (RSE 5.16%, 95% CI 83.7-103)
    lvp <- log(115); label("Apparent peripheral volume of distribution V3/F (L)") # Table 55 'V3/F (L)' = 115 (RSE 3.85%, 95% CI 106-124)
    lka <- log(3.66); label("First-order absorption rate constant Ka (1/day)") # Table 55 'Ka (1/day)' = 3.66 (RSE 3.25%, 95% CI 3.43-3.89)
    lfdepot <- fixed(log(1)); label("Relative bioavailability F1 at low-fat meal and 400 mg reference (unitless)") # Table 55 'F1' = 1 (fixed), footnote e 'Reference low-fat meal'

    # Covariate effects on CL/F (multiplicative factors)
    cov_conmed_cyp3a4_inh_mod_cl <- 0.814; label("Multiplicative factor on CL/F with moderate CYP3A inhibitor (unitless)") # Table 55 'theta CL/F,moderateCYP3Ainhibitor' = 0.814 (RSE 2.38%, 95% CI 0.776-0.852)
    cov_conmed_cyp3a4_inh_strong_cl <- 0.175; label("Multiplicative factor on CL/F with strong CYP3A inhibitor (unitless)") # Table 55 'theta CL/F,strongCYP3Ainhibitor' = 0.175 (RSE 3.59%, 95% CI 0.163-0.187)
    cov_conmed_oatp1b_inh_cl <- fixed(0.853); label("Multiplicative factor on CL/F with OATP inhibitor from legacy model (unitless)") # Table 55 'theta CL/F,OATPinhibitor' = 0.853 (fixed)

    # Covariate effects on V2/F (multiplicative factors)
    cov_sexf_vc <- 0.721; label("Multiplicative factor on V2/F for females vs males (unitless)") # Table 55 'theta V2/F,Sex' = 0.721 (RSE 4.06%, 95% CI 0.664-0.778), footnote c 'Reference Male'
    cov_dis_patient_vc <- 1.93; label("Multiplicative factor on V2/F for patients vs healthy volunteers (unitless)") # Table 55 'theta V2/F,patient' = 1.93 (RSE 10.3%, 95% CI 1.54-2.32), footnote d 'Reference healthy volunteers (in the prior)'
    cov_conmed_azacitidine_vc <- 1.24; label("Multiplicative factor on V2/F with concomitant azacitidine (unitless)") # Table 55 'theta V2/F,AZA' = 1.24 (RSE 4.21%, 95% CI 1.14-1.34)

    # Covariate effects on relative bioavailability F1
    cov_dose_fdepot <- -0.217; label("Power exponent of (DOSE / 400 mg) on F1 (unitless)") # Table 55 'Dose nonlinearity (exponential)' = -0.217 (RSE 1.86%, 95% CI -0.225 to -0.209), footnote f 'Reference 400 mg'
    cov_race_asian_fdepot <- 1.67; label("Multiplicative factor on F1 for Asian vs non-Asian patients (unitless)") # Table 55 'theta F1,Asian' = 1.67 (RSE 4.95%, 95% CI 1.51-1.83)
    cov_fed_fdepot <- 1.25; label("Multiplicative factor on F1 when fed with unspecified fat content vs low-fat meal (unitless)") # Table 55 'theta F1,fed' = 1.25 (RSE 3.35%, 95% CI 1.17-1.33), footnote g

    # Inter-individual variability (Table 55 reports omega^2 variances; no covariances printed)
    etalcl ~ 0.179 # Table 55 IIV 'CL/F (L/day)' omega^2 = 0.179 (44.3% CV, RSE 6.54%, 95% CI 0.156-0.202)
    etalvc ~ 0.234 # Table 55 IIV 'V2/F (L)' omega^2 = 0.234 (51.3% CV, RSE 5.26%, 95% CI 0.210-0.258)
    etalfdepot ~ 0.0986 # Table 55 IIV 'F1' omega^2 = 0.0986 (32.2% CV, RSE 9.42%, 95% CI 0.0804-0.117)

    # Residual variability (Table 55 prints variances sigma^2; SD = sqrt(variance))
    propSd <- sqrt(0.220); label("Proportional residual SD (fraction)") # Table 55 'sigma1^2 (Proportional)' = 0.220 (RSE 1.34%, 95% CI 0.214-0.226)
    addSd <- sqrt(3.06e-7); label("Additive residual SD (ug/mL)") # Table 55 'sigma2^2 (Additive)' = 3.06 x 10^-7 (RSE 38.9%, 95% CI 7.28 x 10^-8 to 5.39 x 10^-7)
  })

  model({
    # Individual PK parameters
    cl <- exp(lcl + etalcl) *
      cov_conmed_cyp3a4_inh_mod_cl^CONMED_CYP3A4_INH_MOD *
      cov_conmed_cyp3a4_inh_strong_cl^CONMED_CYP3A4_INH_STRONG *
      cov_conmed_oatp1b_inh_cl^CONMED_OATP1B_INH
    vc <- exp(lvc + etalvc) *
      cov_sexf_vc^SEXF *
      cov_dis_patient_vc^(1 - DIS_HEALTHY) *
      cov_conmed_azacitidine_vc^CONMED_AZACITIDINE
    q <- exp(lq)
    vp <- exp(lvp)
    ka <- exp(lka)

    # Relative bioavailability: reference is low-fat meal (FED_LOWFAT = 1) at
    # 400 mg in a non-Asian patient. Fed with unspecified fat content
    # (FED_LOWFAT = 0) multiplies F1 by 1.25.
    fdepot <- exp(lfdepot + etalfdepot) *
      cov_fed_fdepot^(1 - FED_LOWFAT) *
      cov_race_asian_fdepot^RACE_ASIAN *
      (DOSE / 400)^cov_dose_fdepot

    # Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Two-compartment ODE system with first-order absorption
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    f(depot) <- fdepot

    # Observation (dose in mg / volume in L = mg/L = ug/mL) and residual error
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
