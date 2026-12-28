Khosravan_2021_sunitinib_su12662 <- function() {
  description <- "Two-compartment population PK model with first-order input and lag time for the active sunitinib metabolite SU012662 (N-desethyl sunitinib), fitted separately from the parent to SU012662 plasma concentrations after oral sunitinib in adults with gastrointestinal stromal tumour (GIST) and adults and children with solid tumours. An assumed 21% conversion of the sunitinib dose to SU012662 enters as a fixed fraction of the dose; BSA, female sex and non-GIST tumour type are covariates on apparent clearance and BSA and tumour type on apparent central volume (Khosravan 2021)."
  reference <- paste(
    "Khosravan R, DuBois SG, Janeway K, Wang E.",
    "Extrapolation of pharmacokinetics and pharmacodynamics of sunitinib in",
    "children with gastrointestinal stromal tumors.",
    "Cancer Chemother Pharmacol. 2021;87(5):621-634.",
    "doi:10.1007/s00280-020-04221-x.",
    "The parent sunitinib model is modellib('Khosravan_2021_sunitinib').",
    sep = " "
  )
  vignette <- "Khosravan_2021_sunitinib"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Paper indicator SEX_F. CL/F x (1 - 0.225 x SEX_F) (Eq. 4).",
      source_name = "SEX_F"
    ),
    TUMTP_GIST = list(
      description = "Gastrointestinal stromal tumour (GIST) tumour-type indicator (1 = GIST, 0 = other solid tumour)",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (GIST) is the paper's reference level",
      notes = "The paper's indicator is TUM_Solid = 1 for the non-GIST solid-tumour cohorts (four adult phase I studies and the paediatric ADVL0612 study) and 0 for GIST. The model carries the paper's coefficient literally on (1 - TUMTP_GIST). CL/F x (1 - 0.279 x TUM_Solid) (Eq. 4) and Vc/F x (1 - 0.278 x TUM_Solid) (Eq. 5).",
      source_name = "TUM_Solid"
    ),
    BSA = list(
      description = "Baseline body surface area",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Paper covariate BBSA; reference 1.81 m^2. Power effects (BBSA/1.81)^1.12 on CL/F (Eq. 4) and (BBSA/1.81)^2.01 on Vc/F (Eq. 5).",
      source_name = "BBSA"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age at baseline",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on SU012662 CL/F, Vc/F and ka; not retained (the age effect is on sunitinib CL/F only).",
      source_name = "AGE"
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "sunitinib (fraction converted to SU012662)",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central_su12662 = list(analyte = "SU012662", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1_su12662 = list(analyte = "SU012662", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 506L,
    n_studies = 9L,
    age_range = "3-84 years (mean 53, median 55)",
    weight_range = "14.8-150 kg (mean 71.8)",
    bsa_range = "0.66-2.58 m^2 (mean 1.8)",
    sex_female_pct = 39.1,
    race_ethnicity = c(White = 77.9, Black = 4.9, Asian = 11.3, Hispanic = 4.5, Unknown = 1.4),
    disease_state = "Adults with advanced gastrointestinal stromal tumour (GIST; 372 patients, 73.5%; 4 studies) and adults and children with refractory solid tumours (134 patients; 4 adult phase I studies and the paediatric ADVL0612 study).",
    dose_range = "Sunitinib 12.5-150 mg orally once daily (or every other day in two phase I studies), mostly 50 mg (75.3%); children 15 or 20 mg/m^2. Schedules 4/2 (74.9%), 2/1 (11.1%), 2/2 (8.9%) and continuous daily dosing (5.1%).",
    regions = "Multinational (pooled Pfizer phase I-III programme and the Children's Oncology Group study ADVL0612).",
    ecog_ps = "0: 44.2%, 1: 52.1%, 2: 1.2%, unknown: 2.4% (Online Resource 3)",
    notes = "Baseline demographics from Khosravan 2021 Table 1 (continuous, n = 506) and Online Resource 3 (categorical). Table 1's median/range column is garbled for weight, height, creatinine clearance and diastolic BP (e.g. a median weight of 38.8 kg against a mean of 71.8 kg), so only the means and the age, BSA and laboratory ranges are used. 35 of the 506 patients were children (ADVL0612)."
  )

  ini({
    # Assumed conversion of sunitinib to SU012662. The paper's Online Resource 2
    # ('Prior Knowledge/Modeling Experience') states that both earlier sunitinib
    # population PK analyses 'assumed' a conversion of 21% of the total parent
    # to metabolite; the SU012662 CL/F estimated here (22.1 L/h) is on the same
    # scale as those analyses (20.5 and 29.6 L/h), and the Table 4 adult
    # sunitinib:SU012662 average-concentration ratio is reproduced with 21%
    # (see the vignette).
    lfdepot <- fixed(log(0.21)); label("Assumed fraction of the sunitinib dose converted to SU012662 (unitless)") # Online Resource 2: 'a conversion of 21% of the total parent to metabolite was assumed'

    # Structural parameters (Khosravan 2021 Table 2, SU012662 final model; typical
    # GIST patient with BSA 1.81 m^2, male)
    lka <- log(0.348); label("Apparent first-order input rate constant ka for SU012662 (1/h)") # Table 2 SU012662 'ka' = 0.348 (0.293-0.403)
    ltlag <- log(0.519); label("Input lag time tlag (h)") # Table 2 SU012662 'tlag' = 0.519 (0.502-0.536)
    lcl_su12662 <- log(22.1); label("Apparent SU012662 clearance CL/F, typical value (L/h)") # Table 2 SU012662 'CL/F' = 22.1 (20.7-23.5); Eq. 4
    lvc_su12662 <- log(3170); label("Apparent SU012662 central volume Vc/F, typical value (L)") # Table 2 SU012662 'Vc/F' = 3170 (2968-3372); Eq. 5
    lvp_su12662 <- log(490); label("Apparent SU012662 peripheral volume Vp/F (L)") # Table 2 SU012662 'Vp/F' = 490 (78.4-902)
    lq_su12662 <- log(0.559); label("Apparent SU012662 intercompartmental clearance Q/F (L/h)") # Table 2 SU012662 'Q/F' = 0.559 (0.365-0.753)

    # Covariate effects (Eqs. 4-5)
    cov_bsa_cl_su12662 <- 1.12; label("Power exponent of BSA/1.81 on SU012662 CL/F (unitless)") # Eq. 4: (BBSA/1.81)^1.12
    cov_sexf_cl_su12662 <- -0.225; label("Fractional change in SU012662 CL/F for females (unitless)") # Eq. 4: (1 - 0.225 x SEX_F)
    cov_tum_solid_cl_su12662 <- -0.279; label("Fractional change in SU012662 CL/F for non-GIST solid tumours (unitless)") # Eq. 4: (1 - 0.279 x TUM_Solid)
    cov_bsa_vc_su12662 <- 2.01; label("Power exponent of BSA/1.81 on SU012662 Vc/F (unitless)") # Eq. 5: (BBSA/1.81)^2.01
    cov_tum_solid_vc_su12662 <- -0.278; label("Fractional change in SU012662 Vc/F for non-GIST solid tumours (unitless)") # Eq. 5: (1 - 0.278 x TUM_Solid)

    # IIV: Table 2 reports intersubject variability as CV%; omega^2 = log(1 + CV^2)
    etalcl_su12662 ~ 0.20345 # Table 2 SU012662 intersubject variability 'CL/F' = 47.5%
    etalvc_su12662 ~ 0.21125 # Table 2 SU012662 intersubject variability 'Vc/F' = 48.5%
    etalka ~ 0.97017 # Table 2 SU012662 intersubject variability 'ka' = 128%

    # Residual error
    propSd_su12662 <- 0.31; label("Proportional residual error on SU012662 (fraction)") # Table 2 SU012662 'sigma (theta7), %' = 31.0% (29.4-32.6)
  })

  model({
    # Paper indicator TUM_Solid = 1 - TUMTP_GIST.
    ka <- exp(lka + etalka)
    tlag <- exp(ltlag)
    fdepot <- exp(lfdepot)
    cl_su12662 <- exp(lcl_su12662 + etalcl_su12662) * (BSA / 1.81)^cov_bsa_cl_su12662 *
      (1 + cov_sexf_cl_su12662 * SEXF) *
      (1 + cov_tum_solid_cl_su12662 * (1 - TUMTP_GIST))
    vc_su12662 <- exp(lvc_su12662 + etalvc_su12662) * (BSA / 1.81)^cov_bsa_vc_su12662 *
      (1 + cov_tum_solid_vc_su12662 * (1 - TUMTP_GIST))
    vp_su12662 <- exp(lvp_su12662)
    q_su12662 <- exp(lq_su12662)

    kel_su12662 <- cl_su12662 / vc_su12662
    k12_su12662 <- q_su12662 / vc_su12662
    k21_su12662 <- q_su12662 / vp_su12662

    d/dt(depot) <- -ka * depot
    d/dt(central_su12662) <- ka * depot - kel_su12662 * central_su12662 -
      k12_su12662 * central_su12662 + k21_su12662 * peripheral1_su12662
    d/dt(peripheral1_su12662) <- k12_su12662 * central_su12662 - k21_su12662 * peripheral1_su12662

    f(depot) <- fdepot
    alag(depot) <- tlag

    # mg / L * 1000 = ng/mL
    Cc_su12662 <- central_su12662 / vc_su12662 * 1000
    Cc_su12662 ~ prop(propSd_su12662)
  })
}
