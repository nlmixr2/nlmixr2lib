Zheng_2027_golcadomide <- function() {
  description <- paste(
    "Population PK and PK/PD model of oral golcadomide (CC-99282), a",
    "cereblon E3 ligase modulator (CELMoD), and its degradation of the",
    "transcription factor Ikaros in peripheral T cells, in adults with",
    "relapsed/refractory non-Hodgkin lymphoma (golcadomide alone or with",
    "rituximab, study NHL-001) or previously untreated aggressive B-cell",
    "lymphoma (golcadomide with R-CHOP, study DLBCL-001) (Zheng 2027,",
    "n = 176 PK). Two-compartment PK with first-order absorption and linear",
    "apparent clearance; CL/F rises with baseline haematocrit and is lower in",
    "NHL-001, Q/F and V2/F rise with body surface area, and V2/F is lower in",
    "NHL-001. Ikaros (percent of baseline) follows an indirect-response",
    "model in which golcadomide stimulates the first-order degradation",
    "through an Emax function of plasma concentration, with Ikaros(0) = 100%.",
    "The PK/PD model was fitted sequentially on the individual PK estimates."
  )
  reference <- paste(
    "Zheng X, Yu Z, Kaplan M, Gkasiamis A, Sudhindra A, Zhu L, Lamba M,",
    "Wu F. Model-informed optimal dose selection of golcadomide in",
    "combination with R-CHOP in patients with previously untreated",
    "aggressive B-cell lymphoma. Br J Clin Pharmacol. 2027;93(1):101-113.",
    "doi:10.1002/bcp.70728. PMID 42648738. PMC13897444.",
    "PK parameters from Table 2, PK/PD parameters from Table 4, Ikaros",
    "equation from the Methods (PK/PD analysis); covariate model form and",
    "reference values from Supplementary Figure S3."
  )
  vignette <- "Zheng_2027_golcadomide"
  paper_specific_compartments <- c("ikaros")
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ng/mL"
  )

  covariateData <- list(
    HCT = list(
      description = "Baseline haematocrit",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Baseline value, percent (volume fraction times 100). Power effect on",
        "CL/F, (HCT / 36.5)^1.43. The reference 36.5% is the Table 1 median;",
        "Supplementary Figure S3 plots effects of 69.9% and 135% at the 5th",
        "and 95th percentiles 28.4% and 45%, which the exponent 1.43",
        "reproduces only about a reference of 36.5% (not the 35.9% the",
        "figure caption names). Observed range 26-49% (Table 1)."
      ),
      source_name = "HCT"
    ),
    BSA = list(
      description = "Baseline body surface area",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effects on Q/F (exponent 2.55) and V2/F (exponent 1.92),",
        "referenced to 1.85 m^2, the Table 1 median; Supplementary Figure S3",
        "effects at the 5th / 95th percentiles 1.5 / 2.37 m^2 (Q 58.6% /",
        "188%, V2 66.9% / 161%) back-solve to a reference of 1.85 m^2 for",
        "both. The BSA formula is not stated. Observed range 1.29-2.79 m^2."
      ),
      source_name = "BSA"
    ),
    STUDY_NHL001 = list(
      description = "Indicator that the patient was enrolled in study CC-99282-NHL-001 (NCT03930953)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 = study CC-220-DLBCL-001 (NCT04884035; golcadomide with R-CHOP, previously untreated aggressive B-cell lymphoma)",
      notes = paste(
        "1 = NHL-001 (first-in-human study in relapsed/refractory NHL;",
        "golcadomide monotherapy 0.2-0.8 mg or 0.2-0.4 mg with or without",
        "rituximab). The Table 2 effects are labelled 'Study NHL-001', so",
        "DLBCL-001 is the reference category; Supplementary Figure S3 plots",
        "DLBCL-001 at 100% and NHL-001 at 73.7% (CL) and 70.6% (V2)."
      ),
      source_name = "STUDYID"
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "golcadomide",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "golcadomide",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "golcadomide",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    ikaros = list(
      analyte = "Ikaros (IKZF1) protein in CD3+ T cells, percent of the pre-dose baseline",
      units = "%",
      specimen = "whole blood",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 176L,
    n_studies = 2L,
    age_range = "23-89 years",
    age_median = "62 years",
    weight_range = "37-162.2 kg",
    weight_median = "73.5 kg",
    bsa_range = "1.29-2.79 m^2 (median 1.85)",
    sex_female_pct = 39.2,
    race_ethnicity = c(
      White = 58.5,
      Black = 1.7,
      Asian = 4.5,
      AmericanIndianAlaskaNative = 0.6,
      OtherNotReported = 34.7
    ),
    disease_state = paste(
      "Diffuse large B-cell lymphoma (88.6%) or follicular lymphoma (11.4%):",
      "relapsed/refractory NHL in NHL-001 (n = 102) and previously",
      "untreated aggressive B-cell lymphoma in DLBCL-001 (n = 74)"
    ),
    dose_range = paste(
      "Golcadomide 0.2-0.8 mg orally once daily on intermittent schedules",
      "(5/7, 7/14, 14/28 days on/days per cycle) as monotherapy or with",
      "rituximab in NHL-001; 0.2 or 0.4 mg on days 1-7 (7/21) or 0.4 mg on",
      "days 1-10 (10/21) of 21-day R-CHOP cycles in DLBCL-001"
    ),
    regions = "Not reported",
    co_medication = "Monotherapy 35.8%, rituximab 22.2%, R-CHOP 42.0%",
    notes = paste(
      "Demographics from Table 1 (PopPK analysis set). Baseline haematocrit",
      "median 36.5% (26-49), creatinine clearance median 92.3 mL/min,",
      "mild hepatic dysfunction 16.5%, IPI 3-5 in 73.9%. The Ikaros PK/PD",
      "model used Ikaros data from both studies; the number of PD subjects",
      "is not reported."
    )
  )

  ini({
    lka <- log(0.76); label("Absorption rate constant Ka (1/h)") # Table 2, Ka = 0.76 1/h (RSE 11.2%)
    lcl <- log(1.31); label("Apparent clearance CL/F, DLBCL-001, HCT 36.5% (L/h)") # Table 2, Cl = 1.31 (printed unit '1/h' is L/h)
    lvc <- fixed(log(4)); label("Apparent central volume V1/F (L)") # Table 2, V1 = 4 L Fixed (Methods: fixed from the preliminary monotherapy popPK model)
    lq <- log(17.9); label("Apparent intercompartmental clearance Q/F, BSA 1.85 m^2 (L/h)") # Table 2, Q = 17.9 L/h (RSE 6.6%)
    lvp <- log(139); label("Apparent peripheral volume V2/F, DLBCL-001, BSA 1.85 m^2 (L)") # Table 2, V2 = 139 L (RSE 12.7%)

    cov_hct_cl <- 1.43; label("Power exponent of baseline haematocrit on CL/F (unitless)") # Table 2 covariate effects, beta Cl,HCT = 1.43 (RSE 26.1%)
    cov_study_nhl001_cl <- -0.31; label("Log-scale shift in CL/F for study NHL-001 vs DLBCL-001 (unitless)") # Table 2 covariate effects, beta Cl,STUDY (Study NHL-001) = -0.31 (RSE 34.6%)
    cov_bsa_q <- 2.55; label("Power exponent of body surface area on Q/F (unitless)") # Table 2 covariate effects, beta Q,BSA = 2.55 (RSE 19.7%)
    cov_study_nhl001_vp <- -0.35; label("Log-scale shift in V2/F for study NHL-001 vs DLBCL-001 (unitless)") # Table 2 covariate effects, beta V2,STUDY (Study NHL-001) = -0.35 (RSE 42.8%)
    cov_bsa_vp <- 1.92; label("Power exponent of body surface area on V2/F (unitless)") # Table 2 covariate effects, beta V2,BSA = 1.92 (RSE 25.2%)

    lkin <- log(2.84); label("Zero-order production rate of Ikaros Kin (%/h)") # Table 4, Kin = 2.84 %/h (RSE 14.1%)
    lkout <- log(0.0333); label("First-order degradation rate constant of Ikaros Kout (1/h)") # Table 4, Kout = 0.0333 1/h (RSE 19.4%)
    lemax <- log(69.3); label("Maximal fold-stimulation of Ikaros degradation by golcadomide Emax (unitless)") # Table 4, Emax = 69.3 (printed unit '1/h'; enters the Methods equation as a dimensionless multiplier of Kout)
    lec50 <- log(89.3); label("Golcadomide plasma concentration at half-maximal stimulation EC50 (ng/mL)") # Table 4, EC50 = 89.3 ng/mL (RSE 14.4%)

    # Tables 2 and 4 report the standard deviations of the log-normal random
    # effects; the variances below are their squares.
    etalka ~ 0.5476 # Table 2, omega Ka = 0.74 (SD); 0.74^2
    etalcl ~ 0.3025 # Table 2, omega Cl = 0.55 (SD); 0.55^2
    etalvc ~ 0.1225 # Table 2, omega V1 = 0.35 (SD); 0.35^2
    etalq ~ 0.2304 # Table 2, omega Q = 0.48 (SD); 0.48^2
    etalvp ~ 0.36 # Table 2, omega V2 = 0.60 (SD); 0.60^2
    etalkin ~ 0.16 # Table 4, omega Kin = 0.40 (SD); 0.40^2
    etalkout ~ 0.4096 # Table 4, omega Kout = 0.64 (SD); 0.64^2
    etalemax ~ 0.4624 # Table 4, omega Emax = 0.68 (SD); 0.68^2
    etalec50 ~ 0.0841 # Table 4, omega EC50 = 0.29 (SD); 0.29^2

    propSd <- 0.27; label("Proportional residual error on golcadomide concentration (fraction)") # Table 2, error model parameter b = 0.27 (proportional)
    addSd_ikaros <- 29.7; label("Additive residual error on Ikaros (%)") # Table 4, constant error model parameter a = 29.7
  })
  model({
    # Monolix covariate model: log(P) = log(Ppop) + beta * log(COV / ref) for
    # continuous covariates and + beta * indicator for the study category.
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl + cov_hct_cl * log(HCT / 36.5) + cov_study_nhl001_cl * STUDY_NHL001)
    vc <- exp(lvc + etalvc)
    q <- exp(lq + etalq + cov_bsa_q * log(BSA / 1.85))
    vp <- exp(lvp + etalvp + cov_bsa_vp * log(BSA / 1.85) + cov_study_nhl001_vp * STUDY_NHL001)

    kin <- exp(lkin + etalkin)
    kout <- exp(lkout + etalkout)
    emax <- exp(lemax + etalemax)
    ec50 <- exp(lec50 + etalec50)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Dose in mg and volumes in L give mg/L; x 1000 gives ng/mL.
    Cc <- central / vc * 1000

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    # Methods (PK/PD analysis): dIkaros/dt = Kin - Kout * (1 + Emax * C /
    # (C + EC50)) * Ikaros, Ikaros(0) = 100%. Kin / Kout (85.3%) is not
    # constrained to equal the initial 100%, so the drug-free state drifts
    # towards Kin / Kout; Figure 4 is reproduced with Ikaros(0) = 100.
    d/dt(ikaros) <- kin - kout * (1 + emax * Cc / (Cc + ec50)) * ikaros
    ikaros(0) <- 100

    Cc ~ prop(propSd)
    ikaros ~ add(addSd_ikaros)
  })
}
