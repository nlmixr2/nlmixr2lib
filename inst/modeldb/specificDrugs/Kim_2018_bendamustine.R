Kim_2018_bendamustine <- function() {
  description <- paste(
    "Four-compartment (central plasma, peripheral plasma, intermediate biophase",
    "reservoir, and cerebrospinal fluid) population PK model for intravenous",
    "bendamustine in adult patients with relapsed or refractory primary central",
    "nervous system lymphoma (PCNSL) receiving salvage R-B(O)AD therapy (Kim",
    "2018). Zero-order 1-h IV infusion into the central plasma compartment with",
    "reversible peripheral distribution, unidirectional transfer from central",
    "plasma through a biophase reservoir to the CSF compartment, first-order",
    "elimination from both central plasma and CSF compartments, exponential IIV",
    "on V1 and CL, and proportional residual error. Replicates the authors'",
    "NONMEM ADVAN6 scaling (S1 = V1/1000 for plasma ng/mL from mg doses; S4 = 1",
    "omitted scaling on CSF so Ccsf equals compartment-4 amount in mg, matching",
    "Figure 4, Figure S1, and published CSF NCA; see vignette Assumptions and",
    "deviations)."
  )
  reference <- paste(
    "Kim T, Choi HY, Lee HS, Jung SH, Ahn JS, Kim HJ, Lee JJ, Yoo HD, Yang DH.",
    "Clinical response and pharmacokinetics of bendamustine as a component of",
    "salvage R-B(O)AD therapy for the treatment of primary central nervous system",
    "lymphoma (PCNSL). BMC Cancer. 2018;18:729.",
    "doi:10.1186/s12885-018-4632-y. PMID:29986691. PMCID:PMC6038347."
  )
  vignette <- "Kim_2018_bendamustine"
  dosing <- "central"
  paper_specific_compartments <- c("biophase")
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    # No covariates were retained in the final population PK model (Kim 2018
    # Methods, Results, Table 2). Results text mentions BSA = 1.675 m^2 as a
    # cohort reference when comparing CL = 32.5 L/h to published BSA-normalized
    # bendamustine clearances, but BSA does not enter the model equations.
  )

  compartmentData <- list(
    central = list(
      analyte = "bendamustine",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "bendamustine",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    biophase = list(
      analyte = "bendamustine",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    ),
    csf = list(
      analyte = "bendamustine",
      units = "mg",
      specimen = "CSF",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 10L,
    n_studies = 1L,
    n_observations = 44L,
    age_range = "42-78 years",
    age_median = "66.5 years",
    sex_female_pct = 50,
    race_ethnicity = "Korean (single center in South Korea; individual ethnicity not further tabulated)",
    disease_state = paste(
      "Relapsed (30%) or refractory (70%) primary central nervous system",
      "lymphoma (PCNSL) of diffuse large B-cell lymphoma (DLBCL) origin;",
      "IELSG risk intermediate (score 2-3, 30%) or high (score 4-5, 70%);",
      "deep brain structure involvement in 50% (Table 1)."
    ),
    dose_range = paste(
      "Bendamustine 75 mg/m^2 IV over 1 h on days 2 and 3 of 28-day R-B(O)AD",
      "cycles (up to 4 cycles); 4 of 10 patients (>70 years) received an",
      "initial 25% bendamustine dose reduction (56.25 mg/m^2)."
    ),
    regions = "South Korea (single center)",
    bsa_reference = "1.675 m^2 (stated in Results text when comparing CL = 32.5 L/h to prior literature; individual BSA not tabulated)",
    notes = paste(
      "Prospective open-label pilot trial (NCT03392714, January 2016 to March",
      "2017; Table 1). 28 plasma and 16 CSF paired samples collected on day 2",
      "of combination therapy (sparse sampling at 0, 0.5, 1, 3, and 8 h post",
      "completion of 1-h bendamustine infusion). LC-MS/MS assay with LLOQ",
      "5 ng/mL (plasma) and 0.05 ng/mL (CSF). NONMEM 7.3, FOCE, ADVAN6."
    )
  )

  ini({
    # Structural PK parameters: Kim 2018 Table 2 ('Estimate' column; final
    # NONMEM 7.3 FOCE ADVAN6 estimates).
    lvc <- log(14.9); label("Central plasma volume of distribution V1 (L)") # Kim 2018 Table 2: V1 = 14.9 L (RSE 19.2%, bootstrap median 14.1 L, 90% CI 4.9-20.7 L)
    lcl <- log(32.5); label("Central plasma elimination clearance CL (L/h)") # Kim 2018 Table 2: CL = 32.5 L/h (RSE 10.5%, bootstrap median 31.4 L/h, 90% CI 23.9-39.2 L/h)
    lvp <- log(0.508); label("Peripheral plasma volume of distribution V2 (L)") # Kim 2018 Table 2: V2 = 0.508 L (RSE 14.4%, bootstrap median 0.455 L, 90% CI 0.186-0.846 L)
    lq <- log(0.238); label("Inter-compartmental clearance between central and peripheral plasma Q1 (L/h)") # Kim 2018 Table 2: Q1 = 0.238 L/h (RSE 15.3%, bootstrap median 0.205 L/h, 90% CI 0.041-0.660 L/h)
    lv_biophase <- log(0.323); label("Intermediate biophase reservoir volume of distribution V3 (L)") # Kim 2018 Table 2: V3 = 0.323 L (RSE 9.8%, bootstrap median 0.322 L, 90% CI 0.186-0.442 L)
    lq_central_biophase <- log(0.569); label("Unidirectional inter-compartmental clearance from central plasma to biophase Q2 (L/h)") # Kim 2018 Table 2: Q2 = 0.569 L/h (RSE 15.8%, bootstrap median 0.569 L/h, 90% CI 0.344-0.836 L/h)
    lv_csf <- log(0.032); label("CSF compartment volume of distribution V4 (L)") # Kim 2018 Table 2: V4 = 0.032 L (RSE 40.9%, bootstrap median 0.032 L, 90% CI 0.014-0.041 L)
    lq_biophase_csf <- log(0.793); label("Unidirectional inter-compartmental clearance from biophase to CSF Q3 (L/h)") # Kim 2018 Table 2: Q3 = 0.793 L/h (RSE 16.8%, bootstrap median 0.795 L/h, 90% CI 0.573-1.360 L/h)
    lcl_csf <- log(0.075); label("CSF elimination clearance CLcsf (L/h)") # Kim 2018 Table 2: CLcsf = 0.075 L/h (RSE 43.5%, bootstrap median 0.075 L/h, 90% CI 0.059-0.140 L/h)

    # Inter-individual variability: Kim 2018 Table 2 ('IIV V1', 'IIV CL').
    # Exponential IIV model (Methods). Table 2 'Estimate' column reports
    # NONMEM OMEGA variances (0.230 -> 50.9% CV; 0.089 -> 30.5% CV); the third
    # column (42.9% and 39.9%) reflects RSE (%) mislabelled as CV (%) in the
    # Table 2 footnote and Results text (see vignette Assumptions and deviations).
    etalvc ~ 0.230 # Kim 2018 Table 2, row 'IIV V1': Estimate = 0.230 (bootstrap median 0.220, 90% CI 0.011-0.480)
    etalcl ~ 0.089 # Kim 2018 Table 2, row 'IIV CL': Estimate = 0.089 (bootstrap median 0.086, 90% CI 0.014-0.190)

    # Residual variability: Kim 2018 Table 2 reports a single proportional RV
    # estimate of 0.420 (interpreted as proportional SD = 42.0% CV, consistent
    # with 0.420^2 = 0.176 vs 17.4% in column 3 and the 40-44% observed Cmax
    # CVs; see vignette Assumptions and deviations). rxode2 requires distinct
    # error parameter names for Cc and Ccsf, so both receive 0.420.
    propSd <- 0.420; label("Proportional residual error SD for plasma concentrations (fraction)") # Kim 2018 Table 2: RV = 0.420 (bootstrap median 0.390, 90% CI 0.210-0.620)
    propSd_Ccsf <- 0.420; label("Proportional residual error SD for CSF concentrations (fraction)") # Kim 2018 Table 2: shared RV = 0.420 applied to CSF endpoint
  })

  model({
    # 1. Individual PK parameters (exponential IIV on V1 and CL; Methods, Table 2)
    vc <- exp(lvc + etalvc)
    cl <- exp(lcl + etalcl)
    vp <- exp(lvp)
    q <- exp(lq)
    v_biophase <- exp(lv_biophase)
    q_central_biophase <- exp(lq_central_biophase)
    v_csf <- exp(lv_csf)
    q_biophase_csf <- exp(lq_biophase_csf)
    cl_csf <- exp(lcl_csf)

    # 2. Micro-constants (Kim 2018 Methods and Figure 3)
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q_central_biophase / vc
    k34 <- q_biophase_csf / v_biophase
    k40 <- cl_csf / v_csf

    # 3. Four-compartment ODE system (Kim 2018 Figure 3; NONMEM ADVAN6)
    # Central <-> peripheral1; unidirectional central -> biophase -> csf -> out.
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1 - k13 * central
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(biophase) <- k13 * central - k34 * biophase
    d/dt(csf) <- k34 * biophase - k40 * csf

    # 4. Observations and proportional residual error
    # Plasma: dose in mg, vc in L -> central / vc in mg/L (= ug/mL); multiply
    # by 1000 for ng/mL (NONMEM S1 = V1 / 1000).
    Cc <- central / vc * 1000

    # CSF: replicates the authors' actual NONMEM ADVAN6 output scaling
    # (S4 = 1 omitted scaling for mg doses, so Ccsf equals the compartment-4
    # amount in mg numerically equated to ng/mL). Strict physical scaling
    # (csf / v_csf * 1000) exceeds Figure 4 and published CSF Cmax/AUC by
    # 31,250-fold (1000 / 0.032). See vignette Assumptions and deviations and
    # author_queries/Kim_2018_bendamustine.yaml item q1.
    Ccsf <- csf

    Cc ~ prop(propSd)
    Ccsf ~ prop(propSd_Ccsf)
  })
}
