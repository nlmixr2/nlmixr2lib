vanderHeijden_2023_gemcitabine <- function() {
  description <- paste(
    "Naive pooled data (NPD) parent-metabolite PK model for intravenous",
    "microdose gemcitabine (dFdC) and its primary inactive metabolite",
    "2',2'-difluorodeoxyuridine (dFdU) in adult patients with solid tumors",
    "(van der Heijden 2023). Developed from Phase 0 microdose data (100 ug",
    "30-min IV infusion, NTR6183) to evaluate extrapolation to therapeutic",
    "dosing (1250 mg/m^2). Two-compartment linear disposition for gemcitabine",
    "coupled via complete first-order metabolic conversion (Cltrans) to a",
    "one-compartment linear model for dFdU, with no inter-individual",
    "variability (NPD approach) and combined proportional plus additive",
    "residual error for both analytes.",
    sep = " "
  )
  reference <- paste(
    "van der Heijden L, van Nuland M, Beijnen J, Huitema A, Dorlo T.",
    "A naive pooled data approach for extrapolation of Phase 0 microdose",
    "trials to therapeutic dosing regimens. Clin Transl Sci.",
    "2023;16(2):258-268. doi:10.1111/cts.13446",
    sep = " "
  )
  vignette <- "vanderHeijden_2023_gemcitabine_anastrozole"
  units <- list(time = "min", dosing = "ug", concentration = "ug/L")

  compartmentData <- list(
    central = list(
      analyte = "gemcitabine",
      units = "ug",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "gemcitabine",
      units = "ug",
      specimen = "plasma",
      verified = TRUE
    ),
    central_dfdu = list(
      analyte = "2',2'-difluorodeoxyuridine (dFdU)",
      units = "ug",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 9L,
    n_studies = 1L,
    age_range = "48-73 years",
    age_median = "66 years",
    sex_female_pct = 44.4,
    disease_state = "Adult patients with solid tumors and an indication for standard-of-care gemcitabine (NTR6183).",
    dose_range = paste(
      "100 ug microdose (model-development fit) and 1250 mg/m^2 therapeutic",
      "dose (extrapolation evaluation) within a 24-h interval, each as a",
      "30-min IV infusion."
    ),
    regions = "The Netherlands (Antoni van Leeuwenhoek Hospital).",
    n_observations = paste(
      "99 gemcitabine plasma concentrations from 9 patients and 88 dFdU",
      "plasma concentrations from 8 patients (7 observations, 7.1%, below",
      "LOD handled with Beal's M3 method). Sampling at 0, 0.25, 0.5, 0.75,",
      "1, 1.25, 1.5, 1.75, 2, 4, and 8 h after start of infusion.",
      "Microdose LC-MS/MS LLOQ: 5 pg/mL (0.005 ug/L) for gemcitabine and",
      "500 pg/mL (0.5 ug/L) for dFdU."
    ),
    notes = paste(
      "Demographics from Supplemental Table S1 (9 analyzed patients: 5 male,",
      "4 female; 10 enrolled, 1 excluded due to 1 mg dosing error; 1",
      "additional patient excluded from dFdU analysis due to CWRES outside",
      "+/-4). Software: NONMEM 7.3 (Laplacian, ADVAN13 TOL=9), sequential",
      "parent-metabolite NPD fit without between-subject variability.",
      "Uncertainty evaluated via sampling importance resampling (SIR)."
    )
  )

  ini({
    # Gemcitabine 2-compartment structural parameters (Table 1).
    # Full conversion of gemcitabine to dFdU is assumed, so Cltrans is total
    # gemcitabine elimination clearance flowing directly into central_dfdu.
    lvc <- log(32.4) ; label("Gemcitabine central volume of distribution Vc,dFdC (L)") # Table 1 'Vc,dFdC (L)' = 32.4 (95% CI 26.3-39.5)
    lvp <- log(128) ; label("Gemcitabine peripheral volume of distribution Vp,dFdC (L)") # Table 1 'Vp,dFdC (L)' = 128 (95% CI 67.7-218)
    lq <- log(0.294) ; label("Gemcitabine intercompartmental clearance QdFdC (L/min)") # Table 1 'QdFdC (L/min)' = 0.294 (95% CI 0.202-0.422)
    lcl <- log(2.87) ; label("Gemcitabine conversion clearance to dFdU Cltrans (L/min)") # Table 1 'Cltrans (L/min)' = 2.87 (95% CI 2.42-3.38)

    # dFdU 1-compartment structural parameters (Table 1).
    lvc_dfdu <- log(38.1) ; label("dFdU central volume of distribution Vc,dFdU (L)") # Table 1 'Vc,dFdU (L)' = 38.1 (95% CI 33.7-43.3)
    lcl_dfdu <- log(0.0307) ; label("dFdU elimination clearance CldFdU (L/min)") # Table 1 'CldFdU (L/min)' = 0.0307 (95% CI 0.0113-0.0499)

    # Residual variability (Table 1). Although Table 1 labels the block
    # 'Residual variability (sigma^2)', all four values are standard deviations
    # (SD) from the Laplacian M3 parameterization, verified directly against
    # the published CWRES plots (Figures 1b and 2b), VPCs (Figures S1 and S2),
    # and Methods text ('fixed to half of their respective LLOQ'; dFdU LLOQ
    # 500 pg/mL = 0.5 ug/L -> half = 0.25 ug/L). No IIV (NPD model).
    propSd <- 0.569 ; label("Gemcitabine proportional residual error SD (fraction)") # Table 1 'sigma^2 proportional dFdC' = 0.569 (95% CI 0.481-0.715); verified as SD from Fig 1b CWRES
    addSd <- fixed(0.00125) ; label("Gemcitabine additive residual error SD (ug/L)") # Table 1 'sigma^2 additive dFdC' = 0.00125 (footnote a: fixed); verified as SD in ug/L from Fig S1 inset
    propSd_dfdu <- 0.461 ; label("dFdU proportional residual error SD (fraction)") # Table 1 'sigma^2 proportional dFdU' = 0.461 (95% CI 0.394-0.573); verified as SD from Fig 2b CWRES
    addSd_dfdu <- fixed(0.25) ; label("dFdU additive residual error SD (ug/L)") # Table 1 'sigma^2 additive dFdU' = 0.25 (footnote a: fixed, half of 0.5 ug/L LLOQ); verified as SD from Fig 2b CWRES
  })

  model({
    # Typical PK parameters (NPD model: no IIV and no covariates).
    vc <- exp(lvc)
    vp <- exp(lvp)
    q <- exp(lq)
    cl <- exp(lcl)
    vc_dfdu <- exp(lvc_dfdu)
    cl_dfdu <- exp(lcl_dfdu)

    # Micro-constants (1/min).
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    kel_dfdu <- cl_dfdu / vc_dfdu

    # Parent-metabolite ODE system: 2-compartment gemcitabine with complete
    # first-order conversion into 1-compartment dFdU. IV infusion is delivered
    # into central via event-table dur or rate (30 min in source study).
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(central_dfdu) <- kel * central - kel_dfdu * central_dfdu

    # Plasma concentrations in ug/L (= ng/mL): dose (ug) / volume (L) = ug/L.
    Cc <- central / vc
    Cc_dfdu <- central_dfdu / vc_dfdu

    # Combined additive + proportional residual error (Equation 2, independent
    # normal errors -> combined2). In the source NONMEM run, gemcitabine used
    # proportional-only above LLOQ (0.005 ug/L) and combined between LOD and
    # LLOQ; above LLOQ addSd = 0.00125 ug/L is negligible relative to propSd*Cc.
    Cc ~ add(addSd) + prop(propSd)
    Cc_dfdu ~ add(addSd_dfdu) + prop(propSd_dfdu)
  })
}
