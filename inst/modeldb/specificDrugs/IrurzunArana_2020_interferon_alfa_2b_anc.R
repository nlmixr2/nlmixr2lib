IrurzunArana_2020_interferon_alfa_2b_anc <- function() {
  description <- "K-PD Friberg myelosuppression model of absolute neutrophil count (ANC) under adjuvant high-dose interferon alfa-2b in resected AJCC stage IIB-III cutaneous melanoma (Irurzun-Arana 2020). No interferon PK was measured: the dose (MU) enters a K-PD virtual compartment eliminated first-order (Ke), whose amount inhibits the proliferation of a self-renewing progenitor pool linearly (EDRUG = slope * amount / 100). Three maturation transit compartments feed the circulating neutrophils, with kprol = ktr = kcirc = 4 / MTT and the (ANC0 / ANC)^gamma feedback; MTT and gamma were fixed to literature values. Exponential IIV on ANC0 and Ke; additive residual error on log-transformed ANC."
  reference <- paste(
    "Irurzun-Arana I, Asin-Prieto E, Martin-Algarra S, Troconiz IF. (2020).",
    "Predicting circulating biomarker response and its impact on the survival of advanced",
    "melanoma patients treated with adjuvant therapy. Scientific Reports 10:7478.",
    "doi:10.1038/s41598-020-63441-6.",
    sep = " "
  )
  vignette <- "IrurzunArana_2020_interferon_alfa_2b_melanoma"
  units <- list(
    time = "week",
    dosing = "MU",
    concentration = "10^9/L"
  )
  # Unit notes. Time is weeks from melanoma diagnosis (Table 3 Ke in 1/week,
  # MTT_ANC in weeks). Doses are absolute interferon alfa-2b amounts in
  # million international units (MU = 20 or 10 MU/m^2 times body surface
  # area). The supplementary code (Friberg.txt) writes the drug effect as
  # slope * (A1 / 100) with A1 the K-PD amount in MU, so slope is the
  # fractional inhibition per 100 MU. ANC is in 10^9 cells/L.

  dosing <- "depot_kpd"

  compartmentData <- list(
    depot_kpd = list(
      analyte = "interferon alfa-2b (K-PD virtual amount)",
      units = "MU",
      specimen = "not applicable",
      verified = TRUE
    ),
    prol = list(
      analyte = "neutrophil progenitor cells",
      units = "10^9/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    transit1 = list(analyte = "maturing neutrophils", units = "10^9/L", specimen = "not applicable", verified = TRUE),
    transit2 = list(analyte = "maturing neutrophils", units = "10^9/L", specimen = "not applicable", verified = TRUE),
    transit3 = list(analyte = "maturing neutrophils", units = "10^9/L", specimen = "not applicable", verified = TRUE),
    circ = list(analyte = "neutrophils", units = "10^9/L", specimen = "whole blood", verified = TRUE)
  )

  covariateData <- list()

  covariatesDataExcluded <- list(
    BSA = list(
      description = "Body surface area at baseline",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on all myelosuppression parameters by stepwise covariate modelling (Methods, 'Covariate selection'); not retained. Body surface area only sets the administered dose (20 or 10 MU/m^2). Table 1 median 1.825 [1.37-2.31] m^2.",
      source_name = "BSA"
    ),
    AGE = list(
      description = "Age at melanoma diagnosis",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened by stepwise covariate modelling; not retained. Table 1 median 50 [21-74] years.",
      source_name = "Age"
    ),
    ECOG = list(
      description = "ECOG performance status before therapy",
      units = "(score)",
      type = "categorical",
      reference_category = NULL,
      notes = "Screened by stepwise covariate modelling; not retained. Table 1: 14 patients ECOG 0, 21 ECOG 1, 13 not reported.",
      source_name = "ECOG performance status"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 48L,
    n_studies = 1L,
    age_range = "21-74 years at melanoma diagnosis (median 50)",
    weight_range = "45-108 kg at first interferon dose (median 73)",
    sex_female_pct = 47.9,
    disease_state = "Resected AJCC stage IIB, IIC or III primary cutaneous melanoma treated with adjuvant high-dose interferon alfa-2b, 2004-2013.",
    dose_range = "Kirkwood high-dose regimen: induction 20 MU/m^2/day IV 5 days/week for 4 weeks, then maintenance 10 MU/m^2/day SC 3 days/week for 48 weeks.",
    regions = "Spain (Clinica Universidad de Navarra, Pamplona)",
    observations = "Absolute neutrophil counts (number not stated); neutropenia was reported in 13 patients during induction and 6 during maintenance (Table 2).",
    notes = "Retrospective single-centre cohort (Table 1). NONMEM 7.3, FOCE-I. Semi-mechanistic myelosuppression model of Friberg et al. (2002) with MTT and gamma taken from that work."
  )

  ini({
    # ---- Myelosuppression model: Table 3, 'Myelosuppresion model' ----
    # Methods: 'the parameters reported in the original work for MTT and
    # gamma were used'; Table 3 gives no CI for either.
    lmtt <- fixed(log(0.52)); label("MTT_ANC: mean maturation time of the neutrophil chain (week)") # Table 3: MTT_ANC = 0.52 weeks, no CI (fixed from Friberg 2002)
    lrbase <- log(3.41); label("ANC0: baseline absolute neutrophil count (10^9/L)") # Table 3: ANC0 = 3.41 10^9/L (90% CI 3.134-3.737)
    slope <- 0.0425; label("Slope: linear inhibition of progenitor proliferation per 100 MU in the K-PD compartment (1/(100 MU))") # Table 3: Slope = 0.0425 U*10^-4 (90% CI 0.0392-0.055)
    lkel <- log(0.389); label("Ke: first-order elimination rate of the K-PD virtual amount (1/week)") # Table 3: Ke = 0.389 1/week (90% CI 0.344-0.566)
    lpow_feedback <- fixed(log(0.161)); label("gamma: feedback exponent on (ANC0 / ANC) (unitless)") # Table 3: gamma = 0.161, no CI (fixed from Friberg 2002)

    # ---- IIV: exponential; Table 3 CV% converted with omega^2 = log(CV^2 + 1) ----
    etalrbase ~ log(1 + 0.324^2) # Table 3: BSV ANC0 = 32.4% CV
    etalkel ~ log(1 + 0.524^2) # Table 3: BSV Ke = 52.4% CV

    # ---- Residual error ----
    # Methods: additive error model on the log-transformed ANC.
    expSd <- 0.485; label("Additive residual SD on the natural log of ANC (unitless)") # Table 3: residual error = 0.485 (90% CI 0.465-0.501)
  })

  model({
    # ---- 1. Individual parameters ----
    mtt <- exp(lmtt)
    rbase <- exp(lrbase + etalrbase)
    kel <- exp(lkel + etalkel)
    pow_feedback <- exp(lpow_feedback)
    # Methods: ktr = (n + 1) / MTT_ANC with n = 3 transit compartments, and
    # kprol = ktr = kcirc (supplementary code Friberg.txt: Ktr = 4 / MTT).
    ktr <- 4 / mtt

    # ---- 2. K-PD interferon amount (Equation 5) ----
    d/dt(depot_kpd) <- -kel * depot_kpd

    # ---- 3. Friberg chain (Equations 6-10) ----
    # Linear drug effect on progenitor proliferation; the division by 100
    # is in the supplementary code (Drug_eff = slope * (A1 / 100)).
    edrug <- slope * depot_kpd / 100
    d/dt(prol) <- ktr * prol * (1 - edrug) * (rbase / circ)^pow_feedback - ktr * prol
    d/dt(transit1) <- ktr * prol - ktr * transit1
    d/dt(transit2) <- ktr * transit1 - ktr * transit2
    d/dt(transit3) <- ktr * transit2 - ktr * transit3
    d/dt(circ) <- ktr * transit3 - ktr * circ

    # All cell pools start at ANC0 (Methods; supplementary code).
    prol(0) <- rbase
    transit1(0) <- rbase
    transit2(0) <- rbase
    transit3(0) <- rbase
    circ(0) <- rbase

    # ---- 4. Observation: additive error on log(ANC) ----
    ANC <- circ
    ANC ~ lnorm(expSd)
  })
}
