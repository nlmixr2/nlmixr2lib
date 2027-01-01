IrurzunArana_2020_interferon_alfa_2b_ldh_os <- function() {
  description <- "Joint K-PD tumour-activity / serum lactate dehydrogenase (LDH) and overall-survival (OS) model for adjuvant high-dose interferon alfa-2b in resected AJCC stage IIB-III cutaneous melanoma (Irurzun-Arana 2020). No interferon PK was measured: the dose (MU) enters a K-PD virtual compartment and passes through one transit compartment (both at rate ktr = 3 / MTT), the transit amount kills an unobserved, exponentially proliferating tumour activity through an Emax function, and the tumour activity drives the zero-order synthesis of LDH, which is eliminated first-order. The OS hazard is a constant baseline hazard multiplied by exp(beta * relative change of the predicted LDH from its baseline). Exponential IIV on MTT, LDH baseline, proliferation and maximal kill rates; proportional residual error on log-transformed LDH."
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
    concentration = "U/L"
  )
  # Unit notes. Time is weeks from melanoma diagnosis (Table 3 rate constants
  # are in 1/week and the supplementary simulation code doses in weeks). Doses
  # are absolute interferon alfa-2b amounts in million international units
  # (MU = 20 or 10 MU/m^2 times body surface area, supplementary code
  # 'amount = 20*1.8'); TR50 in Table 3 is in 'U * 10^6' = MU, the units of
  # the K-PD transit amount. LDH (the observed output) is in U/L.

  dosing <- "depot_kpd"

  compartmentData <- list(
    depot_kpd = list(
      analyte = "interferon alfa-2b (K-PD virtual amount)",
      units = "MU",
      specimen = "not applicable",
      verified = TRUE
    ),
    transit1 = list(
      analyte = "interferon alfa-2b pharmacodynamic signal (TR)",
      units = "MU",
      specimen = "not applicable",
      verified = TRUE
    ),
    tumor = list(
      analyte = "tumour activity (TA, relative to diagnosis)",
      units = "(relative)",
      specimen = "not applicable",
      verified = TRUE
    ),
    ldh = list(analyte = "lactate dehydrogenase", units = "U/L", specimen = "serum", verified = TRUE),
    cumhaz = list(
      analyte = "overall-survival cumulative hazard",
      units = "(unitless)",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list()

  covariatesDataExcluded <- list(
    BSA = list(
      description = "Body surface area at baseline",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on all biomarker and survival parameters by stepwise covariate modelling (Methods, 'Covariate selection'); not retained. Body surface area only sets the administered dose (20 or 10 MU/m^2). Table 1 median 1.825 [1.37-2.31] m^2.",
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
    observations = "954 serum LDH observations (mean 19, range 1-57 per patient) plus overall survival.",
    notes = "Retrospective single-centre cohort (Table 1). 30 patients (62%) completed induction and 21 (43%) completed maintenance; 17 had a dose reduction and 25 a dose delay. Median observed overall survival 270 weeks. NONMEM 7.3, FOCE-I for LDH and Laplacian for OS; the LDH parameters were fixed when the OS link was estimated (PPP&D)."
  )

  paper_specific_compartments <- c("lnldh")

  ini({
    # ---- LDH model: Table 3, 'Model for biomarker response', LDH block ----
    lmtt <- log(22.3); label("MTT: mean transit time of the interferon signal (week)") # Table 3 LDH: MTT = 22.3 weeks (90% CI 12.49-37.318)
    # Results: 'the value of TR50 was fixed in the model of LDH and MIA
    # dynamics after performing a sensitivity analysis'.
    la50 <- fixed(log(23.7)); label("TR50: transit-compartment amount giving half the maximal kill rate (MU)") # Table 3 LDH: TR50 = 23.7 U*10^6, no CI (fixed)
    lrbase <- log(225); label("LDH baseline at diagnosis (U/L)") # Table 3 LDH: LDH baseline = 225 U/L (90% CI 167.082-261.393)
    lkgrow_tumor <- log(0.0029); label("kprol: first-order tumour-activity proliferation rate (1/week)") # Table 3 LDH: kprol = 0.0029 1/week (90% CI 0.00196-0.0053)
    lkkill <- log(0.0077); label("kkill_max: maximal interferon-induced tumour-activity kill rate (1/week)") # Table 3 LDH: kkill_max = 0.0077 1/week (90% CI 0.0056-0.012)
    lkout <- log(0.321); label("kout: first-order LDH elimination rate (1/week)") # Table 3 LDH: kout = 0.321 1/week (90% CI 0.189-0.822)

    # ---- OS model: Table 3, 'OS model'; Equation 17 ----
    lhaz_base_os <- log(0.00181); label("lambda: constant baseline hazard of death (1/week)") # Table 3 OS model: lambda = 0.00181 (90% CI 0.0016-0.0026)
    cov_ldhrel_os <- 1.1; label("beta: log-hazard coefficient of the relative change in LDH from baseline (unitless)") # Table 3 OS model: beta dLDHrel = 1.1 (90% CI 0.59-1.9)

    # ---- IIV: exponential; Table 3 CV% converted with omega^2 = log(CV^2 + 1) ----
    etalmtt ~ log(1 + 0.598^2) # Table 3 LDH: BSV MTT = 59.8% CV
    etalrbase ~ log(1 + 0.313^2) # Table 3 LDH: BSV LDH baseline = 31.3% CV
    etalkgrow_tumor ~ log(1 + 0.58^2) # Table 3 LDH: BSV kprol = 58% CV
    etalkkill ~ log(1 + 0.34^2) # Table 3 LDH: BSV kkill_max = 34% CV

    # ---- Residual error ----
    # Methods: 'residual variability was described using a proportional ...
    # error model on the log-transformed data corresponding to the
    # biomarker' levels, i.e. log(LDH) * (1 + eps).
    propSd <- 0.0521; label("Proportional residual SD on the natural log of LDH (fraction)") # Table 3 LDH: residual error = 0.0521 (90% CI 0.0376-0.0576)
  })

  model({
    # ---- 1. Individual parameters ----
    mtt <- exp(lmtt + etalmtt)
    a50 <- exp(la50)
    rbase <- exp(lrbase + etalrbase)
    kgrow_tumor <- exp(lkgrow_tumor + etalkgrow_tumor)
    kkill <- exp(lkkill + etalkkill)
    kout <- exp(lkout)
    haz_base_os <- exp(lhaz_base_os)

    # Supplementary simulation code (LDH_model.txt, Joint_model.txt):
    # Ktr = 3 / MTT for both the dosing and the transit compartment. The
    # Methods text gives ktr = (n + 1) / MTT; the code is followed.
    ktr <- 3 / mtt
    # LDH synthesis rate so that LDH equals its baseline while TA = 1
    # (supplementary code: ksyn = kout * ldh0).
    kin <- kout * rbase

    # ---- 2. K-PD interferon signal (Equations 12-13) ----
    d/dt(depot_kpd) <- -ktr * depot_kpd
    d/dt(transit1) <- ktr * depot_kpd - ktr * transit1

    # ---- 3. Tumour activity (Equations 14-15); TA0 = 1 at diagnosis ----
    fdrug <- kkill * transit1 / (a50 + transit1)
    d/dt(tumor) <- kgrow_tumor * tumor - fdrug * tumor
    tumor(0) <- 1

    # ---- 4. LDH turnover (Equation 16); initial condition = baseline ----
    d/dt(ldh) <- kin * tumor - kout * ldh
    ldh(0) <- rbase

    # ---- 5. Overall-survival hazard (Equation 17) ----
    ldh_rel <- (ldh - rbase) / rbase
    hazard <- haz_base_os * exp(cov_ldhrel_os * ldh_rel)
    d/dt(cumhaz) <- hazard
    cumhaz(0) <- 0
    sur <- exp(-cumhaz)

    # ---- 6. Observation: log-transformed LDH, proportional error ----
    lnldh <- log(ldh)
    lnldh ~ prop(propSd)
  })
}
