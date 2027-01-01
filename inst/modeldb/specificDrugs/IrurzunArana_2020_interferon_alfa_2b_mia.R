IrurzunArana_2020_interferon_alfa_2b_mia <- function() {
  description <- "K-PD tumour-activity / serum melanoma inhibitory activity (MIA) model for adjuvant high-dose interferon alfa-2b in resected AJCC stage IIB-III cutaneous melanoma (Irurzun-Arana 2020). No interferon PK was measured: the dose (MU) enters a K-PD virtual compartment and passes through one transit compartment (both at rate ktr = 3 / MTT), the transit amount kills an unobserved, exponentially proliferating tumour activity through an Emax function, and the tumour activity drives the zero-order synthesis of MIA, which is eliminated first-order. Fitted separately from the LDH and S100B models of the same paper. Exponential IIV on MTT, MIA baseline, proliferation and maximal kill rates; proportional residual error on log-transformed MIA."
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
    concentration = "ng/mL"
  )
  # Unit notes. Time is weeks from melanoma diagnosis (Table 3 rate constants
  # are in 1/week). Doses are absolute interferon alfa-2b amounts in million
  # international units (MU = 20 or 10 MU/m^2 times body surface area); TR50
  # in Table 3 is in 'U * 10^6' = MU, the units of the K-PD transit amount.
  # MIA (the observed output) is in ng/mL.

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
    melanoma_inhibitory_activity = list(
      analyte = "melanoma inhibitory activity protein",
      units = "ng/mL",
      specimen = "serum",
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
      notes = "Screened on all biomarker parameters by stepwise covariate modelling (Methods, 'Covariate selection'); not retained. Body surface area only sets the administered dose (20 or 10 MU/m^2). Table 1 median 1.825 [1.37-2.31] m^2.",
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
    n_subjects = 39L,
    n_studies = 1L,
    age_range = "21-74 years at melanoma diagnosis (median 50, whole cohort of 48)",
    weight_range = "45-108 kg at first interferon dose (median 73, whole cohort of 48)",
    sex_female_pct = 47.9,
    disease_state = "Resected AJCC stage IIB, IIC or III primary cutaneous melanoma treated with adjuvant high-dose interferon alfa-2b, 2004-2013.",
    dose_range = "Kirkwood high-dose regimen: induction 20 MU/m^2/day IV 5 days/week for 4 weeks, then maintenance 10 MU/m^2/day SC 3 days/week for 48 weeks.",
    regions = "Spain (Clinica Universidad de Navarra, Pamplona)",
    observations = "383 serum MIA observations (mean 10, range 1-31 per patient); MIA was not reported for 9 of the 48 patients.",
    notes = "Retrospective single-centre cohort (Table 1; demographics are for all 48 patients). NONMEM 7.3, FOCE-I; each biomarker was fitted separately."
  )

  paper_specific_compartments <- c("melanoma_inhibitory_activity", "lnmelanoma_inhibitory_activity")

  ini({
    # ---- MIA model: Table 3, 'Model for biomarker response', MIA block ----
    lmtt <- log(33.1); label("MTT: mean transit time of the interferon signal (week)") # Table 3 MIA: MTT = 33.1 weeks (90% CI 28.04-36.9)
    # Results: 'the value of TR50 was fixed in the model of LDH and MIA
    # dynamics after performing a sensitivity analysis'.
    la50 <- fixed(log(25.2)); label("TR50: transit-compartment amount giving half the maximal kill rate (MU)") # Table 3 MIA: TR50 = 25.2 U*10^6, no CI (fixed)
    lrbase <- log(7.53); label("MIA baseline at diagnosis (ng/mL)") # Table 3 MIA: MIA baseline = 7.53 ng/mL (90% CI 5.57-7.85)
    lkgrow_tumor <- log(0.0028); label("kprol: first-order tumour-activity proliferation rate (1/week)") # Table 3 MIA: kprol = 0.0028 1/week (90% CI 0.0022-0.0042)
    lkkill <- log(0.0058); label("kkill_max: maximal interferon-induced tumour-activity kill rate (1/week)") # Table 3 MIA: kkill_max = 0.0058 1/week (90% CI 0.003-0.0061)
    lkout <- log(0.369); label("kout: first-order MIA elimination rate (1/week)") # Table 3 MIA: kout = 0.369 1/week (90% CI 0.288-0.486)

    # ---- IIV: exponential; Table 3 CV% converted with omega^2 = log(CV^2 + 1) ----
    etalmtt ~ log(1 + 0.638^2) # Table 3 MIA: BSV MTT = 63.8% CV
    etalrbase ~ log(1 + 0.453^2) # Table 3 MIA: BSV MIA baseline = 45.3% CV
    etalkgrow_tumor ~ log(1 + 0.756^2) # Table 3 MIA: BSV kprol = 75.6% CV
    etalkkill ~ log(1 + 0.346^2) # Table 3 MIA: BSV kkill_max = 34.6% CV

    # ---- Residual error ----
    # Methods: proportional error model on the log-transformed biomarker
    # data, i.e. log(MIA) * (1 + eps).
    propSd <- 0.248; label("Proportional residual SD on the natural log of MIA (fraction)") # Table 3 MIA: residual error = 0.248 (90% CI 0.192-0.296)
  })

  model({
    # ---- 1. Individual parameters ----
    mtt <- exp(lmtt + etalmtt)
    a50 <- exp(la50)
    rbase <- exp(lrbase + etalrbase)
    kgrow_tumor <- exp(lkgrow_tumor + etalkgrow_tumor)
    kkill <- exp(lkkill + etalkkill)
    kout <- exp(lkout)

    # Supplementary simulation code (LDH_model.txt; the biomarker models
    # share one structure): Ktr = 3 / MTT for both the dosing and the
    # transit compartment. The Methods text gives ktr = (n + 1) / MTT; the
    # code is followed.
    ktr <- 3 / mtt
    # MIA synthesis rate so that MIA equals its baseline while TA = 1.
    kin <- kout * rbase

    # ---- 2. K-PD interferon signal (Equations 12-13) ----
    d/dt(depot_kpd) <- -ktr * depot_kpd
    d/dt(transit1) <- ktr * depot_kpd - ktr * transit1

    # ---- 3. Tumour activity (Equations 14-15); TA0 = 1 at diagnosis ----
    fdrug <- kkill * transit1 / (a50 + transit1)
    d/dt(tumor) <- kgrow_tumor * tumor - fdrug * tumor
    tumor(0) <- 1

    # ---- 4. MIA turnover (Equation 16); initial condition = baseline ----
    d/dt(melanoma_inhibitory_activity) <- kin * tumor - kout * melanoma_inhibitory_activity
    melanoma_inhibitory_activity(0) <- rbase

    # ---- 5. Observation: log-transformed MIA, proportional error ----
    lnmelanoma_inhibitory_activity <- log(melanoma_inhibitory_activity)
    lnmelanoma_inhibitory_activity ~ prop(propSd)
  })
}
