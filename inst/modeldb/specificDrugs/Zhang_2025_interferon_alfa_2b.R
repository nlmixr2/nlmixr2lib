Zhang_2025_interferon_alfa_2b <- function() {
  description <- "Population PK/PD model for topical human interferon alfa-2b (IFN-alpha2b) nasal and oropharyngeal spray in healthy Chinese adults (Zhang 2025), describing the local IFN concentration in nasal lavage fluid and the interferon-inducible protein 10 (IP-10/CXCL10) response in the same fluid. PK: one compartment for nasal-lavage IFN with an instantaneous input scaled by F (the nasal-lavage concentration at the instant of dosing per IU dosed) and first-order elimination k; doses are the IU delivered to ONE nasal cavity (one third of the labelled per-administration dose). PD: indirect-response model with Emax stimulation of IP-10 production by the nasal-lavage IFN concentration (EC50 fixed), baseline IP10Base and first-order loss kout. Proportional residual error on both outputs. No covariates; no systemic (plasma) exposure is modelled."
  reference <- "Zhang WR, Jian WZ, Chen YX, Huang YY, Zhou TY, Wen XQ, Luo X. Safety, pharmacokinetics, and pharmacodynamics of human interferon-alpha2b spray in healthy participants. Antimicrob Agents Chemother. 2025;69(10):e00686-25. doi:10.1128/aac.00686-25"
  vignette <- "Zhang_2025_interferon_alfa_2b"
  units <- list(time = "h", dosing = "IU", concentration = "pg/mL")
  dosing <- "nasal_lavage"

  # The nasal-lavage IFN state and the nasal-lavage IP-10 state are specific to
  # this local-delivery model: the paper models the drug concentration in a
  # sampled lavage fluid directly, with no volume and no systemic compartment.
  paper_specific_compartments <- c("nasal_lavage", "cxcl10")

  compartmentData <- list(
    nasal_lavage = list(
      analyte = "interferon alfa-2b",
      units = "pg/mL",
      specimen = "epithelial lining fluid",
      verified = TRUE
    ),
    cxcl10 = list(
      analyte = "interferon-inducible protein 10 (IP-10, CXCL10)",
      units = "pg/mL",
      specimen = "epithelial lining fluid",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 48L,
    n_studies = 1L,
    age_range = "18-38 years",
    age_median = "27.5 years",
    weight_range = "mean 63.02 kg (SD 9.774)",
    sex_female_pct = 22.9,
    race_ethnicity = c(Asian = 100),
    disease_state = "Healthy adult volunteers (BMI 18.5-28 kg/m^2)",
    dose_range = "IFN-alpha2b spray (500,000 IU/mL) 450,000, 600,000 or 750,000 IU per administration (3, 4 or 5 sprays into each nasal cavity plus the same number into the oropharynx), given at 0 and 48 h; the 750,000 IU group also received 15 sprays to the abdominal skin at 96 h. 12 participants per dose level on IFN and 4 on placebo.",
    regions = "China (First Affiliated Hospital of Xiamen University)",
    notes = "Zhang 2025 Table 2 (baseline demographics, overall N = 48: age median 27.5 years, range 18-38; 37 of 48 male; weight mean 63.02 kg, SD 9.774; BMI mean 23.073 kg/m^2). The PK and PK/PD models were fitted to the nasal-lavage data of the 36 IFN-treated participants plus placebo; only the first nasal lavage after each dose was used for IFN, while every IP-10 lavage was retained (Results, Pharmacokinetics and Pharmacodynamics). 97% of plasma IFN concentrations were below the limit of quantification, so no plasma model was developed. An oral-gargle analysis was performed but no oral PK or PK/PD parameter estimates were reported."
  )

  ini({
    # PopPK model of IFN in nasal lavage fluid -- Supplementary Table S2.
    lkel <- log(0.382); label("First-order elimination rate constant of IFN from nasal lavage fluid k (1/h)") # Table S2 k = 0.382 1/h (RSE 7.9%)
    lfdepot <- log(0.00930); label("Nasal-lavage IFN concentration at the instant of dosing per IU dosed into one nasal cavity F (pg/mL/IU)") # Table S2 F = 0.00930 (RSE 19.6%); dose scale pinned by Fig. S6a medians

    # PK/PD (indirect-response) model of IP-10 in nasal lavage fluid -- Supplementary Table S3.
    lkout <- log(0.19); label("First-order loss rate constant of IP-10 kout (1/h)") # Table S3 kout = 0.19 1/h (RSE 38.3%)
    lrbase <- log(140); label("Baseline IP-10 concentration in nasal lavage fluid IP10Base (pg/mL)") # Table S3 IP10Base = 140 pg/mL (RSE 15.0%)
    lemax <- log(0.682); label("Maximum fractional stimulation of IP-10 production Emax (unitless)") # Table S3 Emax = 0.682 (RSE 46.8%)
    lec50 <- fixed(log(112)); label("Nasal-lavage IFN concentration giving half-maximal stimulation EC50 (pg/mL)") # Table S3 EC50 = '112 FIX' pg/mL

    # IIV: Table S2/S3 report IIV as a percentage; converted as omega^2 = log(1 + CV^2)
    # (the Fig. S6a 95% prediction band of the IFN profile matches this reading, not omega = CV).
    etalkel ~ log(1 + 0.281^2) # Table S2 'IIV k' 28.1%
    etalfdepot ~ log(1 + 0.889^2) # Table S2 'IIV F' 88.9%
    etalrbase ~ log(1 + 0.982^2) # Table S3 'IIV IP10Base' 98.2%
    etalemax ~ log(1 + 1.338^2) # Table S3 'IIV Emax' 133.8%

    propSd_Cnasal_lavage <- 0.423; label("Proportional residual error, nasal-lavage IFN (fraction)") # Table S2 sigma PROP = 42.3%
    propSd_cxcl10 <- 0.438; label("Proportional residual error, nasal-lavage IP-10 (fraction)") # Table S3 sigma PROP = 43.8%
  })

  model({
    kel <- exp(lkel + etalkel)
    fdepot <- exp(lfdepot + etalfdepot)
    kout <- exp(lkout)
    rbase <- exp(lrbase + etalrbase)
    emax <- exp(lemax + etalemax)
    ec50 <- exp(lec50)
    kin <- kout * rbase

    # Supplementary Fig. S5a: dX/dt = -k * X, with the dose entering X scaled by F.
    # The state holds the nasal-lavage IFN concentration directly (pg/mL).
    d/dt(nasal_lavage) <- -kel * nasal_lavage
    f(nasal_lavage) <- fdepot
    Cnasal_lavage <- nasal_lavage

    # Supplementary Fig. S5b indirect-response model, IP10(0) = IP10Base. The
    # figure prints the drug term as (1 - Emax*C/(EC50 + C)); the paper's text,
    # the Table S3 definition of Emax ('promoting IP10 synthesis') and the
    # simulated IP-10 rise in Fig. S6b all require stimulation, used here.
    cxcl10(0) <- rbase
    d/dt(cxcl10) <- kin * (1 + emax * Cnasal_lavage / (ec50 + Cnasal_lavage)) - kout * cxcl10

    Cnasal_lavage ~ prop(propSd_Cnasal_lavage)
    cxcl10 ~ prop(propSd_cxcl10)
  })
}
