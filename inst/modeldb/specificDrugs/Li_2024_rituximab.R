Li_2024_rituximab <- function() {
  description <- "Kinetic-pharmacodynamic (K-PD) model of rituximab on CD19+ B lymphocytes in pediatric idiopathic nephrotic syndrome: a first-order decaying virtual dose drives a sigmoidal Emax increase in the first-order loss of a CD19+ B-cell turnover pool, with baseline serum immunoglobulin A increasing ED50"
  reference <- paste(
    "Li Z, Shen Q, Xu H, Li Z (2024). Kinetic-pharmacodynamic model to predict",
    "post-rituximab B-cell repletion as a predictor of relapse in pediatric",
    "idiopathic nephrotic syndrome. Front Pharmacol 15:1526936.",
    "doi:10.3389/fphar.2024.1526936.",
    "(Published online 2025 Jan 7; PMID 39840094; PMCID PMC11746908).",
    sep = " "
  )
  vignette <- "Li_2024_rituximab"
  dosing <- "depot_kpd"
  units <- list(time = "day", dosing = "mg", concentration = "cells/uL")

  # Model structure (Li 2024 Section 2.5.2, Eqs 1-3, and Supplementary Figure S1):
  #   dA1/dt = -Ke * A1
  #   dE/dt  = Kin - Kout * (1 + Emax * A1^gamma / (A1^gamma + ED50^gamma)) * E
  #   E(0)   = Kin / Kout
  #   ED50_i = ED50_pop * (IgA_i / 1.15)^beta * exp(eta_ED50)
  # A1 is the residual virtual rituximab dose (mg; doses enter depot_kpd) and E
  # is the peripheral-blood CD19+ B-cell count (cells/uL; bcell).
  compartmentData <- list(
    depot_kpd = list(
      analyte = "rituximab (virtual K-PD dose)",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    ),
    bcell = list(
      analyte = "CD19+ B lymphocytes",
      units = "cells/uL",
      specimen = "whole blood",
      verified = TRUE
    )
  )

  covariateData <- list(
    IMMUNOGLOBULIN_A = list(
      description = "Baseline serum total immunoglobulin A concentration",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Baseline value at rituximab treatment (mean +/- SD 1.15 +/- 0.52 g/L,",
        "range 0.11-2.26 g/L; Supplementary Table S3 and Sections 3.3.1-3.3.2).",
        "Normalized to 1.15 g/L with power exponent 1.39 on ED50, explaining 27.4%",
        "of IIV on ED50. Section 3.3.2 and Figure 4F print 'g/dL' as a unit typo",
        "for 'g/L'.",
        sep = " "
      ),
      source_name = "IgA"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Sex (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      notes = "Baseline characteristic summarized in Supplementary Table S3 (15/59 female); not retained in final K-PD model."
    ),
    AGE = list(
      description = "Age at rituximab treatment",
      units = "years",
      type = "continuous",
      notes = "Baseline characteristic summarized in Supplementary Table S3 (median 5.5, IQR 3.3-7.8 years); not retained in final K-PD model."
    ),
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      notes = "Baseline characteristic summarized in Supplementary Table S3 (median 0.82, IQR 0.68-1.10 m^2); used to convert mg/m^2 doses to mg, not retained as a K-PD parameter covariate."
    ),
    HGB = list(
      description = "Hemoglobin",
      units = "g/L",
      type = "continuous",
      notes = "Baseline characteristic summarized in Supplementary Table S3 (140 +/- 12 g/L); not retained in final K-PD model."
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      notes = "Baseline characteristic summarized in Supplementary Table S3 (median 35.1, IQR 31.9-39.0 g/L); not retained in final K-PD model."
    ),
    ALT = list(
      description = "Alanine aminotransferase",
      units = "U/L",
      type = "continuous",
      notes = "Baseline characteristic summarized in Supplementary Table S3 (median 19.9, IQR 12.2-31.9 IU/L); not retained in final K-PD model."
    ),
    CYSC = list(
      description = "Serum cystatin C",
      units = "mg/L",
      type = "continuous",
      notes = "Baseline characteristic summarized in Supplementary Table S3 (median 0.76, IQR 0.69-0.83 mg/L); not retained in final K-PD model."
    ),
    IMMUNOGLOBULIN_G = list(
      description = "Baseline serum total immunoglobulin G",
      units = "g/L",
      type = "continuous",
      notes = "Baseline characteristic summarized in Supplementary Table S3 (4.91 +/- 2.11 g/L); not retained in final K-PD model."
    ),
    IMMUNOGLOBULIN_M = list(
      description = "Baseline serum total immunoglobulin M",
      units = "g/L",
      type = "continuous",
      notes = "Baseline characteristic summarized in Supplementary Table S3 (1.51 +/- 0.66 g/L); not retained in final K-PD model."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 59L,
    n_studies = 1L,
    n_observations = 526L,
    age_median = "5.5 years (IQR 3.3-7.8 years)",
    bsa_median = "0.82 m^2 (IQR 0.68-1.10 m^2)",
    sex_female_pct = 25.4,
    disease_state = "Pediatric idiopathic nephrotic syndrome (INS; age < 18 years, first course of rituximab)",
    dose_range = "Standard course: 2 weekly IV infusions of 375 mg/m^2 (maximum 500 mg per infusion)",
    baseline_cd19 = "727.18 cells/uL median (IQR 423.60-964.76 cells/uL)",
    baseline_iga = "1.15 +/- 0.52 g/L (range 0.11-2.26 g/L)",
    co_medication = paste(
      "Premedication with methylprednisolone, acetaminophen, and antiallergy",
      "medications 30 min before rituximab; steroids and concomitant",
      "immunosuppressants tapered and discontinued within 3-6 months;",
      "mycophenolate mofetil (initial 20-30 mg/kg/day, adjusted to AUC0-12h",
      "30-60 mg*h/L) used to maintain remission after B-cell repletion",
      sep = " "
    ),
    regions = "China (Children's Hospital of Fudan University, Shanghai; Jan 2014-Dec 2022)",
    notes = paste(
      "Retrospective K-PD cohort of 59 children (15 female, 44 male) contributing",
      "526 CD19+ B-cell observations, nested within a 143-child INS relapse cohort.",
      "No rituximab concentrations were measured. Demographics from Li 2024",
      "Supplementary Table S3 and Sections 2.1-2.2 and 3.3.1.",
      sep = " "
    )
  )

  ini({
    # Structural K-PD parameters (Table 2; Phoenix NLME 8.4 final estimates)
    lkel <- log(0.049); label("First-order elimination rate constant of virtual rituximab dose Ke (1/day)") # Table 2: Ke = 0.049 /day (RSE 9.9%)
    lkin <- log(4.14); label("Zero-order synthesis rate constant of CD19+ B cells Kin (cells/uL/day)") # Table 2: Kin = 4.14 /day (RSE 10.8%; units cells/uL/day)
    lkout <- log(0.007); label("First-order elimination rate constant of CD19+ B cells Kout (1/day)") # Table 2: Kout = 0.007 /day (RSE 11.4%)
    lemax <- log(389.7); label("Maximum fractional stimulation of CD19+ B-cell elimination Emax (unitless)") # Table 2: Emax = 389.7 (RSE 15.5%)
    led50 <- log(1.31); label("Virtual rituximab dose producing half-maximal effect at IgA 1.15 g/L ED50 (mg)") # Table 2: ED50 = 1.31 mg (RSE 58.2%)
    hill <- 6.65; label("Hill sigmoidicity coefficient gamma (unitless)") # Table 2: gamma = 6.65 (RSE 21.8%); estimated on natural scale

    # Covariate effect (Section 2.5.2 Eq 3, Table 2)
    cov_immunoglobulin_a_ed50 <- 1.39; label("Power exponent of baseline serum IgA on ED50 (unitless)") # Table 2: IgA on ED50 = 1.39 (RSE 17.2%)

    # Inter-individual variability (Table 2; exponential IIV, omega^2 = log(CV^2 + 1))
    etalkel ~ 0.017797 # Table 2: omega_Ke = 13.4% (RSE 15.2%, shrinkage 44.2%); log(0.134^2 + 1) = 0.017797
    etalkin ~ 0.133555 # Table 2: omega_in = 37.8% (RSE 11.6%, shrinkage 21.3%); log(0.378^2 + 1) = 0.133555
    etalkout ~ 0.060155 # Table 2: omega_out = 24.9% (RSE 17.6%, shrinkage 46.4%); log(0.249^2 + 1) = 0.060155
    etalemax ~ 0.288245 # Table 2: omega_Emax = 57.8% (RSE 14.4%, shrinkage 17.5%); log(0.578^2 + 1) = 0.288245
    etaled50 ~ 0.825792 # Table 2: omega_ED50 = 113.3% (RSE 62.5%, shrinkage 27.6%); log(1.133^2 + 1) = 0.825792

    # Combined additive-proportional residual variability (Table 2)
    addSd <- 2.56; label("Additive residual error SD on CD19+ B-cell count (cells/uL)") # Table 2: sigma_add = 2.56 (RSE 4.2%; Table 2 prints 'mg' as a typo for cells/uL)
    propSd <- 0.40; label("Proportional residual error SD on CD19+ B-cell count (fraction)") # Table 2: sigma_prop = 0.40 (RSE 7.6%; Table 2 prints '%' but 0.40 is a fraction)
  })

  model({
    # 1. Individual parameters (Eq 3 power covariate on ED50 centered at 1.15 g/L)
    kel <- exp(lkel + etalkel)
    kin <- exp(lkin + etalkin)
    kout <- exp(lkout + etalkout)
    emax <- exp(lemax + etalemax)
    ed50 <- exp(led50 + etaled50) * (IMMUNOGLOBULIN_A / 1.15)^cov_immunoglobulin_a_ed50

    # 2. K-PD ODE system (Eqs 1-2; doses enter depot_kpd in mg)
    d/dt(depot_kpd) <- -kel * depot_kpd
    drugEffect <- emax * (depot_kpd^hill) / (depot_kpd^hill + ed50^hill)
    d/dt(bcell) <- kin - kout * (1 + drugEffect) * bcell
    bcell(0) <- kin / kout

    # 3. Observation and mixed additive-proportional residual error
    bcell ~ add(addSd) + prop(propSd) + combined2()
  })
}
