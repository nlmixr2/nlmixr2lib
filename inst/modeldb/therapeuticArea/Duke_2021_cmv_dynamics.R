Duke_2021_cmv_dynamics <- function() {
  description <- paste(
    "QSP (within-host viral dynamics). Semi-mechanistic virus-effector (VE)",
    "model of untreated cytomegalovirus (CMV) DNAemia after allogeneic",
    "haematopoietic cell transplantation (HCT), fitted by Duke et al. (2021,",
    "model 9.2) in Monolix (SAEM) to serum CMV DNA PCR viral loads from 33",
    "untreated placebo-arm HCT recipients. Two ODE states under the",
    "quasi-stationary-state assumption for free virus: viral load 'virus'",
    "(V, IU/mL) grows at the net CMV turnover rate rv and is removed by",
    "CMV-specific effector cells at rate E*V; the (rescaled) effector pool",
    "'effector' (E-hat = kappa*E, arbitrary units) proliferates in response",
    "to virus at the composite rate omegahat and dies at rate deltae.",
    "Time is days since the last negative viral load after HCT (or the first",
    "positive if none was negative). The effector initial condition is fixed",
    "at zero (model 9.2). V(0) is bimodal: a per-subject binary covariate",
    "CMV_VIREMIC_BL (detectable CMV viraemia at transplant / episode start)",
    "shifts log(V0) by the covariate coefficient. This is the authors'",
    "preferred model, validated against trial risk factors and outcomes;",
    "the lower-AIC EIS/no-TC model 6.7 is not packaged (see the vignette).",
    "Residual error is additive on log10 viral load.",
    sep = " "
  )
  reference <- paste(
    "Duke ER, Boshier FAT, Boeckh M, Schiffer JT, Cardozo-Ojeda EF (2021).",
    "Mathematical Modeling of Within-Host, Untreated, Cytomegalovirus",
    "Infection Dynamics after Allogeneic Transplantation.",
    "Viruses 13(11):2292. doi:10.3390/v13112292. PMCID: PMC8618844.",
    "Population parameters are Table 1 (VE model 9.2); the model is",
    "Equation (9) of Materials and Methods.",
    sep = " "
  )
  vignette <- "Duke_2021_cmv_dynamics"

  # The virus state reuses the canonical viral-dynamics 'virus' pool. The
  # CMV-specific effector-cell pool is a rescaled composite (E-hat = kappa*E)
  # with no measured counterpart, so it stays paper-specific.
  paper_specific_compartments <- c("effector")

  # Mechanistic viral-dynamics rate constants and the viral-load initial
  # value; none is a canonical PK parameter.
  units <- list(
    time = "day",
    dosing = "no dosing (there is no drug input; the infection is seeded by the viral-load initial condition V0)",
    concentration = paste(
      "IU/mL of serum for virus (observed as log10 IU/mL); effector is a",
      "rescaled, dimensionless composite (E-hat = kappa*E)"
    )
  )

  covariateData <- list(
    CMV_VIREMIC_BL = list(
      description = paste(
        "Detectable CMV viraemia at the time of transplant / start of the",
        "modelled episode: 1 = CMV viral load above the assay detection",
        "limit at that time, 0 = undetectable."
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 = undetectable CMV viral load at transplant / episode start",
      notes = paste(
        "Makes the V0 population distribution bimodal (Methods 2.8): V0 is",
        "estimated separately for subjects viraemic vs not viraemic at",
        "baseline, with the covariate coefficient the log-scale shift for the",
        "viraemic group. Time-fixed per subject."
      ),
      source_name = "chi_viremic group indicator"
    )
  )

  compartmentData <- list(
    virus = list(
      analyte = "cytomegalovirus DNA (free virus)",
      units = "IU/mL",
      specimen = "serum",
      verified = TRUE
    ),
    effector = list(
      analyte = "CMV-specific effector cells (rescaled composite E-hat = kappa*E)",
      units = "arbitrary units",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 33L,
    n_studies = 1L,
    age_range = "Not reported in this analysis (adult and paediatric allogeneic HCT recipients).",
    weight_range = "Not reported.",
    sex_female_pct = NA_real_,
    race_ethnicity = "Not reported.",
    disease_state = paste(
      "Untreated cytomegalovirus viraemia after allogeneic haematopoietic",
      "cell transplantation. CMV-seropositive recipients, or recipients of",
      "marrow from CMV-seropositive donors, who were viral-culture positive",
      "before day 80 post-transplant without tissue-invasive CMV disease."
    ),
    dose_range = "No dosing (placebo arm; untreated natural history until the trial endpoint).",
    regions = "United States (Fred Hutchinson Cancer Research Center).",
    notes = paste(
      "Placebo arm of the randomized controlled trial of ganciclovir for the",
      "early treatment of CMV after bone-marrow transplantation (Goodrich et",
      "al. 1993, reference 16). Frozen serum from 35 placebo recipients was",
      "re-assayed by quantitative CMV DNA PCR (limit of quantification 71.4",
      "IU/mL, limit of detection 35.7 IU/mL); 2 recipients with only",
      "undetectable loads were excluded, leaving 33 modelled episodes (median",
      "7 viral loads per recipient, range 3-14). On-treatment and",
      "post-treatment loads (for those who developed CMV disease and received",
      "open-label ganciclovir) were excluded. Fitted in Monolix (SAEM) with",
      "log-normal individual parameters and left-censoring of loads below the",
      "detection limit."
    )
  )

  ini({
    lkgrow_virus <- log(0.39)
    label("CMV turnover (net viral growth) rate rv (1/day)") # Table 1 (VE model 9.2): rv population value 0.39 1/day (RSE 6.7%)
    lkact_effector_virus <- log(1.1e-6)
    label("Composite effector response rate omegahat (effector proliferation x killing) ((IU/mL)^-1*day^-2)") # Table 1: omega population value 1.1 x 10^-6 (RSE 40.9%)
    lkdeath_effector <- log(0.014)
    label("Death rate of CMV-specific effector cells deltae (1/day)") # Table 1: deltaE population value 0.014 1/day (RSE 39.4%)
    lvirus0 <- log(14.7)
    label("Viral load at episode start V0 (IU/mL)") # Table 1: V0 population value 14.7 IU/mL (RSE 23.5%)

    cov_cmv_viremic_bl_virus0 <- 2.3
    label("Shift in log(V0) for subjects viraemic at transplant baseline (unitless)") # Table 1: chi_viremic = 2.3 (RSE 28.1%)

    # Table 1 'Standard deviation of the random effects sigma_theta': the
    # log-scale omega (SD), squared here for the nlmixr2 variance. The spread
    # is corroborated by the Table A8 individual estimates (e.g. V0 5.3-411,
    # omega 3.7e-9 to 1.6e-3).
    etalkgrow_virus ~ 0.1089 # Table 1: sigma_rv 0.33; 0.33^2
    etalkact_effector_virus ~ 16 # Table 1: sigma_omega 4.0; 4.0^2
    etalkdeath_effector ~ 1.69 # Table 1: sigma_deltaE 1.3; 1.3^2
    etalvirus0 ~ 0.7744 # Table 1: sigma_V0 0.88; 0.88^2

    addSd <- 0.43
    label("Additive residual SD on log10 viral load (log10 IU/mL)") # Table 1: CMV viral load measurement error sigma_v 0.43 (RSE 4.1%)
  })

  model({
    kgrow_virus <- exp(lkgrow_virus + etalkgrow_virus)
    kact_effector_virus <- exp(lkact_effector_virus + etalkact_effector_virus)
    kdeath_effector <- exp(lkdeath_effector + etalkdeath_effector)
    # Methods 2.8: V_i,0 = V0pop * exp(eta_i + chi_viremic) for subjects
    # viraemic at baseline, chi_viremic = 0 otherwise.
    virus0 <- exp(lvirus0 + cov_cmv_viremic_bl_virus0 * CMV_VIREMIC_BL + etalvirus0)

    # Equation (9), VE model 9.2: virus turns over at rv and is killed by the
    # effector pool; the rescaled effector pool proliferates in response to
    # virus (omegahat) and dies (deltae). E-hat(0) fixed at 0 (model 9.2).
    d/dt(virus) <- kgrow_virus * virus - effector * virus
    d/dt(effector) <- kact_effector_virus * virus - kdeath_effector * effector
    virus(0) <- virus0
    effector(0) <- 0

    log10_viral_load <- log10(virus)
    log10_viral_load ~ add(addSd)
  })
}
