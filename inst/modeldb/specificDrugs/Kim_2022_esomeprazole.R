Kim_2022_esomeprazole <- function() {
  description <- paste0(
    "Indirect-response gastric-pH PD model for oral esomeprazole (the ",
    "proton-pump-inhibitor reference drug) in healthy adults (Kim et al. ",
    "2022, esomeprazole PK-PD model). PD only: the unbound plasma ",
    "esomeprazole concentration is supplied as the time-varying covariate ",
    "CONC_ESOMEPRAZOLE_UNBOUND_UM (umol/L), because the source PK is a Simcyp ",
    "whole-body PBPK model built from the vendor reference compound file and ",
    "is not reproducible from the publication. The unbound concentration ",
    "inhibits the zero-order production kin of pOH (negative log hydroxide ",
    "molarity) in a simple-Emax indirect-response model; intragastric pH is ",
    "14 - pOH (pH + pOH = 14). kin, kout and IC50 were fitted and Imax was ",
    "fixed at 0.5. Deterministic: no inter-individual variance or ",
    "residual-error model was reported for the PD parameters."
  )
  reference <- paste0(
    "Kim MS, Lee N, Lee A, Chae YJ, Chung SJ, Lee KR. Model-Based Prediction ",
    "of Acid Suppression and Proposal of a New Dosing Regimen of Fexuprazan ",
    "in Humans. Pharmaceuticals (Basel). 2022;15(6):709. doi:10.3390/ph15060709"
  )
  vignette <- "Kim_2022_fexuprazan"
  units <- list(
    time = "h",
    dosing = "umol/L (driver supplied via CONC_ESOMEPRAZOLE_UNBOUND_UM; the model has no dosing compartment)",
    concentration = "umol/L"
  )

  # pOH is the indirect-response gastric-pOH turnover pool, not a drug state.
  paper_specific_compartments <- c("pOH")

  compartmentData <- list(
    pOH = list(
      analyte = "hydroxide ion level pOH = -log10[OH-] of gastric juice",
      units = "pOH units",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    CONC_ESOMEPRAZOLE_UNBOUND_UM = list(
      description = "Time-varying unbound plasma esomeprazole concentration driving the inhibition of pOH production",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Supplied externally per observation record. The source esomeprazole ",
        "PK is a Simcyp whole-body PBPK model (Korean healthy virtual ",
        "population, 40 mg QD) and is not reproducible from the publication, ",
        "so the user supplies the unbound-concentration trajectory. 0 outside ",
        "the esomeprazole-exposure window. See the vignette for a crude ",
        "one-compartment placeholder built from the literature CL/F and Cmax."
      ),
      source_name = "unbound plasma esomeprazole concentration (Kim 2022 Results 3.2, Figure 1E)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 100L,
    n_studies = 1L,
    age_range = "20-50 years (Simcyp virtual population)",
    weight_range = NULL,
    sex_female_pct = 50,
    race_ethnicity = "Korean healthy virtual population (Simcyp repository); observed pH digitised from a Korean cohort (Sunwoo 2018).",
    disease_state = "Healthy volunteers (virtual)",
    dose_range = "40 mg once daily orally (PD observations); the PD parameters were fitted to 40 mg QD gastric-pH data.",
    regions = "Republic of Korea (virtual population and observed pH)",
    notes = paste0(
      "The esomeprazole plasma concentration distribution was simulated for ",
      "100 virtual individuals (five male and five female fasted subjects in ",
      "ten virtual trials, aged 20-50) in Simcyp (Methods 2.1.3). The ",
      "gastric-pH observations after 40 mg QD esomeprazole were digitised ",
      "from Sunwoo 2018 (Methods 2.3). No distribution was assumed for the PD ",
      "parameters (Methods 2.3)."
    )
  )

  ini({
    # ----------------------------------------------------------------
    # Indirect-response gastric-pH PD -- Results 3.2. 'simple Emax model'
    # (no Hill coefficient) and 'first order from SS' link in Simcyp.
    # pOH is the negative log hydroxide molarity; pH = 14 - pOH.
    # ----------------------------------------------------------------
    lkin <- log(2.25)
    label("Log zero-order pOH production rate kin (1/h)") # Results 3.2 'kin ... 2.25 pOH/h'
    lkout <- log(0.189)
    label("Log first-order pOH elimination rate kout (1/h)") # Results 3.2 'kout ... 0.189/h'
    imax <- fixed(0.5)
    label("Maximum fractional inhibition of kin, Imax (unitless)") # Results 3.2 'Imax was fixed as 0.5 (not fitted)'
    lic50 <- log(0.0388)
    label("Log unbound plasma esomeprazole IC50 (umol/L)") # Results 3.2 'IC50 ... 0.0388 uM'

    # ----------------------------------------------------------------
    # Residual error. The PD parameters carry no distribution (Methods
    # 2.3) and no residual-error model is reported; encoded as zero.
    # See the vignette Assumptions and deviations.
    # ----------------------------------------------------------------
    addSd <- fixed(0)
    label("Additive residual error on gastric pH; ZERO - not reported (unitless)")
  })

  model({
    kin <- exp(lkin)
    kout <- exp(lkout)
    ic50 <- exp(lic50)

    # Homeostasis: the drug-free steady-state pOH is kin / kout, so the
    # baseline pH is 14 - kin/kout (Results 3.2 fitted kout independently).
    poh_initial <- kin / kout

    # Unbound esomeprazole concentration (umol/L) supplied as a covariate.
    Cc_unbound <- CONC_ESOMEPRAZOLE_UNBOUND_UM

    # Indirect response on pOH with simple-Emax (gamma = 1) inhibition.
    d/dt(pOH) <- kin * (1 - imax * Cc_unbound / (ic50 + Cc_unbound)) - kout * pOH
    pOH(0) <- poh_initial

    # Intragastric pH (pH + pOH = 14).
    gastric_ph <- 14 - pOH
    gastric_ph ~ add(addSd)
  })
}
