Sturm_2021_oseltamivir_viralkinetics <- function() {
  description <- paste(
    "Target-cell-limited influenza viral-kinetics (drug-disease) model with",
    "oseltamivir inhibition of viral production in immunocompromised adults",
    "(Sturm 2021). Uninfected respiratory epithelial target cells",
    "(target_cells) are infected by free virus (virus) at second-order rate",
    "beta_inf; infected cells (infected_cells) produce virus at rate p and",
    "die at rate delta_clr; free virus is cleared at rate c_clr. Oseltamivir",
    "carboxylate (OC) inhibits viral production as p = pNT * (1 - INH) with",
    "INH = AUC / (AUC50 + AUC), where AUC is the individual steady-state OC",
    "AUC over one 12 h dosing interval. OC exposure enters through the",
    "AUC_OSELCARB covariate (0-24 h AUC, halved inside the model to the",
    "dosing-interval AUC of the paper) and is set to 0 outside the",
    "treatment window; no oseltamivir PK is modelled. Initial conditions",
    "4e8 target cells, 0 infected cells and 1 vp/mL free virus at the time",
    "of infection (time 0), which the paper places 36 h before symptom",
    "onset. The observed output viral_load (RT-PCR, vp/mL) carries a",
    "log-normal residual error."
  )
  reference <- paste(
    "Sturm S, Lemenuel-Diot A, Patel K, Gibiansky L, Bhardwaj R, Smith PF,",
    "Dang S, Zwanziger E, Nasmyth-Miller C, Ravva P. Pharmacologic effects of",
    "oseltamivir in immunocompromised adult patients as assessed by population",
    "PK/PD analysis and drug-disease modelling for dosing regimen optimization.",
    "Br J Clin Pharmacol. 2021;87(3):1359-1369. doi:10.1111/bcp.14523.",
    "PMID 32808306; PMCID PMC8246794."
  )
  vignette <- "Sturm_2021_oseltamivir"

  paper_specific_compartments <- c("target_cells", "infected_cells", "virus")

  units <- list(
    time = "day",
    dosing = "n/a (drug-disease model; oseltamivir carboxylate exposure enters as the AUC_OSELCARB covariate, not as a dose record)",
    concentration = "vp/mL (viral particles per mL of nasopharyngeal / throat swab, RT-PCR; viral_load)"
  )

  compartmentData <- list(
    target_cells = list(
      analyte = "uninfected respiratory epithelial target cells",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    infected_cells = list(
      analyte = "influenza-infected respiratory epithelial cells",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    virus = list(
      analyte = "free influenza virus",
      units = "vp/mL",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    AUC_OSELCARB = list(
      description = paste(
        "Steady-state area under the plasma concentration-time curve from 0 to 24 h",
        "of oseltamivir carboxylate (OC), the active metabolite of the prodrug",
        "oseltamivir. Per-subject value while on treatment; 0 before and after",
        "the treatment window."
      ),
      units = "ng*h/mL",
      type = "continuous",
      notes = paste(
        "Sturm 2021 drives the inhibition with the OC AUC 'within a dosing interval",
        "at steady state' (Methods, Disease model), i.e. AUC0-12 under twice-daily",
        "dosing, taken from post hoc estimates of the population PK model. The",
        "registered column is the 0-24 h AUC; at steady state under twice-daily",
        "dosing AUC0-24 = 2 * AUC0-12, so the model uses AUC_OSELCARB / 2 and the",
        "published AUC50 (202 ng*h/mL) keeps its 12 h basis. The paper applied the",
        "inhibition only during the treatment period (Methods: 'negated before and",
        "after the dosing period'), so supply AUC_OSELCARB = 0 on records outside",
        "the treatment window. Figure 3 used median OC AUC0-12 of 5,360 ng*h/mL",
        "(75 mg twice daily) and 10,550 ng*h/mL (150 mg twice daily), i.e.",
        "AUC_OSELCARB = 10,720 and 21,100.",
        "Reference as the source reports it: 0 ng*h/mL (no treatment)."
      ),
      source_name = "AUC (OC, dosing interval at steady state)"
    )
  )

  covariatesDataExcluded <- list(
    TRANSPLANT = list(
      description = "Transplant status (solid organ or stem cell)",
      units = "(binary)",
      type = "binary",
      notes = "Screened (Methods, Disease model); no clinically meaningful effect, not retained in the final (base) model."
    ),
    CONMED_CORTICOSTEROID = list(
      description = "Corticosteroid use",
      units = "(binary)",
      type = "binary",
      notes = "Screened; no clinically meaningful effect, not retained."
    ),
    VIRAL_STRAIN = list(
      description = "Influenza viral strain type",
      units = "(categorical)",
      type = "categorical",
      notes = "Screened; no clinically meaningful effect, not retained."
    ),
    VACCINATED = list(
      description = "Influenza vaccination status",
      units = "(binary)",
      type = "binary",
      notes = "Screened; no clinically meaningful effect, not retained."
    ),
    LYMPH = list(
      description = "Lymphocyte count",
      units = "10^9/L",
      type = "continuous",
      notes = "Screened; no clinically meaningful effect, not retained."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 156L,
    n_studies = 2L,
    age_range = "18-90 years",
    age_median = "47 years",
    weight_range = "39.5-140 kg",
    weight_median = "74.2 kg",
    sex_female_pct = 50,
    race_ethnicity = NULL,
    disease_state = paste(
      "Immunocompromised adults with laboratory-confirmed influenza A or B",
      "(50% transplant recipients: 17% stem cell, 33% kidney; one liver)."
    ),
    dose_range = paste(
      "Oseltamivir 75 or 150 mg twice daily orally for 10 days (NV20234,",
      "n = 150) or 100 / 200 mg iv every 12 h with optional oral switch",
      "(NV25118, n = 6)."
    ),
    regions = "Multinational (studies NV20234 and NV25118).",
    renal_function = "Median creatinine clearance 67.3 mL/min (range 27.7-156).",
    notes = paste(
      "Table 1, 'Disease modelling' column. 978 RT-PCR viral-load observations,",
      "526 (54%) below the limit of quantification (2.6 log10 vp/mL influenza A,",
      "3.0 log10 vp/mL influenza B). Time of infection assumed 36 h before",
      "symptom onset. Fitted in MONOLIX 2016R1 (SAEM)."
    )
  )

  ini({
    # Table 3 (base model; no covariates retained). Monolix log-normal
    # individual parameters, so each typical value is log-transformed here.
    lkinfect <- log(3.54e-5); label("Target-cell infection rate beta; (vp/mL)^-1 * day^-1 (not stated)") # Table 3: beta = 3.54 x 10^-5 (RSE 43%)
    lprod_virus <- log(0.069); label("Viral production rate per infected cell without drug, pNT; (vp/mL) * day^-1 (not stated)") # Table 3: pNT = 0.069 (RSE 19%)
    lkel_virus <- log(2.24); label("Free-virus clearance rate c (1/day)") # Table 3: c = 2.24 (RSE 9%)
    lkdeath_infected <- log(1.09); label("Infected-cell clearance rate delta (1/day)") # Table 3: delta = 1.09 (RSE 3%)
    lauc50 <- log(202); label("OC dosing-interval AUC giving half-maximal inhibition of viral production (ng*h/mL)") # Table 3: AUC50 = 202 (RSE 47%)

    # Between-subject variability. Table 3 reports Monolix omegas (SD of the
    # log-scale random effect) in a column labelled 'CV'; squared here to the
    # variances ini() takes.
    etalkinfect ~ 2.1904 # Table 3: BSV beta = 1.48 -> 1.48^2
    etalprod_virus ~ 1.69 # Table 3: BSV pNT = 1.30 -> 1.30^2
    etalkel_virus ~ 0.413449 # Table 3: BSV c = 0.643 -> 0.643^2
    etalkdeath_infected ~ 0.145161 # Table 3: BSV delta = 0.381 -> 0.381^2
    etalauc50 ~ 8.3521 # Table 3: BSV AUC50 = 2.89 -> 2.89^2

    expSd <- 0.967; label("Log-normal residual error on viral load (unitless)") # Table 3: sigma error, proportional error (log-additive) = 0.967
  })

  model({
    kinfect <- exp(lkinfect + etalkinfect)
    p_nt <- exp(lprod_virus + etalprod_virus)
    kel_virus <- exp(lkel_virus + etalkel_virus)
    kdeath_infected <- exp(lkdeath_infected + etalkdeath_infected)
    auc50 <- exp(lauc50 + etalauc50)

    # Methods, Disease model: INH = AUC / (AUC50 + AUC); p = pNT * (1 - INH).
    # AUC is the OC AUC over one 12 h dosing interval at steady state, i.e.
    # half the registered 0-24 h column; AUC_OSELCARB = 0 off treatment
    # gives INH = 0 and p = pNT.
    auc_tau <- AUC_OSELCARB / 2
    inh <- auc_tau / (auc50 + auc_tau)
    prod_virus <- p_nt * (1 - inh)

    d/dt(target_cells) <- -kinfect * target_cells * virus
    d/dt(infected_cells) <- kinfect * target_cells * virus - kdeath_infected * infected_cells
    d/dt(virus) <- prod_virus * infected_cells - kel_virus * virus

    # Methods, Disease model: 4 x 10^8 target cells, 0 infected cells and
    # 1 vp/mL free virus at the time of infection.
    target_cells(0) <- 4e8
    infected_cells(0) <- 0
    virus(0) <- 1

    viral_load <- virus
    viral_load ~ lnorm(expSd)
  })
}
