FDA_2019_glucagon_dr <- function() {
  description <- paste(
    "Static sigmoid-Emax dose-response model for nasal glucagon (BAQSIMI) in",
    "adults, fitted by the sponsor (Eli Lilly) across five adult studies and",
    "reviewed by FDA in the NDA 210134 pediatric clinical pharmacology review.",
    "The change from baseline blood glucose at 30 minutes post-dose is an Emax",
    "function of the administered nasal glucagon dose (mg), with a linear",
    "baseline-glucose effect on the maximum response. No ODE: the dose is supplied",
    "as a covariate and the response is algebraic.",
    sep = " "
  )
  reference <- paste(
    "US Food and Drug Administration, Center for Drug Evaluation and Research.",
    "Pediatric Clinical Pharmacology Review, NDA 210134 ORIG-1 (glucagon nasal",
    "powder, BAQSIMI; Eli Lilly and Company). Decision date 2019-07-24.",
    "Reference ID 4468267. Section 4.3, Table 10.",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/480_210134%20glucagon%20clinpharm%20prea.pdf",
    sep = " "
  )
  vignette <- "FDA_2019_glucagon"
  units <- list(
    time = "h",
    dosing = "mg (single nasal glucagon dose, supplied as the DOSE covariate)",
    concentration = "mg/dL"
  )

  covariateData <- list(
    DOSE = list(
      description = "Administered single nasal glucagon dose.",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Use case (b) of the DOSE register entry: the dose level drives the",
        "sigmoid-Emax response directly (Emax * DOSE^Hill / (ED50^Hill +",
        "DOSE^Hill)). Studied doses 1, 2, 3 and 6 mg (Tables 11-12). Time-fixed",
        "per subject / dose group."
      ),
      source_name = "NG dose (mg)"
    ),
    GLU_BL = list(
      description = "Baseline (pre-dose) blood glucose, measured immediately before glucagon dosing (typically after insulin-induced hypoglycaemia).",
      units = "mg/dL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Linear covariate on the maximum response Emax, centred at 57.6 mg/dL",
        "(Table 10 'Emax = 81.0 * (1 - 0.00308 * (baseline glucose - 57.6))').",
        "Lower baseline glucose gives a larger glucose rise. Evaluated across",
        "30-60 mg/dL (Tables 11-12). Baseline value."
      ),
      source_name = "baseline glucose"
    )
  )

  population <- list(
    species = "human",
    n_studies = 5L,
    age_range = "adult",
    disease_state = "type 1 and type 2 diabetes mellitus (and healthy adults in dose-selection study IGBD)",
    dose_range = "1-6 mg nasal glucagon",
    notes = paste(
      "Five adult studies in the dose-response analysis: IGBA, IGBC, IGBD, IGBG,",
      "IGBI (Table 10 source). Response variable is the change from baseline blood",
      "glucose at 30 minutes post-dose. Subject count not tabulated in the review."
    )
  )

  ini({
    emax <- 81.0
    label("Maximum change from baseline glucose at 30 min, reference baseline glucose (mg/dL)") # Table 10 'Parameter for Emax (mg/dL)' = 81.0 (90% CI 75.8-85.9)
    cov_glu_bl_emax <- -0.00308
    label("Linear coefficient of baseline glucose (centred 57.6) on Emax (dL/mg)") # Table 10 'Parameter for baseline glucose covariate (1/(mg/dL))' = -0.00308 (-0.00405 to -0.00216)
    led50 <- log(1.29)
    label("Nasal glucagon dose giving 50% of the maximum glucose response ED50 (mg)") # Table 10 'Parameter for ED50 (mg)' = 1.29 (1.07-1.52)
    hill <- 2.25
    label("Hill coefficient of the dose-response (unitless)") # Table 10 'Parameter for Hill' = 2.25 (1.96-2.83)

    etaemax ~ 697.2768 # Table 10 IIV on Emax = 32.6% (additive normal; (81.0 * 0.326)^2, matches Tables 11-12 within 0.7 pp)

    addSd <- 15.0
    label("Additive residual error on the glucose change (mg/dL)") # Table 10 'Residual Error (additive) (mg/dL)' = 15.0 (13.0-16.6)
  })
  model({
    # Individual maximum response: baseline-glucose-adjusted typical Emax plus an
    # additive-normal between-subject deviation (Table 10; the additive form
    # reproduces the Tables 11-12 success probabilities most closely).
    emax_i <- emax * (1 + cov_glu_bl_emax * (GLU_BL - 57.6)) + etaemax
    ed50 <- exp(led50)

    # Static sigmoid-Emax dose-response for the 30-minute glucose increment.
    glucosecfb <- emax_i * DOSE^hill / (ed50^hill + DOSE^hill)
    glucosecfb ~ add(addSd)
  })
}
