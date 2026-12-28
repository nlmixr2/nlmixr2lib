Ji_2022_gwn323_il2_exvivo <- function() {
  description <- paste(
    "Ex vivo (human peripheral blood mononuclear cells from healthy donors,",
    "SEB-stimulated). Direct-effect sigmoidal Emax population PD model",
    "relating applied ex vivo GWN323 concentration (CONC_GWN323_MGL, mg/L =",
    "ug/mL) to the interleukin-2 (IL-2) stimulation ratio (effect) relative to",
    "untreated SEB-stimulated PBMCs (Monolix 2021R1; Ji 2022 Table S7 and",
    "Figure 6). Log-normal IIV on Emax and EC50; additive residual error."
  )
  reference <- paste(
    "Ji Y, Knee D, Chen X, Dang A, Mataraza J, Wolf B, Sy SKB.",
    "Model-informed drug development for immuno-oncology agonistic anti-GITR",
    "antibody GWN323: Dose selection based on MABEL and biologically active",
    "dose. Clin Transl Sci. 2022;15(9):2218-2229. doi:10.1111/cts.13355.",
    "Ex vivo IL-2 stimulation PD parameters from Supporting Information",
    "Table S7; assay protocol from Methods ('Clinical study and PK/PD",
    "evaluations'); exposure-response curve and donor profiles in Figure 6",
    "and Figure S6.",
    sep = " "
  )
  vignette <- "Ji_2022_gwn323"
  units <- list(
    time          = "h",
    dosing        = "none (static ex-vivo concentration-response model driven by CONC_GWN323_MGL)",
    concentration = "unitless (observation effect is the IL-2 stimulation ratio; driving covariate CONC_GWN323_MGL in mg/L)"
  )
  dosing <- character(0)

  covariateData <- list(
    CONC_GWN323_MGL = list(
      description        = "Static ex-vivo GWN323 concentration spiked onto human PBMCs prior to SEB stimulation",
      units              = "mg/L",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Assayed in duplicate across nine 1:3 serial dilutions starting at 50 ug/mL (50 mg/L) plus untreated control (0 mg/L) for 1 h before 1 ng/mL SEB addition and 4-day incubation at 37 C (Methods). 1 mg/L = 1 ug/mL.",
      source_name        = "GWN323 concentration"
    )
  )

  population <- list(
    species        = "ex vivo (human PBMCs from healthy blood donors)",
    n_subjects     = NA_integer_,
    n_studies      = 1L,
    disease_state  = "healthy blood donors (ex-vivo SEB-stimulated PBMC target-engagement assay)",
    dose_range     = "Nine 1:3 serial dilutions of GWN323 starting at 50 ug/mL (50 mg/L), plus untreated SEB-alone control",
    notes          = paste(
      "Human PBMCs from healthy donors were incubated in duplicate with GWN323",
      "for 1 h before 1 ng/mL SEB was added and cultured for 4 days at 37 C.",
      "Supernatants were diluted 1:5 and assayed by human IL-2 MSD VPLEX ELISA",
      "(LLOQ 4 pg/mL). Stimulation ratio = IL-2(GWN323 + SEB) / IL-2(SEB alone).",
      "Exact donor count is not stated in text (10-12 individual donor curves",
      "appear in Figure 6). Fitted in Monolix 2021R1 (Table S7); no covariates",
      "were evaluated."
    )
  )

  ini({
    # Sigmoidal Emax PD parameters (Table S7, Monolix 2021R1).
    le0   <- log(1.15); label("Baseline IL-2 stimulation ratio without GWN323 E0 (unitless)") # Table S7: E0 = 1.15 +/- 0.12 (RSE 10%)
    lemax <- log(3.05); label("Maximum IL-2 stimulation ratio increment Emax (unitless)") # Table S7: Emax = 3.05 +/- 1.14 (RSE 37.3%)
    lec50 <- log(5.97); label("GWN323 concentration producing 50% maximum IL-2 stimulation EC50 (mg/L)") # Table S7: EC50 = 5.97 +/- 4.92 mg/L (RSE 82.5%)
    hill  <- 0.56;      label("Hill sigmoidicity coefficient gamma (unitless)") # Table S7 (Monolix natural-scale gamma): 0.56 +/- 0.015 (RSE 2.59%)

    # Inter-individual (between-donor) variability (Table S7, Monolix log-scale
    # SD omega; variances = omega^2). Only Emax and EC50 carry BSV (Methods).
    etalemax ~ 1.27^2 # Table S7: Emax omega = 1.27 +/- 0.27 (RSE 21.3%)
    etalec50 ~ 1.34^2 # Table S7: EC50 omega = 1.34 +/- 0.54 (RSE 40.8%)

    # Additive residual error (Table S7).
    addSd <- 0.51; label("Additive residual error on IL-2 stimulation ratio (unitless)") # Table S7: Additive SD = 0.51 +/- 0.039 (RSE 7.74%)
  })

  model({
    e0   <- exp(le0)
    emax <- exp(lemax + etalemax)
    ec50 <- exp(lec50 + etalec50)

    # Direct-effect sigmoidal Emax model (Methods and Table S7):
    # effect (IL-2 stimulation ratio) = E0 + Emax * C^gamma / (EC50^gamma + C^gamma).
    effect <- e0 + emax * CONC_GWN323_MGL^hill / (ec50^hill + CONC_GWN323_MGL^hill)
    effect ~ add(addSd)
  })
}
