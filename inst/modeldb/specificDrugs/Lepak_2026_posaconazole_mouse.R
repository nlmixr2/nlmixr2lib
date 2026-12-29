Lepak_2026_posaconazole_mouse <- function() {
  description <- paste(
    "Preclinical (mouse, neutropenic corticosteroid-immunosuppressed female",
    "ICR/Swiss; invasive pulmonary aspergillosis). Sigmoid Emax PK/PD-index",
    "model of Lepak 2026 relating the net change in lung Aspergillus fumigatus",
    "burden over 96 h of humanized posaconazole therapy to the free-drug",
    "plasma 96 h fAUC/MIC, fitted to the pooled dose-response data of eight",
    "clinical isolates (MIC 0.25-1 mg/L, 0.156-40 mg/kg/24 h by oral gavage;",
    "Figure 2B, R^2 = 0.84). effect is the change in log10 conidial",
    "equivalents per lung from the start of therapy (positive = net growth,",
    "the dashed stasis line at 0, negative = net kill). Lepak 2026 drew the",
    "fitted curve but did not print its parameters: e0 = 1.62, emax = -3.53",
    "log10 CE/lung, ec50 = 2.35 (free AUC/MIC) and the Hill coefficient",
    "gamma = 1.51 were obtained by the maintainers by digitising the Figure 2B",
    "curve and refitting the sigmoid Emax model to it (the fit crosses stasis",
    "at a free AUC/MIC of 1.41, matching the paper's independently reported",
    "median stasis target of 1.41, Table 2). There is no PK component:",
    "exposure enters as the covariates AUC_POSACONAZOLE (the 96 h TOTAL plasma",
    "AUC, mg*h/L) and MIC (mg/L), and the model forms the free index with the",
    "measured murine unbound fraction fu = 0.006 (99.4% bound). The human",
    "posaconazole population PK used for the clinical target-attainment",
    "simulations is the separate Iwasa et al. 2023 model (not developed here",
    "and not reproduced). No between-strain variability or residual error was",
    "reported, so the model is typical-value only and addSd is held at 0."
  )
  reference <- paste(
    "Lepak AJ, Mivsek M, VanScoy BD, Ambrose PG, Andes DR. (2026).",
    "Evaluation of an in vivo pulmonary aspergillosis model for triazole",
    "susceptibility breakpoint development. Antimicrob Agents Chemother.",
    "doi:10.1128/aac.01643-25. PMID: 41616263. PMCID: PMC12959153.",
    sep = " "
  )
  vignette <- "Lepak_2026_posaconazole_mouse"
  units <- list(
    time = "h",
    dosing = "none (posaconazole exposure is supplied as covariates)",
    concentration = "log10 conidial equivalents per lung (effect)"
  )

  covariateData <- list(
    AUC_POSACONAZOLE = list(
      description = "TOTAL posaconazole plasma AUC accumulated over the 96 h treatment course in the mouse, the numerator of the PK/PD index before the unbound-fraction correction",
      units = "mg*h/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Lepak 2026 Table 2 '96-h total drug plasma AUC' per static-dose regimen (39.85-279.55 mg*h/L across the eight isolates). The single-dose plasma AUC0-inf was linear over the first three dose levels and ranged 15.17-1448 mg*h/L over 2.5-160 mg/kg (Results; Figure 1); the humanized 300 mg/day delayed-release-tablet exposure corresponds to a mouse dose of 7 mg/kg/day (human AUC0-24 37.9 mg*h/L). The model multiplies by fu = 0.006 to form the free AUC. Set to 0 for untreated controls.",
      source_name = "96-h total drug plasma AUC (Lepak 2026 Table 2)"
    ),
    MIC = list(
      description = "Posaconazole MIC against the challenge Aspergillus fumigatus isolate by CLSI M38 broth microdilution",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Lepak 2026 Table 1: 0.25 mg/L (isolates 1070650, 1072954), 0.5 mg/L (1053216, 1072941) and 1 mg/L (1077395, 1100802, F16216, F13747), read as 100% inhibition at 48 h. Must be positive.",
      source_name = "Posaconazole MIC (Lepak 2026 Table 1)"
    )
  )

  population <- list(
    species = "mouse (ICR/Swiss, female, neutropenic + corticosteroid-immunosuppressed)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    age_range = "6 weeks",
    weight_range = "24-27 g",
    sex_female_pct = 100,
    organism = paste(
      "Aspergillus fumigatus: eight clinical isolates from the SENTRY",
      "surveillance collection; wild-type (1072954, 1072941) and Cyp51",
      "mutants A9T (1070650), I242V (1053216), TR34/L98H (1077395, 1100802,",
      "F16216) and G434C (F13747); posaconazole MIC 0.25-1 mg/L (Table 1)"
    ),
    disease_state = paste(
      "Neutropenic (cyclophosphamide 150 mg/kg s.c. on days -4, -1 and +3)",
      "and corticosteroid-immunosuppressed (cortisone acetate 250 mg/kg s.c.",
      "on day -1) mice with invasive pulmonary aspergillosis by intranasal",
      "aspiration of 50 uL of 1 x 10^7 conidia/mL; ceftazidime 50 mg/kg/day",
      "s.c. prophylaxis; treatment started 2 h after infection and lung",
      "burden measured by FKS1 qPCR after 96 h. Control lung growth over the",
      "96 h study 1.72-2.75 log10 CE/lung (Table 1)"
    ),
    dose_range = "Dose escalation: 0.156-40 mg/kg/24 h posaconazole by oral gavage once daily for 96 h (four mice per dose level)",
    regions = "United States (University of Wisconsin; isolates from a worldwide SENTRY collection, 2011-2022)",
    notes = paste(
      "Posaconazole plasma protein binding in mouse serum 99.4% over 1-25",
      "mg/L (Table S2), so fu = 0.006. Up to a 3-log10 reduction in lung",
      "burden was observed. The pooled Figure 2B fit had R^2 = 0.84. The",
      "median static dose was 4.40 mg/kg/24 h and the median 96 h stasis",
      "free AUC/MIC 1.41 (Table 2). The human 98.7% protein binding used in",
      "the clinical target-attainment simulation is a separate estimate; the",
      "murine fu = 0.006 is the one that forms this model's index."
    )
  )

  ini({
    # Lepak 2026 Figure 2B pooled sigmoid Emax PK/PD-index model, fitted to
    # the eight-isolate dose-response data as a function of the 96 h free-drug
    # plasma AUC/MIC. The paper reports only R^2 = 0.84 for this curve and
    # does not print its Emax, ED50 or slope (the figure legend names them but
    # the panel does not render them). The maintainers digitised the Figure 2B
    # curve (pixel tracker over free AUC/MIC 0.015-18) and least-squares fitted
    #   effect = e0 + (emax - e0) * X^gamma / (X^gamma + ec50^gamma)
    # to it (R^2 of the fit to the digitised curve 0.996). As an external
    # check, the fitted curve crosses stasis (effect = 0) at a free AUC/MIC of
    # 1.41, matching the paper's independently reported median stasis target
    # of 1.41 (Table 2).
    e0 <- 1.62
    label("Change in lung burden over 96 h at zero exposure, E0; per lung (log10 CE)") # digitised from Figure 2B (pooled fitted curve; parameters not printed)
    emax <- -3.53
    label("Change in lung burden over 96 h at saturating exposure, Emax; per lung (log10 CE)") # digitised from Figure 2B (pooled fitted curve; parameters not printed)
    lec50 <- log(2.35)
    label("Free AUC/MIC giving half the maximal effect, EC50 (unitless)") # digitised from Figure 2B (pooled fitted curve; parameters not printed)
    lhill <- log(1.51)
    label("Hill coefficient gamma of the free AUC/MIC effect curve (unitless)") # digitised from Figure 2B (pooled fitted curve; parameters not printed)

    fu <- fixed(0.006)
    label("Unbound fraction of posaconazole in mouse serum (unitless)") # Results, Pharmacokinetics: 99.4% bound, so fu = 1 - 0.994 (Table S2)

    addSd <- fixed(0)
    label("Additive residual SD on effect, per lung (log10 CE)") # not reported (Figure 2B gives R^2 = 0.84 only)
  })

  model({
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    # Free-drug plasma 96 h AUC divided by the MIC.
    pkpd_index <- fu * AUC_POSACONAZOLE / MIC

    # Change in log10 conidial equivalents per lung from the start of therapy;
    # positive = net growth, 0 = stasis, negative = net kill.
    effect <- e0 + (emax - e0) * pkpd_index^hill / (pkpd_index^hill + ec50^hill)
    effect ~ add(addSd)
  })
}
