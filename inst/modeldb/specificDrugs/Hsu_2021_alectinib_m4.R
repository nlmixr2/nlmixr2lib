Hsu_2021_alectinib_m4 <- function() {
  description <- paste0(
    "One-compartment population PK model for M4, the major active ",
    "metabolite of alectinib, fitted SEPARATELY from the parent in adults ",
    "with ALK-positive non-small cell lung cancer after failure of ",
    "crizotinib (Hsu 2021, phase I/II study NP28673, n = 138, alectinib ",
    "600 mg orally twice daily with food). The authors could not fit a joint ",
    "parent-metabolite model, so M4 is driven directly by the alectinib dose ",
    "converted to M4 mass by the molecular-weight ratio 456.6 / 482.6 (dose ",
    "alectinib in mg into depot; the model applies the conversion). ",
    "Sequential zero-order (duration D1formation) then first-order ",
    "(Kformation) formation input, first-order elimination, and body weight ",
    "on apparent clearance and volume with fixed allometric exponents 0.75 ",
    "and 1 referenced to 75 kg. Companion parent model Hsu_2021_alectinib; ",
    "landmark PFS Cox model Hsu_2021_alectinib_pfs."
  )
  reference <- paste(
    "Hsu JC, Jaminion F, Guerini E, Balas B, Bordogna W, Morcos PN, Frey N.",
    "Pharmacometric analyses of alectinib to facilitate approval of the",
    "optimal dose for the first-line treatment of anaplastic lymphoma",
    "kinase-positive non-small cell lung cancer.",
    "CPT Pharmacometrics Syst Pharmacol. 2021;10(11):1357-1370.",
    "doi:10.1002/psp4.12702.",
    "Parameter estimates are Supplement 2 Table S2 (NONMEM run RUN925).",
    sep = " "
  )
  vignette <- "Hsu_2021_alectinib"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric scaling of M4 CL/F (exponent 0.75, fixed) and V/F",
        "(exponent 1, fixed), Supplement 2 Table S2. The reference weight is",
        "not printed; 75 kg is read from the population-prediction line of",
        "Figure 1c and 1d (every pixel column of both panels back-solves to",
        "75.1 kg, interquartile range within 0.3 kg). Baseline value in the",
        "source analysis."
      ),
      source_name = "WT"
    )
  )

  paper_specific_parameters <- c("lk_m4_form")

  compartmentData <- list(
    depot = list(analyte = "M4", units = "mg", specimen = "administration site", verified = TRUE),
    central_m4 = list(analyte = "M4", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 138L,
    n_studies = 1L,
    n_observations = "2080 M4 plasma concentrations",
    age_range = "21-79 years (median 52)",
    weight_range = "41.0-122 kg (median 71.1)",
    sex_female_pct = 56,
    race_ethnicity = c(White = 67, Black = 1, Asian = 26, `American Indian` = 1, Other = 5),
    disease_state = "ALK-positive advanced non-small cell lung cancer that progressed on, or was intolerant to, crizotinib; 25% with CNS metastases at baseline; ECOG 0/1/2 in 32/59/9%",
    dose_range = "Alectinib 600 mg orally twice daily with food",
    regions = "Multinational (phase I/II study NP28673, NCT01801111)",
    notes = paste(
      "Demographics from Hsu 2021 Table 2 (NP28673 column); same patients",
      "and sampling as the parent model. The M4 model was then applied, with",
      "population parameters fixed, to 334 ALK-inhibitor-naive patients of",
      "J-ALEX, ALEX and ALESIA (Bayesian feedback, no re-estimation)."
    )
  )

  ini({
    # Hsu 2021 Supplement 2 Table S2, 'NONMEM parameter estimates for the
    # final PK model for M4'. Estimates were made in days; the table prints
    # the hour equivalents in parentheses, which are used here.
    lk_m4_form <- log(0.592); label("First-order M4 formation rate constant Kformation (1/h)") # Table S2 Kformation: 14.2 1/day (0.592 1/h), RSE 13.6%
    ld1_m4 <- log(5.02); label("Duration of the zero-order M4 formation input D1formation (h)") # Table S2 D1formation: 0.209 day (5.02 h), RSE 4.80%
    lcl_m4 <- log(217); label("Apparent M4 clearance CL/F at 75 kg (L/h)") # Table S2 CL/F: 5,205 L/day (217 L/h), RSE 3.10%
    lvc_m4 <- log(10093); label("Apparent M4 volume of distribution V/F at 75 kg (L)") # Table S2 V/F: 10,093 L, RSE 6.20%

    cov_wt_cl_m4 <- fixed(0.75); label("Allometric exponent of body weight on M4 CL/F (unitless)") # Table S2 'Effect of WT on CL/F' 0.75, footnote a: allometric coefficients fixed
    cov_wt_vc_m4 <- fixed(1); label("Allometric exponent of body weight on M4 V/F (unitless)") # Table S2 'Effect of WT on V/F' 1, footnote a: allometric coefficients fixed

    # Between-patient variability printed as CV%; converted with
    # omega^2 = log(1 + CV^2) because the table does not define its CV.
    # Correlation CL-V 0.475 gives the covariance r * sqrt(var_CL * var_V).
    # Table S2 lists no variability on D1formation.
    etalcl_m4 + etalvc_m4 ~ c(
      log(1 + 0.360^2),
      0.475 * sqrt(log(1 + 0.360^2) * log(1 + 0.589^2)),
      log(1 + 0.589^2)
    ) # Table S2 BPV CL/F 36.0 CV% (shrinkage 1.30%), V/F 58.9 CV% (12.1%), correlation CL-V 0.475
    etalk_m4_form ~ log(1 + 0.727^2) # Table S2 BPV Kformation 72.7 CV% (shrinkage 43.5%)

    addSd_m4 <- 10.9; label("Additive residual error SD for M4 (ng/mL)") # Table S2 sigma1 (additive) 10.9 ng/mL, RSE 11.1%; Results text 10.9 ng/mL
    propSd_m4 <- 0.159; label("Proportional residual error SD for M4 (fraction)") # Table S2 sigma2 (proportional) 15.9%, RSE 4.40%
  })

  model({
    k_m4_form <- exp(lk_m4_form + etalk_m4_form)
    d1_m4 <- exp(ld1_m4)
    cl_m4 <- exp(lcl_m4 + etalcl_m4) * (WT / 75)^cov_wt_cl_m4
    vc_m4 <- exp(lvc_m4 + etalvc_m4) * (WT / 75)^cov_wt_vc_m4

    kel_m4 <- cl_m4 / vc_m4

    d/dt(depot) <- -k_m4_form * depot
    d/dt(central_m4) <- k_m4_form * depot - kel_m4 * central_m4

    # Hsu 2021 Methods: 'The assumed oral dose of M4 was the dose of
    # alectinib adjusted by the difference in molecular weight'. Molecular
    # weights 482.6 (alectinib) and 456.6 g/mol (M4), Methods, exposure
    # definition. The alectinib dose in mg goes into depot and is converted
    # to M4 mass here.
    mw_alectinib <- 482.6
    mw_m4 <- 456.6
    f(depot) <- mw_m4 / mw_alectinib

    # Sequential zero-/first-order formation input: each dose enters the
    # depot at a constant rate over d1_m4 (dose records need rate = -2).
    dur(depot) <- d1_m4

    # Dose in mg and volume in L give mg/L; x 1000 gives ng/mL.
    Cc_m4 <- 1000 * central_m4 / vc_m4
    Cc_m4 ~ add(addSd_m4) + prop(propSd_m4)
  })
}
