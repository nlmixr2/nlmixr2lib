Bauer_2021_cgm097 <- function() {
  description <- paste0(
    "Population pharmacokinetic model of oral CGM097 (an HDM2 / p53 ",
    "inhibitor) in 46 patients with advanced solid tumours in the ",
    "first-in-human phase I study CGM097X2101 (NCT01760525; Bauer 2021). ",
    "Two-compartment disposition with a lagged first-order absorption and ",
    "linear elimination, with a power effect of body weight on the ",
    "apparent central volume. This is the pharmacokinetic driver for the ",
    "companion thrombocytopenia (Bauer_2021_cgm097_platelet) and GDF-15 ",
    "biomarker (Bauer_2021_cgm097_gdf15) PK-PD models."
  )
  reference <- paste(
    "Bauer S, Demetri GD, Halilovic E, Dummer R, Meille C, Tan DSW,",
    "Guerreiro N, Jullion A, Ferretti S, Jeay S, Van Bree L, Hourcade-Potelleret F,",
    "Wuerthner JU, Fabre C, Cassier PA.",
    "Pharmacokinetic-pharmacodynamic guided optimisation of dose and schedule",
    "of CGM097, an HDM2 inhibitor, in preclinical and clinical studies.",
    "Br J Cancer. 2021;125(5):687-698. doi:10.1038/s41416-021-01444-4.",
    "Model equations in Supplementary Data; parameter estimates in",
    "Supplementary Table S2 (PK rows).",
    sep = " "
  )
  vignette <- "Bauer_2021_cgm097"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ng/mL"
  )

  compartmentData <- list(
    depot = list(analyte = "CGM097", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "CGM097", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "CGM097", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Only covariate retained in the final model: a power effect on the",
        "apparent central volume V1/F (Supplementary Table S2, 'beta V_tBWkg'",
        "= 1.12). The reference weight is not reported in the paper; the",
        "standard 70 kg is assumed here (see vignette Assumptions and",
        "deviations)."
      ),
      source_name = "WT"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 46L,
    n_studies = 1L,
    age_range = "mean 53.6 years (SD 10.33), 82.4% < 65 years (Table 1, all 51 enrolled patients)",
    sex_female_pct = 56.9,
    disease_state = paste(
      "Locally advanced or metastatic solid tumours (melanoma, colorectal,",
      "soft-tissue sarcoma, osteosarcoma, renal cell carcinoma and others)",
      "with TP53 wild-type status"
    ),
    dose_range = paste(
      "CGM097 10-400 mg orally three times weekly continuously (regimen 1)",
      "or 300-700 mg three times weekly 2 weeks on / 1 week off (regimen 3)"
    ),
    regions = "Five centres across five countries",
    notes = paste(
      "Modelling dataset: 924 plasma PK observations from 46 patients (data",
      "cutoff January 2016). Assay lower limit of quantification ~1 ng/mL.",
      "See Bauer 2021 'Pharmacokinetic and pharmacodynamic modelling' and",
      "Table 1."
    )
  )

  ini({
    # Two-compartment, lagged first-order absorption, linear elimination.
    # Supplementary Table S2, PK rows.
    #
    # TEXT-VS-TABLE CONFLICT. The Results prose quotes Vc/F = 67 L,
    # ka = 1.42 /h and Tlag = 0.39 h, but Supplementary Table S2 (the
    # model-derived estimate table carrying RSE% and IIV) reports
    # V1/F = 92.6, ka = 2.05, Tlag = 0.383. The table is the final-model
    # source, so its values are used here; CL/F agrees (1.62 L/h). See
    # vignette Assumptions and deviations.
    lka <- log(2.05); label("First-order absorption rate constant (1/h)") # Table S2 PK: Ka 2.05 (RSE 17%)
    ltlag <- log(0.383); label("Absorption lag time (h)") # Table S2 PK: Tlag 0.383 (RSE 4%)
    lvc <- log(92.6); label("Apparent central volume of distribution (L)") # Table S2 PK: V1/F 92.6 (RSE 6%)
    cov_wt_vc <- 1.12; label("Power exponent on (WT / 70) for central volume (unitless)") # Table S2 PK: beta V_tBWkg 1.12 (RSE 20%)
    lcl <- log(1.62); label("Apparent clearance (L/h)") # Table S2 PK: CL/F 1.62 (RSE 10%)
    lq <- log(2.81); label("Apparent inter-compartmental clearance (L/h)") # Table S2 PK: Q/F 2.81 (RSE 31%)
    lvp <- log(7.11); label("Apparent peripheral volume of distribution (L)") # Table S2 PK: V2/F 7.11 (RSE 50%)

    # IIV reported as CV%; variance = log(1 + CV^2).
    etalka ~ 0.680295 # Table S2 PK: IIV Ka 98.7% CV; log(1 + 0.987^2)
    etaltlag ~ 0.046889 # Table S2 PK: IIV Tlag 21.9% CV; log(1 + 0.219^2)
    etalvc ~ 0.107599 # Table S2 PK: IIV V1/F 33.7% CV; log(1 + 0.337^2)
    etalcl ~ 0.370888 # Table S2 PK: IIV CL/F 67% CV; log(1 + 0.67^2)
    etalq ~ 0.223144 # Table S2 PK: IIV Q/F 50% CV; log(1 + 0.5^2)
    etalvp ~ 1.609438 # Table S2 PK: IIV V2/F 200% CV; log(1 + 2^2)

    addSd <- fixed(1); label("Additive residual error on CGM097 plasma concentration (ng/mL)") # Table S2 PK: sigma_add 1 (fixed)
    propSd <- 0.389; label("Proportional residual error on CGM097 plasma concentration (fraction)") # Table S2 PK: sigma_prop 0.389 (RSE 3%)
  })

  model({
    ka <- exp(lka + etalka)
    tlag <- exp(ltlag + etaltlag)
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    cl <- exp(lcl + etalcl)
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    alag(depot) <- tlag

    # CGM097 plasma concentration (ng/mL): dose mg, V1 L -> mg/L = ug/mL;
    # x 1000 converts ug/mL to ng/mL to match the assay units.
    Cc <- central / vc * 1000
    Cc ~ add(addSd) + prop(propSd)
  })
}
