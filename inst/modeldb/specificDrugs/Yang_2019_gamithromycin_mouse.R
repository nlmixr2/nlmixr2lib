Yang_2019_gamithromycin_mouse <- function() {
  description <- paste(
    "Preclinical (mouse, neutropenic female ICR; Pasteurella multocida",
    "lung infection). Inhibitory effect Imax PK/PD-index model of Yang 2019",
    "relating the 24 h change in lung P. multocida NM-5-7 burden to the",
    "free-drug plasma fAUC0-24/MIC in a 16-regimen subcutaneous",
    "dose-fractionation study (1, 3, 6, and 9 mg/kg every 6, 8, 12, or 24 h;",
    "total daily dose 1-36 mg/kg/24 h; Table 4 and Figure 3, R^2 = 0.9624).",
    "E = E0 - Imax * X / (IC50 + X) (Methods, PK/PD Integration and Modeling)",
    "with E0 = 3.38 log10 CFU/lung, Imax = 8.81 log10 CFU/lung, and",
    "IC50 = 91.25 h (Hill coefficient fixed to 1 by model form); dlog10cfu is",
    "the signed 24 h change from the start of treatment (positive = net",
    "growth, negative = net kill) and log_cfu adds it to the mean baseline",
    "lung burden of 6.12 log10 CFU/lung. Inverting the curve at E = 0, -1,",
    "-2, and -3 gives fAUC0-24/MIC = 56.80, 90.22, 143.13, and 239.58 h",
    "against the Table 4 targets 56.77, 90.18, 143.06, and 239.44 h (within",
    "0.06%, reflecting two-decimal rounding of the printed parameters). There",
    "is no PK component: Yang 2019 analysed unbound plasma concentrations",
    "non-compartmentally in WinNonlin 5.2.1 (Table 3) and printed no",
    "compartmental PK model, so exposure enters as the covariates",
    "AUC_GAMITHROMYCIN (TOTAL plasma AUC0-24 of the daily regimen) and MIC,",
    "and the model multiplies by the measured murine plasma unbound fraction",
    "fu = 0.728 (mean protein binding 27.2%, Table 2) to form fAUC0-24/MIC.",
    "The paper also evaluated fCmax/MIC (Figure 4, R^2 = 0.9424) and %T > MIC",
    "(R^2 = 0.8725) but printed parameter estimates only for fAUC0-24/MIC.",
    "No between-animal variability or residual error magnitude was reported,",
    "so there are no eta parameters and addSd is held at 0 for typical-value",
    "simulation."
  )
  reference <- paste(
    "Yang Q, Liu X, Zhang C, Yong K, Clifton AC, Ding H, Liu Y. (2019).",
    "Pharmacokinetics and Pharmacodynamics of Gamithromycin Treatment of",
    "Pasteurella multocida in a Murine Lung Infection Model.",
    "Front Pharmacol 10:1090.",
    "doi:10.3389/fphar.2019.01090. PMID: 31680940. PMCID: PMC6798029.",
    "Model equation: Materials and Methods, 'PK/PD Integration and Modeling'.",
    "Parameter estimates: Table 4. Fitted curve: Figure 3.",
    "Protein binding: Table 2. Non-compartmental plasma PK: Table 3.",
    sep = " "
  )
  vignette <- "Yang_2019_gamithromycin_mouse"
  units <- list(
    time = "h",
    dosing = "none (gamithromycin exposure is supplied as covariates)",
    concentration = "log10 CFU per lung (log_cfu, dlog10cfu)"
  )

  covariateData <- list(
    AUC_GAMITHROMYCIN = list(
      description = "TOTAL gamithromycin plasma AUC over 0-24 h of the daily regimen in the mouse, the numerator of the fAUC0-24/MIC PK/PD index before the unbound-fraction correction",
      units = "ug*h/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Yang 2019 Table 3 reports single-dose UNBOUND plasma fAUC0-24 as 0.86, 2.37, 6.33, and 8.42 ug*h/mL after 1, 3, 6, and 9 mg/kg subcutaneously (calculated with 27.2% plasma protein binding, Table 2), corresponding to TOTAL plasma AUC0-24 of 1.18, 3.26, 8.70, and 11.57 ug*h/mL. The model multiplies AUC_GAMITHROMYCIN by fu = 0.728 to form the free AUC of fAUC0-24/MIC. Equivalent to mg*h/L. Set to 0 for untreated controls so the inhibitory term vanishes and the prediction reduces to e0.",
      source_name = "f AUC0-24 (Yang 2019 Table 3; divided by fu = 0.728 from Table 2 to recover total plasma AUC0-24)"
    ),
    MIC = list(
      description = "Gamithromycin MIC against the challenge Pasteurella multocida isolate in mouse serum by CLSI broth microdilution",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Yang 2019 Table 1: 0.15 ug/mL in mouse serum for P. multocida NM-5-7, the challenge strain used for the in vivo dose-fractionation study (0.5 ug/mL in MHB; 0.0313 ug/mL in adult bovine serum). Six clinical isolates NU01-NU06 had mouse-serum MIC 0.075-0.15 ug/mL (average 0.107 ug/mL). Equivalent to mg/L. Must be positive.",
      source_name = "MIC (Yang 2019 Table 1, Mouse serum column; Abstract)"
    )
  )

  population <- list(
    species = "mouse (ICR, female, neutropenic)",
    n_subjects = 54L,
    n_studies = 1L,
    age_range = "6 weeks",
    weight_range = "33-37 g",
    sex_female_pct = 100,
    organism = paste(
      "Pasteurella multocida NM-5-7 (cattle hemorrhagic septicemia isolate",
      "from Inner Mongolia, China; identified by MALDI-TOF MS); gamithromycin",
      "MIC 0.15 ug/mL in mouse serum, 0.5 ug/mL in MHB, and 0.0313 ug/mL in",
      "adult bovine serum (Table 1). Six clinical strains NU01-NU06 had",
      "mouse-serum MIC 0.075-0.15 ug/mL (mean 0.107 ug/mL)"
    ),
    disease_state = paste(
      "Neutropenic (cyclophosphamide 150 mg/kg IP daily for 4 days plus",
      "100 mg/kg on day 5; neutrophil count < 100/mm^3) SPF female ICR mice",
      "with P. multocida lung infection by intratracheal delivery of 50 uL of",
      "approximately 8 log10 CFU/mL; treatment started about 3 h after",
      "inoculation (6.12 +/- 0.08 log10 CFU/lung) and lungs were harvested",
      "24 h after the start of treatment"
    ),
    dose_range = paste(
      "Dose fractionation PD study: 1, 3, 6, and 9 mg/kg subcutaneously",
      "every 6, 8, 12, or 24 h over 24 h (16 regimens, total daily dose",
      "1-36 mg/kg/24 h; n = 3 mice per regimen plus n = 3 untreated controls",
      "at 0 h and n = 3 at 24 h). Single-dose PK study: 1, 3, 6, and 9 mg/kg",
      "subcutaneously (n = 5 per time point across 12 times from 0.083 to",
      "24 h; 3-4 retro-orbital blood samples per mouse)"
    ),
    regions = "China (Northeast Agricultural University, Harbin; South China Agricultural University, Guangzhou)",
    notes = paste(
      "n_subjects = 54 is the PD cohort (48 treated + 6 untreated controls);",
      "the separate sparse-sampled PK cohort total mouse count is not stated.",
      "Plasma protein binding by ultrafiltration across 0.01-4 ug/mL in three",
      "lots was 27.2 +/- 1.8% (Table 2; fu = 0.728). Untreated controls grew",
      "from 6.12 +/- 0.08 to 8.91 +/- 0.03 log10 CFU/lung over 24 h; the",
      "maximum observed reduction across treated regimens was 2.33 +/- 0.05",
      "log10 CFU/lung (9 mg/kg q6h, Figures 2 and 3). Nonlinear regression in",
      "WinNonlin 5.2.1 gave R^2 = 0.9624 for fAUC0-24/MIC, 0.9424 for",
      "fCmax/MIC (Figure 4), and 0.8725 for %T > MIC (Discussion); parameter",
      "estimates were printed only for fAUC0-24/MIC (Table 4)."
    )
  )

  ini({
    # Yang 2019 Methods, PK/PD Integration and Modeling:
    #   E = E0 - Imax * X / (IC50 + X)
    # where E is the signed 24 h change in lung bacterial burden (log10
    # CFU/lung) and X = fAUC0-24 / MIC (h). E0 is a signed log10 change and
    # stays on the natural scale; Imax (maximal reduction magnitude) and IC50
    # are strictly positive and carried on the log scale.
    e0 <- 3.38
    label("Change in lung P. multocida burden over 24 h at zero exposure, E0 (log10 CFU)") # Table 4, row 'E 0 (log10 CFU/lung)' = 3.38
    limax <- log(8.81)
    label("Maximal drug-induced reduction in lung burden over 24 h, Imax (log10 CFU)") # Table 4, row 'I max (log10 CFU/lung)' = 8.81
    lic50 <- log(91.25)
    label("fAUC0-24/MIC producing 50% of maximal inhibition, IC50 (h)") # Table 4, row 'IC 50 (h)' = 91.25

    # Measured plasma unbound fraction in ICR mice (1 - 0.272 = 0.728).
    fu <- fixed(0.728)
    label("Unbound fraction of gamithromycin in mouse plasma (fraction)") # Table 2 and Results: mean plasma protein binding 27.2 +/- 1.8%, so fu = 1 - 0.272

    # Lung burden at the start of treatment (0 h), a measured design input.
    log10_cfu0 <- fixed(6.12)
    label("Lung P. multocida NM-5-7 burden at the start of treatment; per lung (log10 CFU)") # Results, PK/PD Integration and Modeling: 6.12 +/- 0.08 log10 CFU/lung approximately 3 h after inoculation

    addSd <- fixed(0)
    label("Additive residual SD on log_cfu; per lung; not reported by source (log10 CFU)") # Table 4 reports R^2 = 0.9624 only, no residual SD
  })

  model({
    imax <- exp(limax)
    ic50 <- exp(lic50)

    # Free-drug plasma AUC0-24 divided by the isolate MIC (h).
    pkpd_index <- fu * AUC_GAMITHROMYCIN / MIC

    # Signed change in lung burden over 24 h of treatment: equals e0 at zero
    # exposure and approaches e0 - imax (-5.43 log10 CFU/lung) at saturating
    # exposure.
    dlog10cfu <- e0 - imax * pkpd_index / (ic50 + pkpd_index)
    log_cfu <- log10_cfu0 + dlog10cfu
    log_cfu ~ add(addSd)
  })
}
