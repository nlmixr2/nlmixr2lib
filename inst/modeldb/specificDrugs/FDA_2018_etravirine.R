FDA_2018_etravirine <- function() {
  description <- paste(
    "One-compartment population PK model for oral etravirine in HIV-1",
    "infected, antiretroviral-experienced children and adolescents aged 1.6",
    "to 18 years (pooled studies TMC125-C126, TMC125-C213 and IMPAACT P1090 /",
    "TMC125-C234), developed by the Applicant (Janssen) and reproduced by the",
    "FDA reviewer in the NDA 022187 S-024 pediatric clinical pharmacology",
    "review. Sequential absorption: zero-order input into the depot over D1",
    "after a lag time, then first-order absorption (KA). Allometric body",
    "weight scaling of CL/F (fixed exponent 0.75) and V/F (fixed exponent",
    "1) referenced to 70 kg; tablets dispersed in liquid have 63% of the",
    "bioavailability of tablets swallowed whole. Exponential IIV on CL/F,",
    "KA and F1, inter-occasion variability on F1, and additive residual",
    "error on log-transformed concentrations with separate magnitudes for",
    "rich and sparse samples."
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research (CDER), Office of Clinical Pharmacology. NDA 022187 SUPPL-24",
    "(Intelence, etravirine tablets 25, 100 and 200 mg; Janssen),",
    "Pediatric Clinical Pharmacology Review (BPCA), reviewers Qin Sun,",
    "Simbarashe P. Zvada, Luning Zhuang and Shirley K. Seo, signed",
    "2018-06-21; decision date 2018-07-16. Section 6 'Population",
    "Pharmacokinetic Analysis', Table 13 (p. 16) and the AUC equation",
    "(p. 16). URL:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/299_22187S24-etravirine-clinpharm-bpca.pdf"
  )
  vignette <- "FDA_2018_etravirine"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  dosing <- "depot"

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric scaling (WT/70)^0.75 on CL/F and (WT/70)^1 on V/F",
        "(Table 13 'Allometric exponent: WT on CL/F' = 0.75 fixed, 'WT on",
        "V/F' = 1 fixed). The 70 kg reference weight is printed in the AUC",
        "equation on p. 16, CL x (WT/70)^0.75. Pooled range 8.3-77.5 kg",
        "(Table 12)."
      ),
      source_name = "WT"
    ),
    FORM_ETRAVIRINE_DISPERSED = list(
      description = "1 = etravirine tablet(s) dispersed in liquid before intake; 0 = tablet(s) swallowed whole",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (tablet swallowed whole)",
      notes = paste(
        "Table 13 'Dispersed F1 relative to swallowed whole (%)' = 63. The",
        "AUC equation on p. 16 writes this as F1(FORM). Constant within a",
        "subject in the simulations of the validation article."
      ),
      source_name = "FORM"
    ),
    OCC = list(
      description = "Integer occasion index for the inter-occasion variability on F1",
      units = "(categorical)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Consumed by 'etaiov_lfdepot ~ ... | OCC' in ini(). Table 13",
        "'Interoccasion variability of parameters: F1 (%)' = 44.4. The review",
        "does not define an occasion; the rich-sampling visits and the sparse",
        "visits of Table 11 are the natural candidates. Needed in every event",
        "table."
      ),
      source_name = "OCC"
    ),
    SAMPLE_INTENSIVE = list(
      description = "1 = observation from a rich (intensive) sampling profile; 0 = sparse sample",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (sparse sampling)",
      notes = paste(
        "Table 13 'Additive residual error: Rich sampling' = 0.0348 and",
        "'Sparse sampling' = 0.19. Rich profiles: C126 (9 samples per",
        "occasion) and the P1090 rich visits (7 samples); sparse: C213 and",
        "the P1090 sparse visits (Table 11)."
      ),
      source_name = "rich vs sparse sampling"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Section 6 Methods: 'the only covariate evaluated was age given that",
        "body weight (WT) was included through allometric scaling', with",
        "f(AGE) = AGE^h / (nAGE^h + AGE^h). No age parameter appears in the",
        "final model (Table 13), so the effect was not retained."
      ),
      source_name = "AGE"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "etravirine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "etravirine", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 124L,
    n_studies = 3L,
    studies = paste(
      "TMC125-C126 (Phase 1, ages 6 to <18 years, rich sampling, 41",
      "subjects), TMC125-C213 (PIANO, Phase 2, ages 6 to <18 years, sparse",
      "sampling, 60 subjects) and IMPAACT P1090 / TMC125-C234 (Phase 1/2,",
      "ages 1 to <6 years, rich and sparse sampling, 23 subjects)."
    ),
    age_range = "1.6-18.0 years (mean 10.8, median 11.1)",
    weight_range = "8.3-77.5 kg (mean 35.2, median 33.0)",
    sex_female_pct = NA_real_,
    race_ethnicity = "Not reported in the review",
    disease_state = "HIV-1 infection, antiretroviral treatment-experienced children and adolescents",
    dose_range = paste(
      "75 to 200 mg twice daily by weight band (Table 11); P1090 final",
      "dosing 100 mg BID for 10 to <20 kg, 125 mg for 20 to <25 kg, 150 mg",
      "for 25 to <30 kg and 200 mg for >= 30 kg (Table 3), taken after a",
      "meal, swallowed whole or dispersed in liquid."
    ),
    regions = "Brazil, South Africa and the United States for P1090; not stated for C126 and C213",
    notes = paste(
      "Demographics from review Table 12 (Applicant's population PK report",
      "Table 3): 124 subjects and 980 observations (74 rich profiles, 396",
      "sparse samples). Table 11 lists 41 / 101 / 24 subjects with PK data",
      "for C126 / C213 / P1090, while Table 12 lists 41 / 60 / 23 in the",
      "analysis dataset. NONMEM 7.4.1, FOCE followed by IMP. Sex and race",
      "were not tabulated."
    )
  )

  ini({
    # Structural parameters -- review Table 13 (p. 16), 'Population Mean Estimate (RSE)'
    lcl <- log(61.6); label("Apparent clearance CL/F for a 70 kg patient (L/h)") # Table 13 'CL/F (L/h)' = 61.6 (RSE 5.60)
    lvc <- log(867); label("Apparent volume of distribution V/F for a 70 kg patient (L)") # Table 13 'V/F (L)' = 867 (RSE 19.9)
    lka <- log(1.2); label("First-order absorption rate constant KA (1/h)") # Table 13 'KA (h-1)' = 1.2 (RSE 41.3)
    ld1 <- log(2.29); label("Duration of zero-order input into the depot D1 (h)") # Table 13 'D1 (h)' = 2.29 (RSE 12.1)
    ltlag <- log(0.292); label("Absorption lag time TLAG (h)") # Table 13 'TLAG (h)' = 0.292 (RSE 41.4)
    lfdepot <- fixed(log(1)); label("Bioavailability F1 of tablets swallowed whole, reference (fraction)") # Reference F1 = 1; Dose and Regimen Selection 'assumed a bioavailability of 1'

    # Covariate effects -- review Table 13 (p. 16)
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of (WT/70) on CL/F (unitless)") # Table 13 'Allometric exponent: WT on CL/F' = 0.75 (fixed); WT/70 from the AUC equation p. 16
    cov_wt_vc <- fixed(1); label("Allometric exponent of (WT/70) on V/F (unitless)") # Table 13 'Allometric exponent: WT on V/F' = 1 (fixed)
    cov_form_dispersed_fdepot <- log(0.63); label("Log ratio of F1 for dispersed versus swallowed-whole tablets; exp = 0.63 (unitless)") # Table 13 'Dispersed F1 relative to swallowed whole (%)' = 63 (RSE 12.4)

    # Inter-individual variability -- Table 13 'Interindividual variability of parameters' (%),
    # converted as omega^2 = log(1 + CV^2)
    etalcl ~ 0.0940 # Table 13 'CL/F (%)' = 31.4; log(1 + 0.314^2) = 0.0940
    etalka ~ 0.9478 # Table 13 'KA (%)' = 125.7; log(1 + 1.257^2) = 0.9478
    etalfdepot ~ 0.1646 # Table 13 'F1 (%)' = 42.3; log(1 + 0.423^2) = 0.1646

    # Inter-occasion variability -- Table 13 'Interoccasion variability of parameters'
    etaiov_lfdepot ~ 0.1799 | OCC # Table 13 'F1 (%)' = 44.4; log(1 + 0.444^2) = 0.1799

    # Residual error -- Table 13 'Additive residual error' on log-transformed concentrations.
    # The printed values are variances (sigma^2): SD = sqrt(value).
    expSd_Cc_intensive <- sqrt(0.0348); label("Log-scale residual SD for rich-sampling observations (unitless)") # Table 13 'Rich sampling' = 0.0348 (RSE 15.8), a variance; SD = 0.1865
    expSd_Cc_sparse <- sqrt(0.19); label("Log-scale residual SD for sparse-sampling observations (unitless)") # Table 13 'Sparse sampling' = 0.19 (RSE 14.0), a variance; SD = 0.4359
  })

  model({
    # Individual parameters; allometric scaling referenced to 70 kg (AUC equation, p. 16)
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl
    vc <- exp(lvc) * (WT / 70)^cov_wt_vc
    ka <- exp(lka + etalka)
    d1 <- exp(ld1)
    tlag <- exp(ltlag)
    fdepot <- exp(lfdepot + cov_form_dispersed_fdepot * FORM_ETRAVIRINE_DISPERSED + etalfdepot + etaiov_lfdepot)

    kel <- cl / vc

    # Sequential absorption: after the lag, each dose enters the depot at a
    # constant rate over d1 (dose records carry rate = -2), then is absorbed
    # into central by first-order kinetics.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    alag(depot) <- tlag
    dur(depot) <- d1
    f(depot) <- fdepot

    # mg / L x 1000 = ng/mL
    Cc <- 1000 * central / vc

    expSd <- expSd_Cc_intensive * SAMPLE_INTENSIVE + expSd_Cc_sparse * (1 - SAMPLE_INTENSIVE)
    Cc ~ lnorm(expSd)
  })
}
