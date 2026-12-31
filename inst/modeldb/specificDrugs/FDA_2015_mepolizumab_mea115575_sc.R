FDA_2015_mepolizumab_mea115575_sc <- function() {
  description <- paste(
    "Two-compartment population PK model with first-order absorption for",
    "subcutaneous mepolizumab (100 mg SC every 4 weeks) in oral",
    "corticosteroid-dependent adults and adolescents with severe eosinophilic",
    "asthma from Phase 3 Study MEA115575 (SIRIUS; n = 69, 202 plasma",
    "concentrations), with fixed micro-constant distribution (K23, K32 carried",
    "from Study MEA114092 IV), allometric body-weight scaling on CL/F and",
    "Vc/F, and inter-individual variability on CL/F; residual error and any",
    "additional IIV terms were not printed in the review (FDA BLA 125526",
    "ORIG-1 Clinical Pharmacology Review, 2015; sponsor GlaxoSmithKline CSR",
    "MEA115575 Table 10.04)."
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Office of Clinical Pharmacology,",
    "Division of Pharmacometrics. Clinical Pharmacology Review (Pediatric",
    "Clinical Pharmacology Review, PREA): BLA 125526 ORIG-1 (Nucala /",
    "mepolizumab, add-on maintenance treatment for severe eosinophilic asthma).",
    "Reference ID 3787583; signed 2015-07-05; decision date 2015-11-04.",
    "Appendix Section 4.1.10, Table 4.26 (sponsor GlaxoSmithKline Phase 3",
    "Study MEA115575 / SIRIUS; CSR MEA115575 page 906, Table 10.04). URL:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/125526%20mepolizumab%20clinpharm%20prea.pdf"
  )
  vignette <- "FDA_2015_mepolizumab"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")
  dosing <- "depot"

  compartmentData <- list(
    depot = list(
      analyte = "mepolizumab",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "mepolizumab",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "mepolizumab",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power allometric scaling centred on 70 kg with exponents fixed to 0.75",
        "on CL/F and 1.0 on Vc/F (V2/F) (Appendix Section 4.1.10, Table 4.26,",
        "p. 83 / PDF p. 79). No formal analysis of other covariates was",
        "performed. Weight categories in Figure 4.25: <=70 kg (n = 25),",
        ">70 to <=85 kg (n = 22), >85 kg (n = 22)."
      ),
      source_name = "WT"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 69L,
    n_studies = 1L,
    age_range = "Adults plus 2 adolescents (both 16 years, weights 74 and 80 kg)",
    weight_range = "Tertiles: <=70 kg (n = 25), >70 to <=85 kg (n = 22), >85 kg (n = 22) (Figure 4.25)",
    disease_state = "Oral corticosteroid-dependent severe eosinophilic asthma (5-35 mg/day prednisone equivalent)",
    dose_range = "100 mg SC (upper arm) every 4 weeks for 6 doses (20 weeks)",
    notes = paste(
      "Phase 3 Study MEA115575 (SIRIUS) active arm; 69 mepolizumab-treated",
      "subjects contributed 202 plasma concentrations (3 outlier observations",
      "excluded). Fitted by sponsor GlaxoSmithKline using the Study MEA114092",
      "SC structural model (CSR MEA115575 Table 10.04). Residual error and any",
      "IIV terms beyond CL/F (CV = 32.9% in prose, p. 83 / PDF p. 79) were",
      "not reported in Table 4.26 of the FDA review."
    )
  )

  ini({
    # Structural parameters for a typical 70 kg subject (Appendix Table 4.26, p. 83 / PDF p. 79)
    lka  <- log(0.115);        label("First-order SC absorption rate constant Ka (1/day)")                                 # Table 4.26 'Ka (/day)' 0.115 (95% CI 0.0311-0.427)
    lcl  <- log(0.326);        label("Apparent clearance CL/F for a 70 kg subject (L/day)")                                # Table 4.26 'CL/F (L/day)' 0.326 (95% CI 0.267-0.398)
    lvc  <- log(5.75);         label("Apparent central volume of distribution V2/F for a 70 kg subject (L)")               # Table 4.26 'V2/F (L)' 5.75 (95% CI 4.85-6.82)
    lk12 <- fixed(log(0.280)); label("Central-to-peripheral transfer rate constant K23, from Study MEA114092 IV (1/day)")  # Table 4.26 'K23 (/day)' 0.280 FIX
    lk21 <- fixed(log(0.283)); label("Peripheral-to-central transfer rate constant K32, from Study MEA114092 IV (1/day)")  # Table 4.26 'K32 (/day)' 0.283 FIX

    # Allometric body-weight exponents (fixed in NONMEM)
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of body weight on CL/F (unitless)") # Table 4.26 'CL ~ WT exponent' 0.75 FIX
    cov_wt_vc <- fixed(1);    label("Allometric exponent of body weight on V2/F (unitless)") # Table 4.26 'V2 ~ WT exponent' 1.0 FIX

    # Inter-individual variability on CL/F: prose p. 83 (PDF p. 79) reports CV = 32.9%;
    # omega^2 = 0.329^2 = 0.1082 following GSK's CV% = sqrt(omega^2)*100 convention in Tables 1 and 2
    etalcl ~ 0.1082 # Appendix 4.1.10 p. 83 (PDF p. 79) prose: 'CV=32.9%' on CL/F; omega^2 = 0.329^2 = 0.1082
    # Residual error not printed in FDA review Table 4.26; omitted rather than fabricated
  })

  model({
    ka  <- exp(lka)
    cl  <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl
    vc  <- exp(lvc) * (WT / 70)^cov_wt_vc
    k12 <- exp(lk12)
    k21 <- exp(lk21)
    kel <- cl / vc

    d/dt(depot)       <- -ka * depot
    d/dt(central)     <-  ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # mg / L = ug/mL
    Cc <- central / vc
  })
}
