FDA_2014_esomeprazole_iv_hepatic <- function() {
  description <- paste(
    "Two-compartment population PK model for intravenous esomeprazole in",
    "adults with normal hepatic function or mild, moderate or severe",
    "hepatic impairment: the sponsor's (AstraZeneca) simulation model, which",
    "combines the disposition of its IV healthy-volunteer fit with the",
    "fractional Child-Pugh-group effect on clearance from its oral",
    "hepatic-impairment fit (TVCL = 7.3 * (1 - 0.23 * CPG), CPG = 0 normal,",
    "1 mild, 2 moderate, 3 severe), as summarised in the FDA Office of",
    "Clinical Pharmacology review of NDA 021689 S-014 and used for the",
    "sponsor's infusion-rate simulations. Log-normal between-subject",
    "variability on CL, V, Q and VP; proportional residual error carried",
    "from the IV fit."
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research (CDER), Office of Clinical Pharmacology. NDA 021689 Supplement 14",
    "(Nexium I.V., esomeprazole sodium for injection; AstraZeneca),",
    "Clinical Pharmacology / Pharmacometrics Review of the complete response",
    "(reviewers Sandhya K Apparaju, Kevin M Krudys; team leaders Nitin",
    "Mehrotra, Sue-Chih H Lee; signed 2013-07-19), Section 3.5, Table 6",
    "'Parameter Values Used for Simulation of Dosing Regimens in Patients",
    "with Hepatic Impairment' and Table 7 (review p. 8-9 of 14; PDF pp.",
    "635-636), reproduced from Appendix C of the sponsor's Complete Response,",
    "Tables 1 and 2; residual error from Table 3 (review p. 7). Supplement",
    "approved 2014-03-04. URL:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/2022/021689Orig1s014.pdf"
  )
  vignette <- "FDA_2014_esomeprazole"
  units <- list(time = "h", dosing = "mg", concentration = "umol/L")

  dosing <- "central"

  covariateData <- list(
    HEPIMP_MILD = list(
      description = "Mild hepatic impairment indicator (Child-Pugh score 5-6)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (normal hepatic function)",
      notes = paste(
        "Mutually exclusive with HEPIMP_MOD and HEPIMP_SEV; all three 0 is",
        "normal hepatic function (Child-Pugh score 0-4, Table 7 footnote).",
        "The Child-Pugh group CPG = HEPIMP_MILD + 2 HEPIMP_MOD + 3 HEPIMP_SEV",
        "enters TVCL = 7.3 * (1 - 0.23 * CPG) (Table 6; equation in Section",
        "3.4)."
      ),
      source_name = "CPG = 1 (mild)"
    ),
    HEPIMP_MOD = list(
      description = "Moderate hepatic impairment indicator (Child-Pugh score 7-9)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (normal hepatic function)",
      notes = "CPG = 2. See HEPIMP_MILD.",
      source_name = "CPG = 2 (moderate)"
    ),
    HEPIMP_SEV = list(
      description = "Severe hepatic impairment indicator (Child-Pugh score above 10)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (normal hepatic function)",
      notes = "CPG = 3. See HEPIMP_MILD.",
      source_name = "CPG = 3 (severe)"
    )
  )

  compartmentData <- list(
    central = list(analyte = "esomeprazole", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "esomeprazole", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 77L,
    n_studies = 3L,
    disease_state = "Simulation population: adults with normal hepatic function or mild, moderate or severe hepatic impairment (Child-Pugh); the source fits were in healthy volunteers (IV) and cirrhotic patients (oral)",
    dose_range = "IV esomeprazole 80 mg over 30 min followed by 2-8 mg/h continuous infusion for 47.5 h (Table 7 simulations)",
    studies = "Disposition from the IV fit to D9615C00015 and D961DC00004 (n = 65 healthy volunteers); frct from the oral fit to 12 cirrhotic patients",
    regions = "Not reported in the review",
    notes = paste(
      "n_subjects is the sum of the two source fits (65 + 12). Not a fit in",
      "its own right: the sponsor's simulation parameter set (Table 6),",
      "rounded from the IV model (Table 3, Study D961DC00004 clearance) and",
      "the oral model's frct (Table 5). The FDA reviewer did not accept the",
      "resulting dosing proposal (the reasons are partly redacted) and based",
      "the label on IV omeprazole data in hepatic impairment instead."
    )
  )

  ini({
    # Table 6 'simulation model'
    lcl <- log(7.3); label("Clearance CL at normal hepatic function, CPG = 0 (L/h)") # Table 6 'TVCL' 7.3
    cov_hepimp_cl <- 0.23; label("Fractional decrease in CL per Child-Pugh group step, frct (unitless)") # Table 6 'Frct' 0.23
    lvc <- log(9.9); label("Central volume of distribution V (L)") # Table 6 'V' 9.9
    lq <- log(15.8); label("Intercompartmental clearance Q (L/h)") # Table 6 'Q' 15.8
    lvp <- log(13.8); label("Peripheral volume of distribution VP (L)") # Table 6 'VP' 13.8

    # Between-subject variability (Table 6 second column, % CV; variance =
    # (CV/100)^2, which reproduces the Table 7 95% prediction intervals)
    etalcl ~ 0.0784 # Table 6 TVCL 28; 0.28^2
    etalvc ~ 0.09 # Table 6 V 30; 0.30^2
    etalq ~ 0.1521 # Table 6 Q 39; 0.39^2
    etalvp ~ 0.7225 # Table 6 VP 85; 0.85^2

    # Residual error: Table 6 prints none; carried from the IV fit's Study
    # D961DC00004 arm, whose clearance Table 6 uses
    propSd <- 0.0985; label("Proportional residual error (fraction)") # Table 3 'Proportional residual error (%) - for study D961DC00004' 9.85 (RSE 4.8%)
  })
  model({
    # Child-Pugh group (0 normal, 1 mild, 2 moderate, 3 severe)
    cpg <- HEPIMP_MILD + 2 * HEPIMP_MOD + 3 * HEPIMP_SEV

    cl <- exp(lcl + etalcl) * (1 - cov_hepimp_cl * cpg)
    vc <- exp(lvc + etalvc)
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # mg/L -> umol/L with the esomeprazole parent molecular weight 345.4 g/mol
    # (review label section 11)
    Cc <- central / vc * 1000 / 345.4
    Cc ~ prop(propSd)
  })
}
