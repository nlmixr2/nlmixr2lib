FDA_2014_esomeprazole_oral <- function() {
  description <- paste(
    "One-compartment population PK model for oral esomeprazole (40 mg once",
    "daily for 5 days) in 12 cirrhotic patients with mild, moderate or severe",
    "hepatic impairment, fitted by the sponsor (AstraZeneca) and summarised",
    "in the FDA Office of Clinical Pharmacology review of NDA 021689 S-014.",
    "Absorption is a Savic transit-compartment input (mean transit time and",
    "a continuous number of transit compartments) straight into the central",
    "compartment, bioavailability fixed to 1 with between-subject",
    "variability, and CL/F falling linearly with Child-Pugh group",
    "(TVCL = CL_normal * (1 - frct * CPG), CPG = 0 normal, 1 mild, 2",
    "moderate, 3 severe). Log-normal between-subject variability on MTT, the",
    "number of transit compartments, F and V/F; proportional residual error."
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research (CDER), Office of Clinical Pharmacology. NDA 021689 Supplement 14",
    "(Nexium I.V., esomeprazole sodium for injection; AstraZeneca),",
    "Clinical Pharmacology / Pharmacometrics Review of the complete response",
    "(reviewers Sandhya K Apparaju, Kevin M Krudys; team leaders Nitin",
    "Mehrotra, Sue-Chih H Lee; signed 2013-07-19), Section 3.4, hepatic",
    "impairment CL equation and Table 5 'Parameter Estimates of Model Using",
    "Oral Dataset' (review pp. 7-8 of 14; PDF pp. 634-635), reproduced from",
    "Appendix C of the sponsor's Complete Response, Table 1. Supplement",
    "approved 2014-03-04. URL:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/2022/021689Orig1s014.pdf"
  )
  vignette <- "FDA_2014_esomeprazole"
  units <- list(time = "h", dosing = "mg", concentration = "umol/L")

  dosing <- "depot"

  covariateData <- list(
    HEPIMP_MILD = list(
      description = "Mild hepatic impairment indicator (Child-Pugh class A)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (normal hepatic function)",
      notes = paste(
        "Mutually exclusive with HEPIMP_MOD and HEPIMP_SEV; all three 0 is",
        "normal hepatic function (Child-Pugh score 0-4 in the sponsor's",
        "grouping, Table 7 footnote). The Child-Pugh group CPG = HEPIMP_MILD",
        "+ 2 HEPIMP_MOD + 3 HEPIMP_SEV enters TVCL = CL_normal * (1 - frct *",
        "CPG). Mild = Child-Pugh score 5-6. All 12 fitted subjects were",
        "impaired (4 per group), so the CPG = 0 clearance is an",
        "extrapolation of the linear trend."
      ),
      source_name = "CPG = 1 (mild)"
    ),
    HEPIMP_MOD = list(
      description = "Moderate hepatic impairment indicator (Child-Pugh class B)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (normal hepatic function)",
      notes = "Child-Pugh score 7-9 (Table 7 footnote); CPG = 2. See HEPIMP_MILD.",
      source_name = "CPG = 2 (moderate)"
    ),
    HEPIMP_SEV = list(
      description = "Severe hepatic impairment indicator (Child-Pugh class C)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (normal hepatic function)",
      notes = "Child-Pugh score above 10 (Table 7 footnote, '>10'); CPG = 3. See HEPIMP_MILD.",
      source_name = "CPG = 3 (severe)"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "esomeprazole", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "esomeprazole", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 12L,
    n_studies = 1L,
    disease_state = "Cirrhosis with mild (n = 4), moderate (n = 4) or severe (n = 4) hepatic impairment by Child-Pugh classification; no subject had normal hepatic function",
    dose_range = "Oral esomeprazole 40 mg once daily for 5 days; samples to 24 h on Day 5",
    hepatic_function = c(mild = 4L, moderate = 4L, severe = 4L),
    regions = "Not reported in the review",
    notes = paste(
      "Review Section 3.4 and Table 4. Age, weight, sex and race are not",
      "reported. The review text says 'omeprazole' while Table 4 and the",
      "rest of the section describe esomeprazole 40 mg; the model is for",
      "esomeprazole. Fitted by the sponsor; the FDA reviewer judged that",
      "modelling these 12 subjects added nothing over the noncompartmental",
      "summary and that the sponsor's extrapolation to normal hepatic",
      "function was not supported (the reasoning is partly redacted)."
    )
  )

  ini({
    # Absorption (Table 5)
    lmtt <- log(0.98); label("Mean transit time MTT (h)") # Table 5 'Mean transit time (h)' 0.98 (RSE 8.1%)
    lntr <- log(9.11); label("Number of absorption transit compartments NN, estimated on a continuous scale (unitless)") # Table 5 'Number of transit compartments' 9.11 (RSE 25.8%)
    lfdepot <- fixed(log(1)); label("Oral bioavailability F (fraction)") # Table 5 'Bioavailability' 1 FIX

    # Disposition (Table 5; CL/F and V/F)
    lcl <- log(9.32); label("Apparent clearance CL/F at normal hepatic function, CPG = 0 (L/h)") # Table 5 'CL/F (no hepatic impairment) (L/h)' 9.32 (RSE 7.8%)
    lvc <- log(18.0); label("Apparent volume of distribution V/F (L)") # Table 5 'V/F (L)' 18.0 (RSE 8.6%)
    cov_hepimp_cl <- 0.226; label("Fractional decrease in CL/F per Child-Pugh group step, frct (unitless)") # Table 5 'Frct' 0.226 (RSE 7.2%); TVCL = TVCL_no impairment * (1 - frct * CPG), Section 3.4

    # Between-subject variability (Table 5 IIV % CV; variance = (CV/100)^2,
    # the same convention as the sponsor's IV model). CL/F and frct carry
    # no IIV ('Not significant').
    etalmtt ~ 0.0961 # Table 5 IIV MTT 31% (RSE 56%); 0.31^2
    etalntr ~ 0.3969 # Table 5 IIV number of transit compartments 63% (RSE 49%); 0.63^2
    etalfdepot ~ 0.0841 # Table 5 IIV bioavailability 29% (RSE 29%); 0.29^2
    etalvc ~ 0.1225 # Table 5 IIV V/F 35% (RSE 35%); 0.35^2

    # Residual error (Table 5)
    propSd <- 0.24; label("Proportional residual error (fraction)") # Table 5 'Proportional residual error (%)' 24 (RSE 13%)
  })
  model({
    # Child-Pugh group (0 normal, 1 mild, 2 moderate, 3 severe)
    cpg <- HEPIMP_MILD + 2 * HEPIMP_MOD + 3 * HEPIMP_SEV

    mtt <- exp(lmtt + etalmtt)
    nn <- exp(lntr + etalntr)
    fdepot <- exp(lfdepot + etalfdepot)
    cl <- exp(lcl) * (1 - cov_hepimp_cl * cpg)
    vc <- exp(lvc + etalvc)
    kel <- cl / vc

    # Savic transit input, ktr = (NN + 1) / MTT, delivered straight into
    # central (Table 5 has no separate absorption rate constant). The depot
    # holds the drug still in the chain: it receives F * dose and empties at
    # the rate the chain delivers. Follows the most recent depot dose only.
    ktr <- (nn + 1) / mtt
    tad_depot <- tad(depot)
    podo_depot <- podo(depot)
    kin <- 0
    if (tad_depot > 0) {
      kin <- fdepot * podo_depot * exp(log(ktr) + nn * log(ktr * tad_depot) - ktr * tad_depot - lgamma(nn + 1))
    }

    d/dt(depot) <- -kin
    d/dt(central) <- kin - kel * central

    f(depot) <- fdepot

    # mg/L -> umol/L with the esomeprazole parent molecular weight 345.4 g/mol
    # (review label section 11)
    Cc <- central / vc * 1000 / 345.4
    Cc ~ prop(propSd)
  })
}
