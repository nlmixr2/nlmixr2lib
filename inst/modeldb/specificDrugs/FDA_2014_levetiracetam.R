FDA_2014_levetiracetam <- function() {
  description <- paste(
    "Sponsor's (UCB) two-compartment population PK model for intravenous",
    "levetiracetam (Keppra injection, 15-minute infusion) in children with",
    "epilepsy aged 1 month to 16 years (studies N01274 and N01275, popPK",
    "report CL0010), as printed in the FDA Office of Clinical Pharmacology",
    "pediatric review of NDA 21-872/S-016 (2014). Allometric body-weight",
    "power terms on clearance and central volume, and a sigmoid",
    "age-maturation factor on clearance (age in years). Distribution is",
    "parameterised by rate constants, with k21 a fixed multiple of the",
    "typical k12. The review does not print the reference weights; 22 kg",
    "(clearance) and 70 kg (volume) were read from the review's simulated",
    "profiles (Figure 3), see the vignette."
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and",
    "Research, Office of Clinical Pharmacology (Dimova H, Wang X; team",
    "leaders Men A, Krudys K). Clinical Pharmacology/Biopharmaceutics",
    "Review, NDA 21-872/S-016 (Keppra injection) and NDA 22-285/S-018",
    "(Keppra XR), levetiracetam; sponsor UCB, Inc.; submitted 2013-09-30",
    "and 2013-10-03; signed 2014-07-07; supplement action date 2014-10-30.",
    "Pediatric Clinical Pharmacology (PREA) review, Reference ID 3537289.",
    "Section 2.2.11, Table 2 (p. 12; sponsor's Table 10:7 of popPK report",
    "CL0010); Section 2.3.1, Figure 3 (pp. 13-14); Figure 2 (p. 10).",
    "URL: https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/21872_Levetiracetam_%20Clinpharm_prea.pdf"
  )
  vignette <- "FDA_2014_levetiracetam"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ug/mL"
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric power term on CL (estimated exponent 0.53) and on V",
        "(estimated exponent 0.776), review Table 2. The review does not",
        "print the reference weights; 22 kg for CL and 70 kg for V were",
        "read from the review's simulated concentration-time profiles",
        "(Figure 3) and are consistent with the model-derived AUC of",
        "Figure 2 (see the vignette)."
      ),
      source_name = "BW"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Postnatal age in years. Enters only the sigmoid maturation factor",
        "on CL, AGE^hill / (age50_cl^hill + AGE^hill), described in review",
        "Section 2.3.1 as 'a hyperbolic function of age'. The functional",
        "form and the age unit (years) are not printed; they were chosen",
        "because they reproduce the age contrasts of review Figure 3. The",
        "model was fitted to children aged 1 month to 16 years."
      ),
      source_name = "AGE"
    )
  )

  compartmentData <- list(
    central = list(
      analyte = "levetiracetam",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "levetiracetam",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 49L,
    n_studies = 2L,
    age_range = "1 month to 16 years (1 month to 15.5 years inclusive per the review summary)",
    weight_range = "not reported",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported",
    disease_state = "Children with epilepsy needing intravenous levetiracetam",
    dose_range = paste(
      "Levetiracetam 15-minute intravenous infusions twice daily, 7 to",
      "30 mg/kg/day, for at most 4.5 days."
    ),
    regions = "not reported",
    notes = paste(
      "Review Sections 1.0, 2.2.1 and 2.2.5. Two open-label, single-arm",
      "phase 2 safety, tolerability and PK studies: N01274 (33 subjects",
      "aged 4 to 16 years) and N01275 (19 subjects aged 1 month to below",
      "4 years); plasma concentrations from 49 subjects were modelled",
      "(NONMEM). 12 subjects (under 25%) received an enzyme-inducing AED;",
      "no AED effect on CL was retained. LC-MS/MS assay, LLOQ 0.100 ug/mL",
      "in plasma. The review prints no demographics table."
    )
  )

  ini({
    # Review Table 2 'Parameter Estimates for the final population PK model
    # for Keppra IV in pediatric patients' (sponsor's popPK report CL0010,
    # Table 10:7). The table prints the thetas but not the equations.
    lcl <- log(1.90)
    label("Clearance of a fully matured child at the 22 kg reference weight (L/h)") # Table 2: thetaCL = 1.90 L/h [1.57-2.23], precision 8.79%
    cov_wt_cl <- 0.53
    label("Allometric exponent of body weight on CL (unitless)") # Table 2: thetaBW,CL = 0.53 [0.293-0.767], precision 22.8%
    lage50_cl <- log(0.181)
    label("Age at half-maturation of CL (year)") # Table 2: thetaMF,CL = 0.181 [0.035-0.327], precision 41.2%; unit years inferred from Figure 3 (vignette)
    hill <- 1.56
    label("Hill exponent of the CL age-maturation factor (unitless)") # Table 2: thetaMF,exp,CL = 1.56 [0.419-2.70], precision 37.3%

    lvc <- log(11.9)
    label("Central volume at the 70 kg reference weight (L)") # Table 2: thetaV = 11.9 L [10.5-13.3], precision 6.21%
    cov_wt_vc <- 0.776
    label("Allometric exponent of body weight on V (unitless)") # Table 2: thetaBW,V = 0.776 [0.664-0.888], precision 7.35%

    lk12 <- log(8.72)
    label("Central-to-peripheral rate constant k12 (1/h)") # Table 2: 'k12 = thetak12', thetak12 = 8.72 1/h [0.135-17.3], precision 50.2%
    lk21_ratio <- log(0.633)
    label("Ratio of k21 to the typical k12 (unitless)") # Table 2: 'k21 = thetak12 * thetascal,k21', thetascal,k21 = 0.633 [0.357-0.909], precision 22.3%

    # IIV: Table 2 'Estimate in %CV' (footnote b not printed). Taken as
    # 100 * sqrt(omega^2), so omega^2 = (CV/100)^2; see the vignette.
    etalcl ~ 0.051529 # Table 2: IIV on CL = 22.7% (precision 27.6%); 0.227^2
    etalvc ~ 0.041616 # Table 2: IIV on V = 20.4% (precision 28.5%); 0.204^2
    etalk12 ~ 2.059225 # Table 2: IIV on K12 = 143.5% (precision 98.1%); 1.435^2

    propSd <- 0.272
    label("Proportional residual error (fraction)") # Table 2: 'Residual variability in concentrations' = 27.2% (precision 22.6%)
  })

  model({
    # Reference weights are not printed in the review; read from Figure 3
    # (vignette): 22 kg for CL, 70 kg for V.
    wt_ref_cl <- 22
    wt_ref_vc <- 70

    # Sigmoid age-maturation of CL, AGE in years (review Section 2.3.1).
    mat_cl <- AGE^hill / (exp(lage50_cl)^hill + AGE^hill)

    cl <- exp(lcl + etalcl) * (WT / wt_ref_cl)^cov_wt_cl * mat_cl
    vc <- exp(lvc + etalvc) * (WT / wt_ref_vc)^cov_wt_vc
    # Table 2: k12 carries the IIV; k21 is the TYPICAL k12 times the ratio.
    k12 <- exp(lk12 + etalk12)
    k21 <- exp(lk12 + lk21_ratio)

    kel <- cl / vc

    d / dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d / dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
