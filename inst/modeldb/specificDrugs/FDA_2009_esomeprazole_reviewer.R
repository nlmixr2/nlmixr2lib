FDA_2009_esomeprazole_reviewer <- function() {
  description <- paste(
    "FDA reviewer one-compartment population PK model for oral",
    "esomeprazole in children from birth to 17 years, from the FDA Office",
    "of Clinical Pharmacology pharmacometrics review of the Nexium",
    "pediatric supplements (NDA 21-957 SE5-004 / NDA 21-153 SE8-005,",
    "2009). First-order absorption with a lag time, linear apparent",
    "clearance scaled by body weight with an estimated power exponent and",
    "by a hyperbolic hepatic maturation factor AGE / (AGE + A50), and",
    "apparent volume scaled by body weight with an estimated exponent.",
    "Fitted by the FDA reviewer in NONMEM VI to the sponsor's pooled",
    "steady-state data set (117 subjects, 596 samples). Concentrations in",
    "umol/L, doses in mg."
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and",
    "Research, Office of Clinical Pharmacology (Estes K, Lee SC; pharmacometrics",
    "reviewer Mehrotra N, team leader Tornoe CW). Office of Clinical",
    "Pharmacology Review, Pediatric Clinical Pharmacology Review (BPCA):",
    "NDA 21-957 SE5-004 and NDA 21-153 SE8-005 (Nexium / esomeprazole",
    "magnesium for delayed-release oral suspension and delayed-release",
    "capsules; AstraZeneca), submission date 2008-12-18, signed 2009-06-16,",
    "PDUFA goal date 2009-06-18. Appendix 2 'Pharmacometrics Review',",
    "Section 4.1, Tables 3-5 and Figure 6. URL:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/021957se5-004_se8-005_Esomeprazole%20(Nexium)_Clinpharm_BPCA.pdf"
  )
  vignette <- "FDA_2009_esomeprazole"
  units <- list(
    time = "h",
    dosing = "mg (esomeprazole)",
    concentration = "umol/L"
  )

  compartmentData <- list(
    depot = list(analyte = "esomeprazole", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "esomeprazole", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power scaling of CL/F and V/F normalised to 10 kg, with exponents",
        "estimated by the reviewer (0.41 on CL/F, 0.58 on V/F; Table 4)."
      ),
      source_name = "BWT"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Hepatic maturation factor AGE / (AGE + A50) on CL/F with A50 = 0.11",
        "(Table 3 'Age/(Age+A50)'; Table 4). The review prints no unit for",
        "A50; Figure 6 (right) places a factor of about 0.43 at an age of",
        "1 month, which holds only with AGE and A50 in years",
        "(0.0833 / (0.0833 + 0.11) = 0.43). The review does not say whether",
        "the age is postnatal or post-term corrected. Must be > 0: the factor",
        "is 0 at AGE = 0."
      ),
      source_name = "Age"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 117L,
    n_studies = 4L,
    n_observations = 596L,
    age_range = "birth to 17 years",
    weight_range = "not reported for the pooled data set",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported for the pooled data set",
    disease_state = "Pediatric patients with gastroesophageal reflux disease (GERD) or other acid-related conditions",
    dose_range = paste(
      "Oral esomeprazole once daily at steady state: 0.5 mg/kg (SH-NEC-0002,",
      "neonates), 0.25 or 1.0 mg/kg (SH-NEC-0001, 1-24 months), 5-20 mg",
      "(D9614C00099, 1-11 years) and 20-40 mg (D9614C00094, 12-17 years)."
    ),
    regions = "not reported",
    notes = paste(
      "Data set eso-bv29.xpt from the sponsor's population PK report",
      "(Appendix 2, Section 4.1.3), pooling studies SH-NEC-0002 (<1 month",
      "post term), SH-NEC-0001 (1-24 months), D9614C00099 (1-11 years) and",
      "D9614C00094 (12-17 years); 117 subjects with 596 steady-state samples",
      "(Section 3.1). The reviewer refitted it with FOCE with interaction in",
      "NONMEM VI (Sections 4.1.2-4.1.4)."
    )
  )

  ini({
    # Appendix 2, Table 4 (review p. 55; appendix p. 14), 'Reviewer's Model' column.
    lcl <- log(6.1)
    label("Apparent oral clearance CL/F for a 10-kg child with a mature maturation factor (L/h)") # Table 4 'CL (L/h/10 kg)' Reviewer's Model = 6.1
    lvc <- log(5.4)
    label("Apparent volume of distribution V/F for a 10-kg child (L)") # Table 4 'Vd (L/10 kg)' Reviewer's Model = 5.4
    cov_wt_cl <- 0.41
    label("Power exponent of body weight on CL/F (unitless)") # Table 4 'Power coefficient of weight on CL' Reviewer's Model = 0.41
    cov_wt_vc <- 0.58
    label("Power exponent of body weight on V/F (unitless)") # Table 4 'Power coefficient of weight on Vd' Reviewer's Model = 0.58
    lmat <- log(1.11)
    label("Mean absorption time MAT = 1/ka (h)") # Table 4 'MAT (h)' Reviewer's Model = 1.11
    ltlag <- log(0.49)
    label("Absorption lag time (h)") # Table 4 'ALAG(h)' Reviewer's Model = 0.49
    lage50_cl <- log(0.11)
    label("Age at half of the mature CL/F, A50 (year)") # Table 4 'A50' Reviewer's Model = 0.11; years per Figure 6 (right), see covariateData$AGE

    # Table 3 (review p. 53), row 'Final': 'Interindividual variability in
    # CL (CV%)' = 52.9. Encoded as omega^2 = 0.529^2 (NONMEM CV% =
    # 100 * sqrt(omega^2)). No other interindividual variability is printed.
    etalcl ~ 0.2798

    # Table 4, 'Residual Error', Reviewer's Model.
    propSd <- 0.537
    label("Proportional residual error (fraction)") # Table 4 'Proportional (%)' Reviewer's Model = 53.7
    addSd <- 0.09
    label("Additive residual error (umol/L)") # Table 4 'Additive (umol/l)' Reviewer's Model = 0.09
  })

  model({
    # Hepatic maturation factor (Table 3 'Age factor on CL (Age/(Age+A50))';
    # Figure 6 right), unnormalised: it rises to 1 in older children.
    age50_cl <- exp(lage50_cl)
    fmat_cl <- AGE / (AGE + age50_cl)

    cl <- exp(lcl + etalcl) * (WT / 10)^cov_wt_cl * fmat_cl
    vc <- exp(lvc) * (WT / 10)^cov_wt_vc
    ka <- 1 / exp(lmat)
    tlag <- exp(ltlag)
    kel <- cl / vc

    d / dt(depot) <- -ka * depot
    alag(depot) <- tlag
    d / dt(central) <- ka * depot - kel * central

    # mg/L -> umol/L with the esomeprazole (free base, C17H19N3O3S) molecular
    # weight 345.42 g/mol; the review reports concentrations and AUC in umol.
    Cc <- central / vc * 1000 / 345.42
    Cc ~ add(addSd) + prop(propSd)
  })
}
