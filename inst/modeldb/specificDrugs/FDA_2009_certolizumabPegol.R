FDA_2009_certolizumabPegol <- function() {
  description <- "One-compartment population PK model of subcutaneous certolizumab pegol in adults with rheumatoid arthritis (UCB sponsor's final model, report CDP870-068, reviewed by the FDA pharmacometrics reviewer; FDA Clinical Pharmacology and Biopharmaceutics Review for Cimzia BLA 125160 S-080). Each SC dose enters the depot as a zero-order input of duration D1 and is absorbed first-order (ka); apparent clearance is 2.91-fold higher when anti-certolizumab antibody positive and scales with (WT/71.5)^0.6; the relative bioavailability of the pH 4.7 acetate-buffered liquid used in Study 050 is 0.811; inter-individual variability on ka, D1, CL/F and V/F (CL/F-V/F correlated), inter-occasion variability on CL/F, and proportional residual error."
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and Research.",
    "Cimzia (certolizumab pegol) BLA 125160 Supplement 080 (rheumatoid arthritis), UCB, Inc.:",
    "Clinical Pharmacology and Biopharmaceutics Review(s) (Reviewers: Srikanth C. Nallani,",
    "Christoffer W. Tornoe; signed 2008-08-15), QBR Section 2.2 table 'population PK parameter",
    "estimates' (review p. 22, PDF p. 491) and Pharmacometrics Review appendix 'Sponsor's",
    "population PK analysis (CDP870-068)' synopsis, Results (review pp. 71-73, PDF pp. 530-532);",
    "approval / decision date 2009-05-13.",
    "https://www.accessdata.fda.gov/drugsatfda_docs/bla/2009/125160Orig1s080.pdf",
    sep = " "
  )
  vignette <- "FDA_2009_certolizumabPegol"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")
  dosing <- c("depot")

  compartmentData <- list(
    depot = list(
      analyte = "certolizumab pegol",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "certolizumab pegol",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on CL/F normalized to 71.5 kg: (WT/71.5)^0.6 (synopsis Results, review p. 72). The QBR table (p. 22) labels the exponent 'Clearance/BW' = 0.600. The synopsis text describes the simulated reference subject as 70 kg; the equation's normalizing weight is 71.5 kg.",
      source_name = "WT"
    ),
    ADA_POS = list(
      description = "Anti-certolizumab pegol antibody positive",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (antibody negative)",
      notes = "CL/F multiplied by 2.91^ABFL (synopsis Results, review p. 72). Patients were flagged antibody positive (Ab+) when the anti-certolizumab pegol plasma concentration exceeded 2.4 U/mL (synopsis p. 71). Overall incidence 12.0%. The review does not state whether ABFL switched at the first positive sample (time-varying) or was a per-patient flag; the reviewer describes antibody formation as irreversible (review p. 65).",
      source_name = "ABFL"
    ),
    FORM_CERTOLIZUMAB_ACETATE = list(
      description = "Dose given as the 10 mM pH 4.7 acetate-buffered 200 mg/mL liquid (FORM = 4, Study 050)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (lyophilized formulation, FORM = 0, Studies 011/014/027; or the 200 mg/mL liquid, FORM = 1, Studies 001/004)",
      notes = "Relative bioavailability F = 0.811 when 1 (synopsis Results, review p. 72: 'F_FORM=4 = 0.811'). Introduced during model validation as a study-specific factor on F for Study 050, the only study that used FORM = 4. The QBR table (p. 22) mislabels the same estimate 'Absorption rate constant with solution formulation'.",
      source_name = "FORM"
    ),
    OCC = list(
      description = "Occasion index for inter-occasion variability on CL/F",
      units = "(count)",
      type = "categorical",
      reference_category = "n/a -- nesting level of the inter-occasion random effect",
      notes = "Consumed by the ini() nesting syntax 'etaiov_lcl ~ ... | OCC'. The review does not define an occasion for the sponsor's IOV on CL/F (synopsis p. 71). rxode2 draws the occasion effect only when at least one subject has two or more OCC levels; supply at least two OCC levels per simulation.",
      source_name = "OCC"
    )
  )

  covariatesDataExcluded <- list(
    CONMED_MTX = list(
      description = "Concomitant methotrexate",
      units = "(binary)",
      type = "binary",
      notes = "Statistically significant on V/F in the development model but removed from the final model after Monte Carlo simulation showed a negligible effect (AUC ratio 0.97; synopsis Results, review p. 72). No estimate printed."
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Tested on CL/F and V/F; not retained (synopsis Conclusions, review p. 73)."
    ),
    SEXF = list(
      description = "Sex (1 = female)",
      units = "(binary)",
      type = "binary",
      notes = "Tested on CL/F and V/F; not retained (synopsis Conclusions, review p. 73)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1768L,
    n_studies = 6L,
    age_range = "19-83 years",
    age_median = "53 years",
    weight_range = "41-164 kg",
    weight_median = "72 kg",
    bmi_range = "15-55 kg/m^2",
    bmi_median = "26 kg/m^2",
    bsa_range = "1.3-2.7 m^2",
    bsa_median = "1.8 m^2",
    crcl_range = "30-218 mL/min",
    crcl_median = "98 mL/min",
    sex_female_pct = 81.0,
    disease_state = "Adults with active rheumatoid arthritis (with or without concomitant methotrexate)",
    dose_range = "Single SC dose (Study 001); 50-800 mg SC every 4 weeks (Study 004); 400 mg SC every 4 weeks (Studies 011, 014); 200 or 400 mg SC every 2 weeks after 400 mg at weeks 0, 2 and 4 (Studies 027, 050)",
    ada_positive_pct = 12.0,
    regions = "Multinational",
    notes = "Synopsis of sponsor report CDP870-068 (review p. 71): 1768 RA patients (335 male, 1433 female), 493 in the development data set (Studies 001, 004, 011, 014) and 1275 in the validation data set (Studies 027, 050). The final model was estimated on the overall data set (review p. 72). Antibody incidence 12.0% overall (p. 72)."
  )

  ini({
    # Structural parameters -- synopsis Results (review p. 72, PDF p. 531), final model on the
    # overall data set; cross-checked against the QBR table (review p. 22, PDF p. 491).
    lka <- log(0.419); label("First-order absorption rate constant (1/day)") # p. 72 'ka (day-1) = 0.419'; QBR table 0.419 [0.366-0.472]
    ld1 <- log(0.507); label("Duration of the zero-order input into the depot (day)") # p. 72 'D1 (day) = 0.507'
    lcl <- log(0.505); label("Apparent clearance CL/F, antibody negative, 71.5 kg (L/day)") # p. 72 'CL/F (L/day) = 0.505 x ...'; QBR table 0.505 [0.493-0.517]
    lvc <- log(8.01); label("Apparent volume of distribution V/F (L)") # p. 72 'V/F (L) = 8.01'; QBR table 8.01 [7.77-8.25]

    cov_ada_cl <- 2.91; label("Fold change in CL/F when antibody positive (unitless)") # p. 72 '(2.91)^ABFL'; QBR table second 'Clearance in antibody negative patients' row 2.91 [2.64-3.18]
    cov_wt_cl <- 0.600; label("Power exponent of (WT/71.5) on CL/F (unitless)") # p. 72 '(WT/71.5)^0.6'; QBR table 'Clearance/BW' 0.600 [0.525-0.675]
    cov_form_certolizumab_acetate_fdepot <- 0.811; label("Relative bioavailability of the Study 050 acetate-buffered liquid (fraction)") # p. 72 'F_FORM=4 = 0.811'; QBR table 0.811 [0.788-0.834]

    # Inter-individual variability -- QBR table (review p. 22), 'Estimate (%CV)' where
    # %CV = 100 x sqrt(variance) (synopsis p. 71), so variance = (%CV/100)^2. The covariance
    # row is read on the same scale: covariance = (22.1/100)^2 = 0.048841 (correlation 0.513).
    etalka ~ 0.152881 # QBR table p. 22: IIV ka 39.1%CV; 0.391^2
    etald1 ~ 0.312481 # QBR table p. 22: IIV D1 55.9%CV; 0.559^2
    etalcl + etalvc ~ c(
      0.094864,
      0.048841, 0.095481
    ) # QBR table p. 22: IIV CL/F 30.8%CV (0.308^2), covariance CL-V 22.1 (0.221^2), IIV V/F 30.9%CV (0.309^2)
    etaiov_lcl ~ 0.0484 | OCC # QBR table p. 22: inter-occasion variability CL/F 22.0%CV; 0.22^2

    # Residual error -- proportional (synopsis p. 71); QBR table p. 22 29.7%
    propSd <- 0.297; label("Proportional residual error (fraction)") # QBR table p. 22 'Residual variability in concentration' 29.7
  })

  model({
    ka <- exp(lka + etalka)
    d1 <- exp(ld1 + etald1)
    cl <- exp(lcl + etalcl + etaiov_lcl) * cov_ada_cl^ADA_POS * (WT / 71.5)^cov_wt_cl
    vc <- exp(lvc + etalvc)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Each SC dose is infused into the depot over D1 (dose records use rate = -2).
    dur(depot) <- d1
    f(depot) <- cov_form_certolizumab_acetate_fdepot^FORM_CERTOLIZUMAB_ACETATE

    # mg / L = ug/mL
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
