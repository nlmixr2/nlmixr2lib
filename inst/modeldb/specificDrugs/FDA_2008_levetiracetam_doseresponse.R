FDA_2008_levetiracetam_doseresponse <- function() {
  description <- paste(
    "Emax dose-response model for the percentage reduction from baseline in",
    "average daily frequency of partial onset seizures with levetiracetam as",
    "adjunctive therapy, fitted by the FDA pharmacometrics reviewer (NONMEM",
    "6.1, run 226) to improving patients pooled from six trials in children",
    "aged 1 month to 4 years (N01009), children aged 4-16 years (N159) and",
    "adults (N051, N052, N132, N138), in the Office of Clinical Pharmacology",
    "pediatric review of NDA 21-035 (2008). E = E0 + Emax x DOSE / (ED50 +",
    "DOSE) with E0 = 36.7%, Emax = 38% and an ED50 estimated per age band:",
    "437 mg (infant band, 1 month to under 4 years), 943 mg (child band, 4 to",
    "under 16 years) and 2953 mg (adult band, 16 years and above). The output",
    "seizurefreqcfb is the NEGATIVE of the printed percentage reduction",
    "(negative = fewer seizures). The",
    "reviewer used the differing ED50s to show that dose-response results from",
    "older children cannot be extrapolated to children under 4 years, and",
    "superseded this model with the exposure-response model",
    "(FDA_2008_levetiracetam_exposureresponse). Log-normal IIV on E0 and ED50;",
    "the review prints no residual error estimate."
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research, Office of Clinical Pharmacology. Clinical Pharmacology Review",
    "(pediatric; Best Pharmaceuticals for Children Act) for KEPPRA",
    "(levetiracetam) tablets and oral solution, NDA 21-035 SUPPL-73",
    "(SE5 pediatric supplement submitted in response to a Pediatric Written",
    "Request; submission date 2008-03-18). Reviewers Hao Zhu and Ju-Ping Lai;",
    "review signed 2008-09-05 to 2008-09-08; Drugs@FDA action date",
    "2011-12-16. Sections 3.3.2.1-3.3.2.3 (FDA reviewer's dose-response",
    "analysis), Equations 1-2 and Tables 12-14, PDF pp. 26-29.",
    "URL: https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/021035s073_Levetiracetam_Clinpharm_BPCA.pdf"
  )
  vignette <- "FDA_2008_levetiracetam"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "mg/L",
    response = "% reduction from baseline in average daily seizure frequency"
  )

  covariateData <- list(
    DOSE_LEV_MGD = list(
      description = "Total daily levetiracetam dose (mg/day), not normalised by body weight; 0 for placebo.",
      units = "mg/day",
      type = "continuous",
      reference_category = NULL,
      notes = "The review labels the dose only as 'mg' (Table 14; Figure 8 dose axis 0-4000 mg). It is read as the total daily dose because the dose axis extends past the largest single administration in any trial (adults 1500 mg twice daily) to cover 60 mg/kg/day in heavier 4-16-year-olds.",
      source_name = "Dose"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Selects the age-group ED50: 1 month to under 4 years, 4 to under 16 years, and 16 years and above (adults), the grouping of Table 12 and Section 3.3.2.3.",
      source_name = "Age group"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1057,
    n_studies = 6,
    n_observations = 3941,
    age_range = "1 month to adult (age groups 1 month-4 years, 4-16 years, and 16 years and above)",
    disease_state = "Refractory partial onset seizures; levetiracetam or placebo as adjunctive therapy.",
    dose_range = "Children 1 month-4 years 20-50 mg/kg/day (N01009); children 4-16 years 60 mg/kg/day (N159); adults 1000-3000 mg/day twice daily (N051, N052, N132, N138); placebo arms included.",
    studies = "N01009 (106 subjects), N159 (195), N051 (302), N052 (91), N132 (91), N138 (272); Table 12.",
    notes = "n_subjects and n_observations are the totals of the analysis dataset cpp02.xpt (Table 12; the text says 1251 subjects and 3941 records). The reviewer fitted only improving patients -- those whose seizure frequency fell below baseline -- so the number actually fitted is smaller and is not printed."
  )

  ini({
    le0 <- log(36.7); label("Typical percentage reduction at zero dose, placebo effect E0 (%)") # Table 14, Dose-Response (Model No. 226): E0 = 36.7 %
    lemax <- log(38); label("Maximal drug-related percentage reduction Emax (%)") # Table 14, Model No. 226: Emax = 38 %
    led50_infant <- log(437); label("Daily dose giving half of Emax, infant band = 1 month to under 4 years (mg/day)") # Table 14, Model No. 226: E50 (1M - 4 Yr) = 437 mg
    led50_child <- log(943); label("Daily dose giving half of Emax, child band = 4 to under 16 years (mg/day)") # Table 14, Model No. 226: E50 (4-16 Yr) = 943 mg
    led50_adult <- log(2953); label("Daily dose giving half of Emax, adult band = 16 years and above (mg/day)") # Table 14, Model No. 226: E50 (Adults) = 2953 mg

    # Equation 2: Par_i = TVPar * exp(eta), eta ~ N(0, omega^2). Table 14
    # percentages read as sqrt(omega^2) x 100 (see the vignette).
    etale0 ~ 0.174724 # Table 14, Model No. 226: IIV on E0 41.80% -> 0.418^2
    etaled50 ~ 19.695844 # Table 14, Model No. 226: IIV on E50 443.80% -> 4.438^2

    addSd <- fixed(0); label("Additive residual SD of seizurefreqcfb, the negated percentage reduction; not reported in the review (%)") # Equation 1 defines epsilon ~ N(0, sigma^2); sigma^2 not printed in Table 14
  })

  model({
    e0 <- exp(le0 + etale0)
    emax <- exp(lemax)

    # Age bands of the review: infant = 1 month to under 4 years, child = 4 to
    # under 16 years, adult = 16 years and above.
    band_infant <- AGE < 4
    band_adult <- AGE >= 16
    band_child <- 1 - band_infant - band_adult
    led50 <- led50_infant * band_infant +
      led50_child * band_child +
      led50_adult * band_adult
    ed50 <- exp(led50 + etaled50)

    # Equation 1, with the total daily dose as the exposure. The review's
    # response is the percentage REDUCTION (positive = fewer seizures);
    # seizurefreqcfb is the percent CHANGE (negative = fewer seizures), so
    # the printed Emax expression is negated.
    seizurefreqcfb <- -(e0 + emax * DOSE_LEV_MGD / (ed50 + DOSE_LEV_MGD))
    seizurefreqcfb ~ add(addSd)
  })
}
