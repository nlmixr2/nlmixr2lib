FDA_2008_levetiracetam_exposureresponse <- function() {
  description <- paste(
    "Emax exposure-response model for the percentage reduction from baseline",
    "in average daily frequency of partial onset seizures with levetiracetam",
    "as adjunctive therapy, fitted by the FDA pharmacometrics reviewer (NONMEM",
    "6.1, run 236) to improving patients pooled from six trials in children",
    "aged 1 month to 4 years (N01009), children aged 4-16 years (N159) and",
    "adults (N051, N052, N132, N138), in the Office of Clinical Pharmacology",
    "pediatric review of NDA 21-035 (2008). The exposure is the individual",
    "steady-state AUC over the 12-hour dosing interval imputed from the",
    "sponsor's N01288 population PK model. E = E0 + Emax x AUC / (AUC50 +",
    "AUC) with E0 = 36.6%, Emax = 38% and AUC50 = 662 mg*h/L, estimated",
    "separately for each age group and identical in all three. The output",
    "seizurefreqcfb is the NEGATIVE of the printed percentage reduction",
    "(negative = fewer seizures). Log-normal IIV on E0 and AUC50; the review",
    "prints no residual error estimate."
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research, Office of Clinical Pharmacology. Clinical Pharmacology Review",
    "(pediatric; Best Pharmaceuticals for Children Act) for KEPPRA",
    "(levetiracetam) tablets and oral solution, NDA 21-035 SUPPL-73",
    "(SE5 pediatric supplement submitted in response to a Pediatric Written",
    "Request; submission date 2008-03-18). Reviewers Hao Zhu and Ju-Ping Lai;",
    "review signed 2008-09-05 to 2008-09-08; Drugs@FDA action date",
    "2011-12-16. Sections 3.3.2-3.3.3.1 (FDA reviewer's exposure-response",
    "analysis), Equations 1-2 and Tables 12-14, PDF pp. 26-30.",
    "URL: https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/021035s073_Levetiracetam_Clinpharm_BPCA.pdf"
  )
  vignette <- "FDA_2008_levetiracetam"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "mg/L",
    exposure = "mg*h/L",
    response = "% reduction from baseline in average daily seizure frequency"
  )

  covariateData <- list(
    AUC_LEVETIRACETAM = list(
      description = "Individual steady-state levetiracetam AUC over one 12-hour (twice-daily) dosing interval, AUC0-tau,ss.",
      units = "mg*h/L",
      type = "continuous",
      reference_category = NULL,
      notes = "The reviewer imputed it from the sponsor's N01288 population PK model and each subject's covariates, because most subjects in the pivotal study had no PK samples (PDF p. 26). Compute it from FDA_2008_levetiracetam_n01288 as the per-administration dose divided by the individual CL/F. The review prints the unit as 'mg/L/hr', read here as mg*h/L.",
      source_name = "AUC0ss-tau"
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
    notes = "n_subjects and n_observations are the totals of the analysis dataset cpp02.xpt (Table 12; the text says 1251 subjects and 3941 records). The reviewer fitted only improving patients -- those whose seizure frequency fell below baseline; subjects with a negative percentage reduction were removed (PDF p. 27) -- so the number actually fitted is smaller and is not printed."
  )

  ini({
    le0 <- log(36.6); label("Typical percentage reduction at zero exposure, placebo effect E0 (%)") # Table 14, Exposure-Response (Model No. 236): E0 = 36.6 %
    lemax <- log(38); label("Maximal drug-related percentage reduction Emax (%)") # Table 14, Model No. 236: Emax = 38 %
    lauc50 <- log(662); label("Steady-state dosing-interval AUC giving half of Emax, all age groups (mg*h/L)") # Table 14, Model No. 236: E50 = 662 mg/L/hr in 4-16 Yr, 1M-4 Yr and Adults

    # Equation 2: Par_i = TVPar * exp(eta), eta ~ N(0, omega^2). Table 14
    # percentages read as sqrt(omega^2) x 100 (see the vignette).
    etale0 ~ 0.177241 # Table 14, Model No. 236: IIV on E0 42.10% -> 0.421^2
    etalauc50 ~ 19.201924 # Table 14, Model No. 236: IIV on E50 438.20% -> 4.382^2

    addSd <- fixed(0); label("Additive residual SD of seizurefreqcfb, the negated percentage reduction; not reported in the review (%)") # Equation 1 defines epsilon ~ N(0, sigma^2); sigma^2 not printed in Table 14
  })

  model({
    e0 <- exp(le0 + etale0)
    emax <- exp(lemax)
    auc50 <- exp(lauc50 + etalauc50)

    # Equation 1, with the steady-state dosing-interval AUC as the exposure.
    # The review's response is the percentage REDUCTION (positive = fewer
    # seizures); seizurefreqcfb is the percent CHANGE (negative = fewer
    # seizures), so the printed Emax expression is negated.
    seizurefreqcfb <- -(e0 +
      emax * AUC_LEVETIRACETAM / (auc50 + AUC_LEVETIRACETAM))
    seizurefreqcfb ~ add(addSd)
  })
}
