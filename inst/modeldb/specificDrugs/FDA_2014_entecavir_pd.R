FDA_2014_entecavir_pd <- function() {
  description <- paste(
    "Population PD model of the change from baseline in plasma HBV DNA",
    "(log10 copies/mL) during once-daily oral entecavir (Baraclude) in",
    "nucleoside-naive children (2 to <18 years) and adults with chronic",
    "hepatitis B, fitted by the sponsor (Bristol-Myers Squibb) in NONMEM to",
    "pooled pediatric (AI463028, AI463189) and adult (AI463004, AI463005)",
    "data and reproduced in the FDA Pediatric (BPCA) Clinical Pharmacology",
    "Review of NDA 21-797 S-18 / NDA 21-798 S-19 (2014). An inhibitory",
    "Emax-in-time model with E0 fixed to 0: the decline approaches RespMax",
    "with half of it reached at TDay50 days. Steady-state entecavir AUC (from",
    "the companion PK model FDA_2014_entecavir_pk) and baseline ALT act on",
    "TDay50; AUC and the ratio of log10 baseline HBV DNA to ALT act on",
    "RespMax. Correlated IIV, exponential on TDay50 and additive on RespMax;",
    "additive residual error.",
    sep = " "
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research. Clinical Pharmacology Review (Pediatric, BPCA) for Baraclude",
    "(entecavir), NDA 21-797 S-18 and NDA 21-798 S-19 (treatment of chronic",
    "hepatitis B in nucleoside-naive pediatric patients at least 2 years of",
    "age), applicant Bristol-Myers Squibb, submission date September 20, 2013,",
    "review signed February 24, 2014 (Reference ID 3459635); Appendix 4.2",
    "Pharmacometrics Review, Section 3.1.4, Table 7 (review p. 51), from the",
    "sponsor's pediatric modeling and simulation report pp. 122-123.",
    "Drugs@FDA lists the document under NDA 21-797 ORIG-1 with date March 29, 2005.",
    "URL: https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/21797%20entecavir%20clinpharm%20bpca.pdf .",
    sep = " "
  )
  vignette <- "FDA_2014_entecavir"
  units <- list(
    time = "day",
    dosing = "not applicable (entecavir exposure enters through the covariate AUC_ENTECAVIR rather than through dose events)",
    concentration = "log10 copies/mL (d_viral_load, change from baseline in plasma HBV DNA)"
  )

  covariateData <- list(
    AUC_ENTECAVIR = list(
      description = "Individual steady-state entecavir AUC over the 24 h dosing interval",
      units = "ug*h/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effects on TDay50, (AUC/100)^0.477, and on RespMax,",
        "(AUC/100)^0.222 (Table 7 'Effect of AUC on TDay50' = 0.477, 'Effect",
        "of AUC on RespMax' = 0.222; equations under Table 7, AUC in 'ug/L',",
        "read as ug*h/L). The reference 100 is far above the observed range",
        "(pediatric median 19.2, adult median 16.4 ug*h/L, Review p. 33), so",
        "the printed typical values apply at no real patient. Derived from",
        "the post hoc PK parameters of the PK model (Review p. 50: 'the PK",
        "parameters were fixed to their final estimates'); regenerate as",
        "daily dose (ug) / CL/F (L/h)."
      ),
      source_name = "AUC"
    ),
    ALT = list(
      description = "Baseline serum alanine aminotransferase",
      units = "IU/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect on TDay50, (ALT/30)^0.386 (Table 7 'Effect of ALT on",
        "TDay50' = 0.386), and the denominator of the 'ALT normalized",
        "baseline viral load' on RespMax. Review Figure 11 spans 14 to 564",
        "IU/L. Treated as a baseline value; the review does not say whether",
        "the sponsor used baseline or time-varying ALT."
      ),
      source_name = "ALT (IU/L)"
    ),
    HBV_VLOAD = list(
      description = "Baseline plasma HBV DNA on the linear scale",
      units = "copies/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters RespMax through (log10(HBV_VLOAD) / ALT)^-0.0511 (Table 7",
        "'Effect of ALT normalized baseline viral load on Respmax' = -0.0511;",
        "equation 'Baseline Viral Load (Log10 (Copies/mL)) / ALT (IU/L)'), with",
        "no centring constant. Mean baseline was 8.7 log10 copies/mL in",
        "pediatric and 8.1 log10 copies/mL in adult treatment-naive subjects",
        "(Review p. 33)."
      ),
      source_name = "Baseline Viral Load"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 249L,
    n_studies = 4L,
    age_range = "2 to <18 years (pediatric, n = 139) plus adults (n = 110); adult range not reported",
    weight_range = "not reported",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported in the review",
    disease_state = paste(
      "Chronic hepatitis B virus infection, nucleoside-naive (lamivudine-",
      "experienced subjects were excluded from the PD dataset, Review p. 37)."
    ),
    dose_range = paste(
      "Oral entecavir once daily: pediatric 0.015 mg/kg up to 0.5 mg;",
      "adult 0.01 to 1.0 mg in the phase 2 dose-ranging studies."
    ),
    regions = "not reported",
    notes = paste(
      "Review Table 3 (p. 39) and p. 38: 1292 HBV DNA records, 916 from 139",
      "pediatric subjects (AI463028, AI463189) and 376 from 110 adults",
      "(AI463004, AI463005; AI463014 contributed no PD records)."
    )
  )

  ini({
    lt50max <- log(111)
    label("Time to half of the maximal HBV DNA decline TDay50 at AUC 100 ug*h/L and ALT 30 IU/L (day)") # Review p. 51, Table 7 'TDay50 (days)' theta12 = 111
    cov_auc_t50max <- 0.477
    label("Power exponent of AUC_ENTECAVIR/100 on TDay50 (unitless)") # Table 7 'Effect of AUC on TDay50' theta15 = 0.477
    cov_alt_t50max <- 0.386
    label("Power exponent of ALT/30 on TDay50 (unitless)") # Table 7 'Effect of ALT on TDay50' theta18 = 0.386

    # Bare (linear) form: the RespMax random effect is additive, so no log transform.
    imax <- 9.26
    label("Maximal decline RespMax at AUC 100 ug*h/L and unit ALT-normalized baseline viral load (log10 copies/mL)") # Table 7 'RespMax (change from baseline viral load (log10(copies/mL))' theta13 = 9.26
    cov_auc_imax <- 0.222
    label("Power exponent of AUC_ENTECAVIR/100 on RespMax (unitless)") # Table 7 'Effect of AUC on RespMax' theta16 = 0.222
    cov_hbv_vload_alt_imax <- -0.0511
    label("Power exponent of log10(HBV_VLOAD)/ALT on RespMax (unitless)") # Table 7 'Effect of ALT normalized baseline viral load on Respmax' theta17 = -0.0511

    # etalt50max: Table 7 'IIV TDay50 (%CV)' 61.73, read as 100 * sqrt(omega^2).
    # etaimax: Table 7 'IIV RespMax (additive)' 0.928, read as the SD of an
    # additive eta on RespMax (log10 copies/mL), variance 0.928^2.
    # Covariance = Table 7 'Corr (TDay50,RespMax)' 0.487 * 0.6173 * 0.928.
    etalt50max + etaimax ~ c(
      0.3810593,
      0.2789801, 0.8611840
    )

    addSd <- 0.652
    label("Additive residual error (log10 copies/mL)") # Table 7 'Residual error (log10(copies/mL)' theta14 = 0.652
  })

  model({
    # Review p. 51, equations under Table 7.
    t50max <- exp(lt50max + etalt50max) *
      (AUC_ENTECAVIR / 100)^cov_auc_t50max *
      (ALT / 30)^cov_alt_t50max

    # Table 7 labels the RespMax IIV 'additive'; the '* exp(eta5)' printed in
    # the equation is not followed (see the vignette).
    imax_i <- imax *
      (AUC_ENTECAVIR / 100)^cov_auc_imax *
      (log10(HBV_VLOAD) / ALT)^cov_hbv_vload_alt_imax +
      etaimax

    # Inhibitory Emax in elapsed time with E0 fixed to 0 (Review p. 42):
    # a negative change from baseline that approaches -RespMax.
    d_viral_load <- -imax_i * t / (t50max + t)
    d_viral_load ~ add(addSd)
  })
}
