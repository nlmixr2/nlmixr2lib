FDA_2013_vigabatrin <- function() {
  description <- paste(
    "Two-compartment population PK model with first-order elimination and",
    "five-compartment transit absorption for oral vigabatrin (Sabril) in adults",
    "and children with refractory complex partial seizures and children with",
    "infantile spasms, fitted by the sponsor (Lundbeck) in NONMEM 7.2 (FOCE) to",
    "seven pooled studies (18, 24, 25, 97, 118, 192, 221) and reproduced in the",
    "FDA Clinical Pharmacology Review of NDA 20-427 S011 / 22-006 S012 (2013).",
    "The transit rate constant ktr rises with age (power 0.3, reference 28",
    "years); CL/F rises with creatinine clearance (power 0.538, reference 100",
    "mL/min) and carries exponential shifts for pediatric studies 118, 192 and",
    "221; Vc/F, Q/F and Vp/F scale with body weight (reference 70 kg).",
    "Interindividual variability is on ktr, the elimination rate constant k",
    "(CL/F = k * Vc/F) and Vc/F; inter-occasion variability on ktr and on the",
    "relative bioavailability applies to the infantile-spasms study 97 only.",
    "Residual error is proportional with a separate SD for each of the seven",
    "studies. The same model is published as Nielsen 2014.",
    sep = " "
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research. Clinical Pharmacology Review (Pediatric, BPCA) for Sabril",
    "(vigabatrin), NDA 20-427 S011 / NDA 22-006 S012 (refractory complex partial",
    "seizures in pediatric patients aged 10 years and above), sponsor Lundbeck",
    "Inc., submission date April 26, 2013, review signed October 1, 2013",
    "(Reference ID 3382400). Sponsor's population PK analysis (report",
    "study-1533a), Section 3, pp. 20-24, Table 13.",
    "URL: https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/020427s011,s012_VIGABATRIN_CLINPHARM_BPCA.pdf .",
    "Same model published as: Nielsen JC, Kowalski KG, Karim A, Patel M, Wesche",
    "DL, Tolbert D. Population pharmacokinetics analysis of vigabatrin in adults",
    "and children with epilepsy and children with infantile spasms. Clin",
    "Pharmacokinet. 2014;53(11):1019-1031. doi:10.1007/s40262-014-0172-z.",
    sep = " "
  )
  vignette <- "FDA_2013_vigabatrin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- c("depot")

  compartmentData <- list(
    depot = list(
      analyte = "vigabatrin",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    transit1 = list(
      analyte = "vigabatrin",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    transit2 = list(
      analyte = "vigabatrin",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    transit3 = list(
      analyte = "vigabatrin",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    transit4 = list(
      analyte = "vigabatrin",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "vigabatrin",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "vigabatrin",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect on the transit rate constant, ktr = 11.4 * (AGE/28)^0.3",
        "(Review p. 22, first equation; Table 13 'AGE on ktr' = 0.3). Younger",
        "patients absorb more slowly. Reference 28 years is the pooled median",
        "age (Table 12). Pooled range 0.617-63 years."
      ),
      source_name = "AGE"
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effects on Vc/F (0.406), Q/F (0.692) and Vp/F (1.03), reference",
        "70 kg (Review p. 22; Table 13 rows 'WTKG on ...'). Pooled range",
        "5.4-138 kg (Table 12)."
      ),
      source_name = "WTKG"
    ),
    CRCL = list(
      description = "Creatinine clearance, raw (not BSA-normalized)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect on CL/F, (CRCL/100)^0.538 (Review p. 22; Table 13 'CRCL",
        "on CL/F' = 0.538). Calculated in the analysis dataset with the",
        "Cockcroft-Gault (adults) or Schwartz (children) formula (Review p. 23)",
        "and reported in mL/min (Table 12; pooled median 106, range 19.7-283).",
        "For infants without serum creatinine the sponsor substituted the",
        "Rhodin 2009 GFR prediction from age and weight (Review pp. 23-24); the",
        "vignette shows how."
      ),
      source_name = "CRCL"
    ),
    STUDY_118 = list(
      description = "1 = subject in pediatric rCPS Study 118 (071754PRO118); 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (adult studies 18, 24, 25 and the infantile-spasms study 97)",
      notes = paste(
        "Exponential shift on CL/F, exp(-0.644) (Table 13 'Study 118 on CL/F'),",
        "and selects the Study 118 proportional residual SD. Trough samples",
        "with no recorded sampling or last-dose time (Review p. 20)."
      ),
      source_name = "IST118"
    ),
    STUDY_192 = list(
      description = "1 = subject in pediatric rCPS Study 192 (071754PRO192); 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (adult studies 18, 24, 25 and the infantile-spasms study 97)",
      notes = paste(
        "Exponential shift on CL/F, exp(-0.385) (Table 13 'Study 192 on CL/F'),",
        "and selects the Study 192 proportional residual SD."
      ),
      source_name = "IST192"
    ),
    STUDY_221 = list(
      description = "1 = subject in pediatric rCPS Study 221 (071754PRO221); 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (adult studies 18, 24, 25 and the infantile-spasms study 97)",
      notes = paste(
        "Exponential shift on CL/F, exp(-0.608) (Table 13 'Study 221 on CL/F'),",
        "and selects the Study 221 proportional residual SD."
      ),
      source_name = "IST221"
    ),
    STUDY_18 = list(
      description = "1 = subject in adult intensive-sampling Study 18 (71754-2-C-018); 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = "0",
      notes = "Selects the Study 18 proportional residual SD (Table 13 'RV - Study 18' = 0.188). No effect on the structural parameters.",
      source_name = "STUDY"
    ),
    STUDY_24 = list(
      description = "1 = subject in adult rCPS Study 24 (71754-3-C-024); 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = "0",
      notes = "Selects the Study 24 proportional residual SD (Table 13 'RV - Study 24' = 0.392). No effect on the structural parameters.",
      source_name = "STUDY"
    ),
    STUDY_25 = list(
      description = "1 = subject in adult rCPS Study 25 (71754-3-C-025); 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = "0",
      notes = "Selects the Study 25 proportional residual SD (Table 13 'RV - Study 25' = 0.377). No effect on the structural parameters.",
      source_name = "STUDY"
    ),
    STUDY_97 = list(
      description = "1 = subject in infantile-spasms Study 97; 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = "0",
      notes = paste(
        "Switches on the inter-occasion variability on ktr and on the relative",
        "bioavailability F1 (Table 13 'IOV - ktr for Study 97', 'IOV - F1 for",
        "Study 97') and selects the Study 97 proportional residual SD (0.275).",
        "Study 97 sampled intensively over the first five days of once-daily",
        "dosing (Table 11)."
      ),
      source_name = "STUDY"
    ),
    OCC = list(
      description = "Occasion index within subject",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Consumed by the ini() nesting 'etaiov_lktr ~ ... | OCC' and",
        "'etaiov_lfdepot ~ ... | OCC'. The occasion eta enters ktr and F1 only",
        "when STUDY_97 = 1. The review does not define an occasion; one",
        "occasion per dosing day is assumed (see the vignette). rxode2 draws the",
        "occasion effect per subject and occasion only when at least one",
        "subject has two or more OCC levels, so give every event table at",
        "least two levels."
      ),
      source_name = "OCC"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 342L,
    n_studies = 7L,
    age_range = "0.617-63 years (median 28)",
    weight_range = "5.4-138 kg (median 65.3)",
    sex_female_pct = 49.6,
    race_ethnicity = c(White = 90.54, Black = 4.01, Asian = 2.00, Missing = 3.44),
    disease_state = paste(
      "Adults with refractory complex partial seizures (studies 18, 24, 25),",
      "children with refractory complex partial seizures (studies 118, 192,",
      "221) and children with infantile spasms (study 97)."
    ),
    dose_range = "Oral vigabatrin, titrated; adults up to 6 g/day, children by weight band or mg/kg.",
    renal_function = "Creatinine clearance 19.7-283 mL/min (median 106)",
    regions = "not reported",
    notes = paste(
      "Review Table 12 lists 349 patients with PK data (studies 18: 12, 24:",
      "92, 25: 126, 97: 12, 118: 53, 192: 27, 221: 27); the final model",
      "excluded the 7 patients without creatinine clearance (Table 13 footnote",
      "a), leaving 342. Demographics are the Table 12 totals of 349."
    )
  )

  ini({
    lktr <- log(11.4)
    label("Transit rate constant for a 28-year-old (1/h)") # Table 13 'ktr [1/hr]' = 11.4 (95% CI 9.24-13.5)
    cov_age_ktr <- 0.3
    label("Power exponent of AGE/28 on ktr (unitless)") # Table 13 'AGE on ktr' = 0.3 (95% CI 0.172-0.429)

    lcl <- log(6.52)
    label("Apparent clearance CL/F at CRCL 100 mL/min, adult and Study 97 reference (L/h)") # Table 13 'CL/F [L/hr]' = 6.52 (95% CI 6.16-6.89)
    cov_crcl_cl <- 0.538
    label("Power exponent of CRCL/100 on CL/F (unitless)") # Table 13 'CRCL on CL/F' = 0.538 (95% CI 0.445-0.632)
    cov_study_118_cl <- -0.644
    label("Exponential shift on CL/F for Study 118 (unitless)") # Table 13 'Study 118 on CL/F' = -0.644 (95% CI -0.766 to -0.522)
    cov_study_192_cl <- -0.385
    label("Exponential shift on CL/F for Study 192 (unitless)") # Table 13 'Study 192 on CL/F' = -0.385 (95% CI -0.498 to -0.273)
    cov_study_221_cl <- -0.608
    label("Exponential shift on CL/F for Study 221 (unitless)") # Table 13 'Study 221 on CL/F' = -0.608 (95% CI -0.721 to -0.496)

    lvc <- log(23.9)
    label("Apparent central volume Vc/F at 70 kg (L)") # Table 13 'Vc/F [L]' = 23.9 (95% CI 20.9-26.9)
    cov_wt_vc <- 0.406
    label("Power exponent of WT/70 on Vc/F (unitless)") # Table 13 'WTKG on Vc/F' = 0.406 (95% CI 0.248-0.564)

    lq <- log(3.59)
    label("Apparent intercompartmental clearance Q/F at 70 kg (L/h)") # Table 13 'Q/F [L/hr]' = 3.59 (95% CI 2.95-4.24)
    cov_wt_q <- 0.692
    label("Power exponent of WT/70 on Q/F (unitless)") # Table 13 'WTKG on Q/F' = 0.692 (95% CI 0.232-1.15)

    lvp <- log(32.3)
    label("Apparent peripheral volume Vp/F at 70 kg (L)") # Table 13 'Vp/F [L]' = 32.3 (95% CI 25.3-39.2)
    cov_wt_vp <- 1.03
    label("Power exponent of WT/70 on Vp/F (unitless)") # Table 13 'WTKG on Vp/F' = 1.03 (95% CI 0.751-1.31)

    lfdepot <- fixed(log(1))
    label("Relative bioavailability F1 (fraction)") # Review p. 22, 'F1 = 1 * exp(kappa)'; only the occasion eta is estimated

    # Table 13 reports each random effect as log(omega), the natural log of its
    # standard deviation ('%CV' = 100 * exp(log omega)); variance = exp(2 * log omega).
    etalktr ~ 0.0584257 # Table 13 'IIV - ktr (log omega)' = -1.42 (24.2% CV); exp(2 * -1.42)
    etalkel ~ 0.0214936 # Table 13 'IIV - k (log omega)' = -1.92 (14.7% CV); exp(2 * -1.92); eta on the elimination rate constant k = CL/F / Vc/F
    etalvc ~ 0.0320647 # Table 13 'IIV - Vc/F (log omega)' = -1.72 (18% CV); exp(2 * -1.72)
    etaiov_lktr ~ 0.337564 | OCC # Table 13 'IOV - ktr for Study 97 (log kappa)' = -0.543 (58.1% CV); exp(2 * -0.543)
    etaiov_lfdepot ~ 0.0728029 | OCC # Table 13 'IOV - F1 for Study 97 (log kappa)' = -1.31 (26.9% CV); exp(2 * -1.31)

    propSd_Cc_study18 <- 0.188
    label("Proportional residual SD, Study 18 (fraction)") # Table 13 'RV - Study 18 (sigma)' = 0.188 (18.8% CV)
    propSd_Cc_study24 <- 0.392
    label("Proportional residual SD, Study 24 (fraction)") # Table 13 'RV - Study 24 (sigma)' = 0.392 (39.2% CV)
    propSd_Cc_study25 <- 0.377
    label("Proportional residual SD, Study 25 (fraction)") # Table 13 'RV - Study 25 (sigma)' = 0.377 (37.7% CV)
    propSd_Cc_study97 <- 0.275
    label("Proportional residual SD, Study 97 (fraction)") # Table 13 'RV - Study 97 (sigma)' = 0.275 (27.5% CV)
    propSd_Cc_study118 <- 0.87
    label("Proportional residual SD, Study 118 (fraction)") # Table 13 'RV - Study 118 (sigma)' = 0.87 (87% CV)
    propSd_Cc_study192 <- 0.615
    label("Proportional residual SD, Study 192 (fraction)") # Table 13 'RV - Study 192 (sigma)' = 0.615 (61.5% CV)
    propSd_Cc_study221 <- 0.571
    label("Proportional residual SD, Study 221 (fraction)") # Table 13 'RV - Study 221 (sigma)' = 0.571 (57.1% CV)
  })

  model({
    # Review p. 22 equations. Occasion etas apply in Study 97 only.
    iov_ktr <- STUDY_97 * etaiov_lktr
    iov_f <- STUDY_97 * etaiov_lfdepot

    ktr <- exp(lktr + etalktr + iov_ktr) * (AGE / 28)^cov_age_ktr

    # Typical values; IIV sits on k and Vc/F, so CL/F_i = k_i * Vc/F_i.
    cl_tv <- exp(
      lcl +
        cov_study_118_cl * STUDY_118 +
        cov_study_192_cl * STUDY_192 +
        cov_study_221_cl * STUDY_221
    ) *
      (CRCL / 100)^cov_crcl_cl
    vc_tv <- exp(lvc) * (WT / 70)^cov_wt_vc

    kel <- cl_tv / vc_tv * exp(etalkel)
    vc <- vc_tv * exp(etalvc)
    cl <- kel * vc
    q <- exp(lq) * (WT / 70)^cov_wt_q
    vp <- exp(lvp) * (WT / 70)^cov_wt_vp

    k12 <- q / vc
    k21 <- q / vp

    # Dose enters compartment 1 (depot); five equal ktr steps reach central.
    d/dt(depot) <- -ktr * depot
    d/dt(transit1) <- ktr * depot - ktr * transit1
    d/dt(transit2) <- ktr * transit1 - ktr * transit2
    d/dt(transit3) <- ktr * transit2 - ktr * transit3
    d/dt(transit4) <- ktr * transit3 - ktr * transit4
    d/dt(central) <- ktr * transit4 - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- exp(lfdepot + iov_f)

    Cc <- central / vc

    propSd <- propSd_Cc_study18 * STUDY_18 +
      propSd_Cc_study24 * STUDY_24 +
      propSd_Cc_study25 * STUDY_25 +
      propSd_Cc_study97 * STUDY_97 +
      propSd_Cc_study118 * STUDY_118 +
      propSd_Cc_study192 * STUDY_192 +
      propSd_Cc_study221 * STUDY_221
    Cc ~ prop(propSd)
  })
}
