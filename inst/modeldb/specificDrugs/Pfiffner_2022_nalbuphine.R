Pfiffner_2022_nalbuphine <- function() {
  description <- paste(
    "Two-compartment intravenous and intranasal population PK model of",
    "nalbuphine in infants aged 1-3 months with fever without a source",
    "requiring procedural pain management (Pfiffner 2022, NCT03059511;",
    "n = 38 infants in primary analysis: 15 IV 0.05 mg/kg, 23 intranasal",
    "0.1 mg/kg via mucosal atomization device). Disposition uses linear",
    "elimination (CL), central volume (V1), fixed intercompartmental",
    "clearance (Q = 15.4 L/h from the IV-only fit), and peripheral volume",
    "fixed to twice the individual reference-weight central volume",
    "(V2wt = 2 * V1_TV per the published Monolix structural model code in",
    "Supplementary Material 1, referencing Jaillon 1989). Allometric body",
    "weight scaling is centered on 5 kg with fixed exponents of 0.75 on CL",
    "and Q and 1 on V1. Intranasal absorption is first-order (ka = 0.81 1/h)",
    "with bioavailability F = 0.41 into the depot compartment; IV doses",
    "enter central directly. Exponential between-subject variability is",
    "included on CL and V1 (propagating to V2 via V1_TV) with proportional",
    "residual error. Age and sex were screened and not retained (P > 0.05).",
    "Companion sequential exposure-pain response model in",
    "modellib('Pfiffner_2022_nalbuphine_pain').",
    sep = " "
  )
  reference <- paste(
    "Pfiffner M, Berger-Olah E, Vonbach P, Pfister M, Gotta V.",
    "Pharmacometric Analysis of Intranasal and Intravenous Nalbuphine to",
    "Optimize Pain Management in Infants.",
    "Front Pediatr. 2022;10:837492.",
    "doi:10.3389/fped.2022.837492. PMID:35311056. PMCID:PMC8926166.",
    "Fixed V2 = 2 * V1 ratio from Jaillon P, Gardin ME, Lecocq B, et al.",
    "Clin Pharmacol Ther. 1989;46:226-233. doi:10.1038/clpt.1989.130.",
    sep = " "
  )
  vignette <- "Pfiffner_2022_nalbuphine"
  dosing <- c("depot", "central")

  # Pfiffner 2022 reports serum nalbuphine concentrations in mcg/L (canonical
  # spelling ug/L; LLOQ 0.1 ug/L, ULOQ 2500 ug/L) and volumes in L, and the
  # published Monolix code computes Cc = Ac / V1wt with no scaling constant.
  # Expressing doses in ug therefore gives Cc directly in ug/L (= ng/mL):
  # for a 5 kg infant, 0.05 mg/kg IV = 250 ug into `central`, and
  # 0.1 mg/kg intranasal = 500 ug into `depot`.
  units <- list(time = "h", dosing = "ug", concentration = "ug/L")

  compartmentData <- list(
    depot = list(
      analyte = "nalbuphine",
      units = "ug",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "nalbuphine",
      units = "ug",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "nalbuphine",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Source column WEIGHT (Monolix regressor in Supplementary Material 1",
        "Code Final Model). Centered on 5 kg per the infant weight",
        "distribution (Table 1 primary analysis: IV median 4.7 kg, IQR",
        "4.3-6.0; intranasal median 5.0 kg, IQR 4.7-5.5; eligibility",
        ">= 3.0 kg). Scales CL and Q with exponent 0.75 and V1 with",
        "exponent 1. In the published Monolix code, V2wt = 2 * V1_TV does",
        "not carry the (WEIGHT / 5)^1 factor; see model() and vignette",
        "Assumptions and deviations.",
        sep = " "
      ),
      source_name = "WEIGHT"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Postnatal age",
      units = "days",
      type = "continuous",
      notes = paste(
        "Screened graphically against individual random effects on CL and V1",
        "(Supplementary Figure 2) and by likelihood ratio test; did not reduce",
        "IIV or improve model fit (P > 0.05; Results). Table 1 primary",
        "analysis: IV median 56 days (IQR 37-68.5), intranasal median 55 days",
        "(IQR 39-62.5). No point estimate reported.",
        sep = " "
      )
    ),
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Screened as 'gender' against individual random effects on CL and V1",
        "(Supplementary Figure 2) and by likelihood ratio test; did not reduce",
        "IIV or improve model fit (P > 0.05; Results). Table 1 primary",
        "analysis: 23/38 male (60.5%), 15/38 female (39.5%). No point",
        "estimate reported.",
        sep = " "
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 38L,
    n_studies = 1L,
    age_range = "29 days to 3 months (eligibility); IV median 56 days (IQR 37-68.5), intranasal median 55 days (IQR 39-62.5)",
    age_median = "56 days (IV) / 55 days (intranasal)",
    weight_range = ">= 3.0 kg (eligibility); IV median 4.7 kg (IQR 4.3-6.0), intranasal median 5.0 kg (IQR 4.7-5.5)",
    weight_median = "4.7 kg (IV) / 5.0 kg (intranasal)",
    sex_female_pct = 39.5,
    disease_state = paste(
      "Infants aged 29 days to 3 months with fever without a source requiring",
      "interventional pain management for diagnostic procedures (venous",
      "access, urinary catheterization, lumbar puncture); preterm infants",
      "and infants with kidney or liver disease were excluded.",
      sep = " "
    ),
    dose_range = "Single dose of 0.05 mg/kg IV (n = 15) or 0.1 mg/kg intranasal (n = 23) nalbuphine (Nalbuphin OrPha 20 mg/2 mL; intranasal atomized via MAD 300)",
    regions = "Switzerland (University Children's Hospital Zurich, interdisciplinary emergency department, 2017-2018)",
    notes = paste(
      "Baseline demographics per Pfiffner 2022 Table 1 (ClinicalTrials.gov",
      "NCT03059511). Out of 52 enrolled infants (26 IV, 26 intranasal), 48",
      "had >= 1 serum concentration measured (15, 30, and 120-180 min",
      "post-dose; LC-MS/MS LLOQ 0.1 ug/L, ULOQ 2500 ug/L). Ten subjects",
      "were excluded from the primary analysis (3 rising post-IV",
      "concentrations, 7 implausible concentrations > 60 ug/L), leaving 38",
      "subjects. Final PK model fitted in Monolix 2018R2 and refitted in",
      "Monolix 2020R1.",
      sep = " "
    )
  )

  ini({
    # Structural PK parameters for a 5 kg infant (Pfiffner 2022 Table 2,
    # Primary analysis column, n = 38 individuals; structural equations from
    # Supplementary Material 1 'Code Final Model').
    lfdepot   <- log(0.41);       label("Intranasal bioavailability F (fraction)")                                  # Pfiffner 2022 Table 2 Primary analysis 'F' = 0.41 (95% CI 0.26-0.56, RSE 18.5%)
    lka       <- log(0.81);       label("Intranasal first-order absorption rate constant ka (1/h)")                 # Pfiffner 2022 Table 2 Primary analysis 'ka [h-1]' = 0.81 (95% CI 0.53-1.09, RSE 17.6%)
    lcl       <- log(10.3);       label("Elimination clearance CL for a 5 kg infant (L/h)")                         # Pfiffner 2022 Table 2 Primary analysis 'CL [L/h] for 5 kg infant' = 10.3 (95% CI 6.2-14.4, RSE 20.2%)
    lvc       <- log(12.2);       label("Central volume of distribution V1 for a 5 kg infant (L)")                  # Pfiffner 2022 Table 2 Primary analysis 'V1 [L] for 5 kg infant' = 12.2 (95% CI 5.8-18.6, RSE 26.7%)
    lvp_ratio <- fixed(log(2));   label("Ratio of peripheral volume V2 to V1_TV, from Jaillon 1989 (unitless)")     # Pfiffner 2022 Table 2 'V2 [L]: Fixed to 2 x V1'; Supplement 1 'V2wt = 2*V1_TV'
    lq        <- fixed(log(15.4)); label("Intercompartmental clearance Q for a 5 kg infant, from IV-only fit (L/h)") # Pfiffner 2022 Table 2 'Q [L/h] for 5 kg infant' = 15.4 fix; Results p. 4

    # Allometric weight scaling exponents, centered on 5 kg (Methods
    # 'Covariate Analysis' and Supplement 1 'Code Final Model').
    cov_wt_cl_q <- fixed(0.75);     label("Allometric body-weight exponent on CL and Q (unitless)")                   # Pfiffner 2022 Methods 'fixed exponents of 0.75 and 1'; Supplement 1 '(WEIGHT/5)^0.75'
    cov_wt_vc   <- fixed(1);        label("Allometric body-weight exponent on V1 (unitless)")                         # Pfiffner 2022 Methods 'fixed exponents of 0.75 and 1'; Supplement 1 '(WEIGHT/5)^1'

    # Inter-individual variability (Pfiffner 2022 Table 2 Primary analysis).
    # Table 2 reports omega (the SD of the log-normal random effect) alongside
    # CV = sqrt(exp(omega^2) - 1); internal variances are omega^2.
    etalcl ~ 0.461041             # Pfiffner 2022 Table 2 Primary analysis 'omega_CL' = 0.679 (CV = 77%, RSE 21.9%); 0.679^2 = 0.461041
    etalvc ~ 0.876096             # Pfiffner 2022 Table 2 Primary analysis 'omega_V1' = 0.936 (CV = 118%, RSE 15.3%); 0.936^2 = 0.876096

    # Residual unexplained variability: proportional error (Pfiffner 2022
    # Table 2 Primary analysis).
    propSd <- 0.353;              label("Proportional residual error (fraction)")                                   # Pfiffner 2022 Table 2 Primary analysis 'Res. Error' = 0.353 (RSE 10.1%)
  })

  model({
    # Individual parameters following Supplement 1 Monolix 'Code Final Model':
    #   CLwt = CL_TV * (WEIGHT / 5)^0.75
    #   V1wt = V1_TV * (WEIGHT / 5)^1
    #   Qwt  = Q_TV  * (WEIGHT / 5)^0.75
    #   V2wt = 2 * V1_TV
    # In Monolix, V1_TV is an input parameter carrying etalvc, so V2wt shares
    # etalvc with V1wt and omits the (WT / 5)^1 weight factor (code outranks
    # prose; documented in vignette Assumptions and deviations).
    fdepot <- exp(lfdepot)
    ka     <- exp(lka)
    cl     <- exp(lcl + etalcl) * (WT / 5)^cov_wt_cl_q
    vc_tv  <- exp(lvc + etalvc)
    vc     <- vc_tv * (WT / 5)^cov_wt_vc
    q      <- exp(lq) * (WT / 5)^cov_wt_cl_q
    vp     <- vc_tv * exp(lvp_ratio)

    # Micro-constants (Supplement 1: k = CLwt/V1wt, k12 = Qwt/V1wt, k21 = Qwt/V2wt)
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Two-compartment ODEs: IV doses enter `central` directly (F = 1),
    # intranasal doses enter `depot` with bioavailability fdepot and rate ka.
    d/dt(depot)       <- -ka * depot
    d/dt(central)     <-  ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-                               k12 * central - k21 * peripheral1

    f(depot) <- fdepot

    # Serum nalbuphine concentration in ug/L (amounts in ug, volumes in L)
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
