FDA_2012_temsirolimus <- function() {
  description <- paste(
    "Two-compartment population PK model for whole-blood temsirolimus after",
    "60-minute weekly intravenous infusions in pediatric patients (28 days to",
    "21 years) with relapsed or refractory solid tumors, from the FDA Office",
    "of Clinical Pharmacology pediatric exclusivity review of NDA 022088",
    "Supplement 014 (Torisel, signed May 2012; sponsor Wyeth report RPT-10021",
    "run171 on Study 3066K1-139-US, reproduced by the FDA pharmacometrics",
    "reviewer). Clearance scales as a power function of body weight (reference",
    "70 kg, exponent 0.413) and administered flat dose (reference 75 mg,",
    "exponent 0.505); peripheral volume scales with flat dose (exponent",
    "0.483); inter-compartmental clearance scales with body weight (exponent",
    "0.953). Log-normal IIV on CL, V1, V2 (with CL-V1 and V1-V2 correlations)",
    "and Q; log-normal residual error on whole-blood concentrations. Companion",
    "sirolimus active-metabolite model: FDA_2012_temsirolimus_sirolimus."
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Office of Clinical Pharmacology",
    "(Fourie Zirkelbach J, Liu Q, Yu J, Garnett CE). Clinical Pharmacology",
    "and Pharmacometrics Review, NDA 022088 Supplement 014 (SDN 353,",
    "Efficacy Supplement, Pediatric Exclusivity; Torisel / temsirolimus",
    "injection, Wyeth), submission date 2011-12-02, signed 2012-05-07 and",
    "2012-05-08 (Reference ID 3127384; listed on Drugs@FDA under NDA 022088",
    "ORIG-1 original approval 2007-05-30). Study 3066K1-139-US, Sponsor",
    "Population Pharmacokinetics Report RPT-10021 (run171), Section 6.2",
    "and Table 10 (pp. 25-26).",
    "URL: https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/022088_temsirolimus_clinpharm_bpca.pdf",
    sep = " "
  )
  vignette <- "FDA_2012_temsirolimus"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ng/mL"
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power scaling on CL with exponent 0.413 and on Q with exponent",
        "0.953, referenced to 70 kg (Table 10 footnotes b and d, p. 26).",
        "Figure 9 (p. 28) spans approximately 10-90 kg across the pediatric",
        "cohort."
      ),
      source_name = "WT"
    ),
    DOSE = list(
      description = "Administered flat intravenous temsirolimus dose per weekly infusion",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Use case (a) of the canonical DOSE register entry (per-subject or",
        "per-administration flat dose in mg). Power scaling on CL (exponent",
        "0.505) and V2 (exponent 0.483), referenced to 75 mg (Table 10",
        "footnotes b and c, p. 26; Figure 9 x-axis 'Dose (mg)', p. 28).",
        "In Part 2 (75 mg/m^2, BSA 0.54-2.01 m^2), flat doses spanned",
        "approximately 40-150 mg. Captures less-than-dose-proportional",
        "temsirolimus exposure attributed to saturable blood-cell binding."
      ),
      source_name = "Dose"
    )
  )

  compartmentData <- list(
    central = list(
      analyte = "temsirolimus",
      units = "mg",
      specimen = "whole blood",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "temsirolimus",
      units = "mg",
      specimen = "whole blood",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 55L,
    n_observations = 399L,
    n_studies = 1L,
    studies = "Wyeth Protocol 3066K1-139-US (open-label 2-part Phase 1/2 trial; Part 1 dose escalation N = 19, Part 2 efficacy N = 52 enrolled with 35 multiple-dose PK subjects; Sponsor PPK Report RPT-10021).",
    age_range = "28 days to 21 years (Part 1 PK n = 19: 4-21 years, median 11, mean 12 SD 6; Part 2 multiple-dose PK n = 35: 28 days-21 years, median 8, mean 10 SD 6; Tables 1 and 4)",
    bsa_range = "0.54-2.01 m^2 (Part 1 n = 19: 0.65-2.00, mean 1.26 SD 0.46; Part 2 n = 35: 0.54-2.01, mean 1.17 SD 0.52; Tables 1 and 4)",
    weight_range = "Not tabulated in review; Figure 9 spans approximately 10-90 kg",
    sex_female_pct = 33.3,
    race_ethnicity = "Not reported in the FDA review",
    disease_state = "Pediatric patients with relapsed or refractory solid tumors (Part 2 cohorts: high-grade glioma, neuroblastoma, rhabdomyosarcoma)",
    dose_range = "10, 25, 75, and 150 mg/m^2 (Part 1) and 75 mg/m^2 (Part 2) IV over 60 min once weekly in 3-week cycles",
    regions = "United States / international (Protocol 3066K1-139-US)",
    notes = paste(
      "Table 9 (p. 25): 55 subjects, 485 post-dose whole-blood samples",
      "available (3 not reported, 23 outliers excluded, 60 [12.4%] < LLOQ",
      "of 0.25 ng/mL, 399 >= LLOQ included). Sex counts from Part 1 (11 M,",
      "8 F; p. 6) and Part 2 PK (25 M, 10 F; p. 11) give 18/54 (33.3%)",
      "female. Part 2 age breakdown (Section 6.1, p. 20): 2 infants/toddlers",
      "(28 days-23 months), 20 children (2-11 years), 8 adolescents",
      "(12-18 years), 5 young adults (19-21 years). Fitted by sponsor (Wyeth,",
      "RPT-10021 run171) and reproduced by FDA reviewer in NONMEM 7.2",
      "(Section 7.1.2, p. 35)."
    )
  )

  ini({
    # Structural PK parameters at 70 kg body weight and 75 mg flat dose
    # (FDA review Table 10, p. 26; Sponsor Report RPT-10021 p. 36, run171).
    lcl <- log(20.3); label("Clearance at 70 kg and 75 mg dose (L/h)") # Table 10 (p. 26), theta1: CL = 20.3 L/hr (RSE 22%)
    lvc <- log(44.1); label("Central volume of distribution (L)") # Table 10 (p. 26), theta2: V1 = 44.1 L (RSE 18.1%)
    lvp <- log(232);  label("Peripheral volume of distribution at 75 mg dose (L)") # Table 10 (p. 26), theta3: V2 = 232 L (RSE 12.4%)
    lq  <- log(22.5); label("Inter-compartmental clearance at 70 kg (L/h)") # Table 10 (p. 26), theta4: Q = 22.5 L/hr (RSE 23.7%)

    # Covariate power exponents (Table 10, p. 26, footnotes b-d).
    cov_wt_cl   <- 0.413; label("Power exponent of body weight on CL (unitless)") # Table 10 (p. 26), theta6: WT on CL = 0.413 (RSE 43.8%), footnote b
    cov_dose_cl <- 0.505; label("Power exponent of administered dose on CL (unitless)") # Table 10 (p. 26), theta9: Dose on CL = 0.505 (RSE 27.3%), footnote b
    cov_dose_vp <- 0.483; label("Power exponent of administered dose on peripheral volume (unitless)") # Table 10 (p. 26), theta25: Dose on V2 = 0.483 (RSE 18.9%), footnote c
    cov_wt_q    <- 0.953; label("Power exponent of body weight on Q (unitless)") # Table 10 (p. 26), theta30: WT on Q = 0.953 (RSE 19.7%), footnote d

    # Inter-individual variability (Table 10, p. 26; exponential error model,
    # Section 6.2.2, p. 25). CV% converted via omega^2 = log(CV^2 + 1):
    #   CL: 57.0%  -> log(0.570^2 + 1) = 0.281337 (RSE 32.6%)
    #   V1: 109.5% -> log(1.095^2 + 1) = 0.788014 (RSE 28.1%)
    #   V2: 52.4%  -> log(0.524^2 + 1) = 0.242614 (RSE 43.3%)
    #   Q:  32.2%  -> log(0.322^2 + 1) = 0.098654 (RSE 128.8%)
    # Correlations reported in Table 10:
    #   r(CL, V1) = 0.339 -> cov = 0.339 * sqrt(0.281337 * 0.788014) = 0.159617
    #   r(V1, V2) = 0.881 -> cov = 0.881 * sqrt(0.788014 * 0.242614) = 0.385213
    # Correlation between CL and V2 is not printed in Table 10 and is held
    # at 0 (the resulting 3x3 covariance matrix is strictly positive definite,
    # eigenvalues 1.015, 0.276, 0.021).
    etalcl + etalvc + etalvp ~ c(
      0.281337,
      0.159617, 0.788014,
      fixed(0), 0.385213, 0.242614
    ) # Table 10 (p. 26): BSV CL 57.0%, V1 109.5%, V2 52.4%; r(CL,V1)=0.339, r(V1,V2)=0.881; r(CL,V2) not reported
    etalq ~ 0.098654 # Table 10 (p. 26), eta4: BSV of Q = 32.2% CV (RSE 128.8%)

    # Residual error: proportional error on log-transformed whole-blood
    # concentrations (Section 6.2.2, p. 25; Table 10 theta5, p. 26),
    # encoded as log-normal in nlmixr2 so simulated concentrations stay
    # strictly positive.
    expSd <- 0.645; label("Log-normal residual error SD on whole-blood concentration (unitless)") # Table 10 (p. 26), theta5: Proportional residual error = 64.5% CV (RSE 5.4%) on log-transformed concentrations
  })

  model({
    # Individual PK parameters (Table 10 footnotes b-d, p. 26)
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl * (DOSE / 75)^cov_dose_cl
    vc <- exp(lvc + etalvc)
    vp <- exp(lvp + etalvp) * (DOSE / 75)^cov_dose_vp
    q  <- exp(lq  + etalq)  * (WT / 70)^cov_wt_q

    # Micro-constants
    kel <- cl / vc
    k12 <- q  / vc
    k21 <- q  / vp

    # Two-compartment IV disposition (doses enter central as 1-h IV infusions)
    d/dt(central)     <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-                  k12 * central - k21 * peripheral1

    # Whole-blood temsirolimus concentration (mg / L * 1000 = ng/mL = ug/L)
    Cc <- central / vc * 1000
    Cc ~ lnorm(expSd)
  })
}
