FDA_2007_terbinafine <- function() {
  description <- paste(
    "Four-compartment population PK model for oral terbinafine with zero-order",
    "input directly into the central compartment in pediatric patients aged 3",
    "to 12 years with tinea capitis and healthy adult subjects (FDA NDA 022071",
    "Pediatric Clinical Pharmacology Review, 2007; sponsor Novartis final",
    "model, Run novfnlnovbp037iwxs_5, Studies W352, C2101, T201, P101, and",
    "SF0056). Apparent clearance and central volume scale allometrically on",
    "body weight (reference 42.81 kg; estimated exponents 0.340 and 0.325),",
    "and mini-tablet administration adds 0.366 h to zero-order input duration",
    "D1 (1.996 h vs 1.63 h for conventional tablets). Peripheral-to-central",
    "rate constants are ordered via estimated positive increments (k31 = k41 +",
    "dk31, k21 = k31 + dk21); correlated IIV on CL/F and V/F plus diagonal IIV",
    "on k14, k13, and k12; combined proportional and additive residual error."
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and Research.",
    "Office of Clinical Pharmacology Review (Pediatric Clinical Pharmacology",
    "Review, PREA), NDA 022071 (NDA 22-071, ORIG-1), Lamisil (terbinafine",
    "hydrochloride) Mini-tablets 125 mg and 187.5 mg, Novartis Pharmaceuticals",
    "Corporation; Clinical Pharmacology reviewer Abimbola Adebowale, team leader",
    "Sue-Chih Lee, Pharmacometrics reviewers Abimbola Adebowale and Atul",
    "Bhattaram, Pharmacometrics team leader Yaning Wang; submissions dated",
    "2006-09-08, 2006-12-04, 2006-12-05, and 2007-03-20, review signed",
    "2007-06-11, decision date 2007-09-28. Section 4.3 Consult Reviews",
    "(Pharmacometrics Review, Sponsor Report RANVR050-051), document pp. 65-79",
    "(PDF pp. 50-64): Figure 3 (p. 72), Table 4 'Final population",
    "pharmacokinetic parameter estimates (Run novfnlnovbp037iwxs_5)'",
    "(pp. 75-76).",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/022071_Terbinafine_Clinpharm_PREA.pdf",
    sep = " "
  )
  vignette <- "FDA_2007_terbinafine"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    central = list(analyte = "terbinafine", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "terbinafine", units = "mg", specimen = "tissue", verified = TRUE),
    peripheral2 = list(analyte = "terbinafine", units = "mg", specimen = "tissue", verified = TRUE),
    peripheral3 = list(analyte = "terbinafine", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power covariate on CL/F and V/F normalized to 42.81 kg (Table 4",
        "footnotes a-d, p. 76; Discussion, p. 78). Pooled dataset range",
        "14.1-95 kg across 5 studies (Table 2, p. 68)."
      ),
      source_name = "WT"
    ),
    FORM_TERBINAFINE_MINITAB = list(
      description = "Oral formulation indicator (1 = terbinafine mini-tablets, 0 = conventional tablets)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (conventional oral terbinafine tablet)",
      notes = paste(
        "Additive effect on zero-order input duration D1: D1 = 1.63 + 0.366 =",
        "1.996 h for mini-tablets (Study C2101, N = 16) vs 1.63 h for",
        "conventional tablets (Studies W352, T201, P101, SF0056, N = 97;",
        "Table 4 footnote e, p. 76). Note that demographics Table 2 (p. 69)",
        "prints tablet type as 1 = tablets and 2 = mini-tablets, whereas the",
        "final model equation codes mini-tablet as TAB = 1."
      ),
      source_name = "TAB"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Subject age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Tested as an alternative to WT in base model selection and screened",
        "on CL/F and V/F; did not improve the fit over WT and was not retained",
        "(pp. 69, 75)."
      ),
      source_name = "AGE"
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Tested as an alternative to WT in base model selection and screened",
        "on CL/F and V/F; did not improve the fit over WT and was not retained",
        "(pp. 69, 75)."
      ),
      source_name = "BMI"
    ),
    HT = list(
      description = "Subject height",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Screened on CL/F and V/F during covariate selection (p. 69, p. 75);",
        "not retained in the final model."
      ),
      source_name = "HT"
    ),
    SEXF = list(
      description = "Sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "Screened on CL/F and V/F during covariate selection (p. 75); not",
        "retained in the final model. All 35 adult subjects in Studies P101",
        "and SF0056 were male; 29 of 78 pediatric subjects were female (Table 2,",
        "p. 69)."
      ),
      source_name = "SEX"
    ),
    DOSE_TERBINAFINE_MGKG = list(
      description = "Weight-adjusted daily oral terbinafine dose",
      units = "mg/kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Screened on CL/F and V/F during covariate selection (pp. 69, 75);",
        "not retained in the final model. Study medians ranged from 2.39 mg/kg",
        "in Study SF0056 to 6.1 mg/kg in Study W352 (Table 2, p. 69)."
      ),
      source_name = "WAD"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 113L,
    n_studies = 5L,
    n_observations = 2341L,
    age_range = "3-45 years (pediatric studies 3-12 years; adult studies 18-45 years)",
    weight_range = "14.1-95 kg",
    weight_median = "42.81 kg (reference weight in Table 4, stated as median weight on p. 78)",
    sex_female_pct = 25.7,
    disease_state = paste(
      "Pediatric patients with tinea capitis (N = 78 across Studies W352,",
      "C2101, and T201) and healthy adult volunteers (N = 35 across Studies",
      "P101 young-adult subgroup and SF0056)"
    ),
    dose_range = paste(
      "Oral once-daily tablets or mini-tablets: weight-tiered 62.5, 125, 187.5,",
      "or 250 mg QD in children for 1-6 weeks; 125 or 250 mg QD in adults",
      "(single and multiple dosing up to 28-30 days)"
    ),
    notes = paste(
      "Baseline demographics by study are reported in Table 2 (pp. 68-69):",
      "W352 (N = 22, tablets, age 3-8 yr, WT 18-31 kg, 10M/12F), C2101",
      "(N = 16, mini-tablets, age 4-8 yr, WT 14.1-38.2 kg, 13M/3F), T201",
      "(N = 40, tablets, age 4-12 yr, WT 15.4-68 kg, 26M/14F), P101 (N = 15",
      "young adults, tablets, age 19-33 yr, WT 56.8-95 kg, 15M/0F), and",
      "SF0056 (N = 20, tablets, age 18-45 yr, WT 59-91.6 kg, 20M/0F). Race",
      "and geographic region were not summarized in the Pharmacometrics",
      "Review. LLOQ was 1 ng/mL in pediatric studies (W352, C2101, T201) and",
      "10-20 ng/mL by HPLC-UV in adult studies (P101, SF0056)."
    )
  )

  paper_specific_parameters <- c("ldelta_k_peripheral2_central", "ldelta_k_peripheral1_central")

  ini({
    # Structural PK parameters -- Table 4 'Final population pharmacokinetic
    # parameter estimates (Run novfnlnovbp037iwxs_5)', document p. 76 (PDF p. 61).
    # NONMEM ADVAN5 four-compartment model with zero-order input (D1) directly
    # into central compartment (1); compartments 2, 3, 4 map to peripheral1,
    # peripheral2, peripheral3 (Figure 3, p. 72).
    lcl   <- log(22.8)    ; label("Apparent oral clearance CL/F at 42.81 kg body weight (L/h)")                    # Table 4 (p. 76) CL/F = 22.8 L/hr (RSE 9.17%)
    lvc   <- log(111)     ; label("Apparent central volume of distribution V/F at 42.81 kg body weight (L)")       # Table 4 (p. 76) V/F = 111 L (RSE 8.10%)
    ld1   <- log(1.63)    ; label("Zero-order absorption duration D1 for conventional tablet (h)")                 # Table 4 (p. 76) D1 = 1.63 hr (RSE 2.86%)
    lk14  <- log(0.0765)  ; label("Central to peripheral3 rate constant K14 (1/h)")                                # Table 4 (p. 76) K14 = 0.0765 hr^-1 (RSE 17.9%)
    lk41  <- log(0.00276) ; label("Peripheral3 to central rate constant K41 (1/h)")                                # Table 4 (p. 76) K41 = 0.00276 hr^-1 (RSE 23.6%)
    lk13  <- log(0.0832)  ; label("Central to peripheral2 rate constant K13 (1/h)")                                # Table 4 (p. 76) K13 = 0.0832 hr^-1 (RSE 18.6%)
    ldelta_k_peripheral2_central <- log(0.0143)  ; label("Rate-constant increment DK31 for K31 = K41 + DK31 (1/h)")                       # Table 4 (p. 76) DK31 = 0.0143 hr^-1 (RSE 14.1%)
    lk12  <- log(0.0643)  ; label("Central to peripheral1 rate constant K12 (1/h)")                                # Table 4 (p. 76) K12 = 0.0643 hr^-1 (RSE 36.5%)
    ldelta_k_peripheral1_central <- log(0.189)   ; label("Rate-constant increment DK21 for K21 = K31 + DK21 (1/h)")                       # Table 4 (p. 76) DK21 = 0.189 hr^-1 (RSE 20.5%)

    # Covariate effects -- Table 4 (p. 76) and footnotes c, d, e.
    cov_wt_cl                       <- 0.340 ; label("Power exponent of body weight on CL/F (unitless)")             # Table 4 (p. 76) CL~WT = 0.340 (RSE 38.5%)
    cov_wt_vc                       <- 0.325 ; label("Power exponent of body weight on V/F (unitless)")              # Table 4 (p. 76) V~WT = 0.325 (RSE 40.6%)
    cov_form_terbinafine_minitab_d1 <- 0.366 ; label("Additive mini-tablet effect on zero-order duration D1 (h)")    # Table 4 (p. 76) D1~TAB = 0.366 (RSE 23.2%), footnote e

    # Inter-individual variability -- Table 4 (p. 76).
    # Footnote ** explicitly defines %CV = 100 * sqrt(omega^2), so omega^2 =
    # (%CV / 100)^2 recovers the fitted NONMEM OMEGA variances directly:
    #   CL/F: 58.2% -> 0.582^2 = 0.338724
    #   V/F:  50.4% -> 0.504^2 = 0.254016
    #   rho(CL, V) = 0.685 -> cov = 0.685 * 0.582 * 0.504 = 0.200930
    #   K14:  96.5% -> 0.965^2 = 0.931225
    #   K13:  79.9% -> 0.799^2 = 0.638401
    #   K12:  97.9% -> 0.979^2 = 0.958441
    # IIV on D1, K41, DK31, and DK21 was not estimated (NE in Table 4; IIV on
    # DK21 and DK31 was fixed to zero in the final model, p. 75).
    etalcl + etalvc ~ c(0.338724, 0.200930, 0.254016)  # Table 4 (p. 76) IIV CL/F 58.2% (RSE 18.0%), V/F 50.4% (RSE 16.5%), rho_CL,V 0.685 (RSE 18.6%)
    etalk14 ~ 0.931225                                 # Table 4 (p. 76) IIV K14 96.5% (RSE 29.7%)
    etalk13 ~ 0.638401                                 # Table 4 (p. 76) IIV K13 79.9% (RSE 41.1%)
    etalk12 ~ 0.958441                                 # Table 4 (p. 76) IIV K12 97.9% (RSE 46.6%)

    # Residual unexplained variability -- Table 4 (p. 76) prints variances
    # sigma^2_prop = 0.108 (32.9%) and sigma^2_add = 9.49 (3.08 ng/mL).
    propSd <- sqrt(0.108) ; label("Proportional residual error SD (fraction)") # Table 4 (p. 76) sigma^2_prop = 0.108 (RSE 1.99%), 32.9%
    addSd  <- sqrt(9.49)  ; label("Additive residual error SD (ng/mL)")        # Table 4 (p. 76) sigma^2_add = 9.49 (RSE 9.91%), 3.08 ng/mL
  })

  model({
    # 1. Reference weight (Table 4 footnotes a-d, p. 76; Discussion, p. 78)
    ref_wt <- 42.81

    # 2. Individual PK parameters
    cl <- exp(lcl + etalcl) * (WT / ref_wt)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / ref_wt)^cov_wt_vc
    d1 <- exp(ld1) + cov_form_terbinafine_minitab_d1 * FORM_TERBINAFINE_MINITAB
    k14 <- exp(lk14 + etalk14)
    k41 <- exp(lk41)
    k13 <- exp(lk13 + etalk13)
    delta_k_peripheral2_central <- exp(ldelta_k_peripheral2_central)
    k12 <- exp(lk12 + etalk12)
    delta_k_peripheral1_central <- exp(ldelta_k_peripheral1_central)

    # 3. Ordered peripheral-to-central rate constants and elimination rate
    # K31 = K41 + DK31 > K41 and K21 = K31 + DK21 > K31 (p. 72; Table 4 footnote)
    k31 <- k41 + delta_k_peripheral2_central
    k21 <- k31 + delta_k_peripheral1_central
    kel <- cl / vc

    # 4. Four-compartment ODE system (NONMEM ADVAN5, Figure 3, p. 72)
    # Compartment 1 = central, 2 = peripheral1, 3 = peripheral2, 4 = peripheral3
    d/dt(central) <- -(kel + k12 + k13 + k14) * central +
      k21 * peripheral1 + k31 * peripheral2 + k41 * peripheral3
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2
    d/dt(peripheral3) <- k14 * central - k41 * peripheral3

    # 5. Zero-order oral input directly into central compartment (duration D1)
    # Event tables dosing central must set rate = -2 to engage dur(central).
    dur(central) <- d1

    # 6. Plasma concentration and residual error
    # Dose in mg and V/F in L give mg/L; multiply by 1000 for ng/mL.
    Cc <- (central / vc) * 1000
    Cc ~ prop(propSd) + add(addSd)
  })
}
