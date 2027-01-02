FDA_2012_fosamprenavir_sponsor <- function() {
  description <- "Two-compartment population PK model with first-order absorption and linear elimination for oral fosamprenavir (FPV), measured as active plasma amprenavir (APV), in HIV-1-infected pediatric patients aged 2 months to 18 years (sponsor's final model, ViiV Healthcare Report 2011N118856, Run217; FDA Clinical Pharmacology / Pharmacometrics Review of NDA 021548 S-28 and NDA 022116 S-12, Table 9). Fixed theory-based allometric scaling (reference 70 kg; exponents 0.75 on CL/F and Q/F, 1.0 on V2/F and V3/F), peripheral volume V3/F fixed at 8000 L, ritonavir co-administration reducing CL/F by 49%, piecewise linear postnatal-age effect on CL/F below 2*AG50 (AG50 = 24.6 months), Black race reducing CL/F by 12.4%, and fed oral suspension reducing relative bioavailability to 0.861 compared with tablets or fasted oral suspension. Partially vomited doses (assigned F = 0.5 in clinical-trial data handling) are not encoded as a simulation covariate."
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and Research.",
    "Lexiva (fosamprenavir calcium) NDA 021548 SUPPL-28 (tablet) and NDA 022116",
    "SUPPL-12 (oral suspension), Pediatric Clinical Pharmacology Review",
    "(OCP reviewer D. Green; Pharmacometrics Reviewer J. Florian; Team Leaders",
    "Y. Wang, S. Seo), Appendix 5.1 Pharmacometric Review, Section 3 Population",
    "PK Model, Table 9 'Final Population PK Parameter Estimates' (Sponsor's",
    "Population PK Study Report 2011N118856, Run217; review p. 57, Reference ID",
    "3111767; signed 2012-04-04; decision date 2012-04-27).",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/21548%20fosamprenavir%20clinpharm%20bpca-prea.pdf",
    sep = " "
  )
  vignette <- "FDA_2012_fosamprenavir"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")
  dosing <- "depot"

  compartmentData <- list(
    depot = list(
      analyte = "fosamprenavir",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "amprenavir",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "amprenavir",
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
      notes = "Time-varying. Standard allometric scaling centred at 70 kg (Table 9 footnote c) with fixed exponents 0.75 on CL/F and Q/F and 1.0 on V2/F and V3/F. Analysis cohort overall median 24 kg (range 3.9-116 kg); baseline median 21 kg (range 3.2-103 kg; Table 8).",
      source_name = "WT"
    ),
    PNA = list(
      description = "Postnatal age",
      units = "months",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying postnatal age in months (Table 8 overall median 84 months, range 2-234 months; baseline median 72 months, range 2-216 months). Enters CL/F via the piecewise factor FAGE = 1 + AMAX * (1 - 0.5 * PNA / AG50) for PNA < 2 * AG50 and FAGE = 1 for PNA >= 2 * AG50 (review p. 56 and Table 9 footnote c; AG50 = 24.6 months, so 2 * AG50 = 49.2 months).",
      source_name = "AGE"
    ),
    CONMED_RTV = list(
      description = "Concomitant low-dose ritonavir (RTV) co-administration indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 = without ritonavir (unboosted FPV)",
      notes = "Time-varying categorical flag (0 = without RTV, 1 = with RTV) assuming maximal CYP3A4 inhibition at studied RTV booster doses (review p. 55). Reduces typical CL/F from 52.1 L/h (CONMED_RTV = 0) to 26.7 L/h (CONMED_RTV = 1), a 49% decrease (Table 9).",
      source_name = "RTV"
    ),
    RACE_BLACK = list(
      description = "Black / African American race indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 = non-Black (subjects of other race)",
      notes = "Time-fixed per subject. Multiplicative factor of 0.876 on CL/F for Black subjects relative to subjects of other race (Table 9 row 'CL/F~Black Race' and footnote).",
      source_name = "Black Race"
    ),
    FORM_TABLET = list(
      description = "Tablet formulation indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 = oral suspension (50 mg/mL)",
      notes = "Time-varying per dosing record (1 = 700 mg tablet, 0 = 50 mg/mL oral suspension). Tablets (fed or fasted) and fasted oral suspension share the bioavailability reference F = 1; only oral suspension administered with food carries the Fsus,fed = 0.861 reduction (Table 9 footnote c).",
      source_name = "Formulation"
    ),
    FED = list(
      description = "Fed-state indicator at dosing",
      units = "(binary)",
      type = "binary",
      reference_category = "0 = fasted",
      notes = "Time-varying per dosing record (1 = administered with food, 0 = fasted). Acts only on the oral suspension formulation via Fsus,fed = 0.861 when FORM_TABLET = 0 and FED = 1; tablets have no food effect on bioavailability (Table 9 footnote c and review Section 2.2.5).",
      source_name = "Food"
    )
  )

  covariatesDataExcluded <- list(
    HT = list(
      description = "Height",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = "Considered prior to covariate modeling (Table 8 median 122 cm, range 51-190 cm) but not retained in the final model (collinear with body weight; review p. 55)."
    ),
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Considered prior to covariate modeling (Table 8 median 0.92 m^2, range 0.25-2.40 m^2) but not retained in the final model (collinear with body weight; review p. 55)."
    ),
    AAG = list(
      description = "Serum alpha-1-acid glycoprotein concentration",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Considered prior to covariate modeling (Table 8 median 0.78 g/L, range 0.31-4.37 g/L) but not evaluated because AAG was not collected for the majority of subjects in Study APV20002 (review p. 55)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 212L,
    n_studies = 3L,
    n_observations = 2446L,
    n_visits = 1556L,
    age_range = "2-234 months overall (2-216 months at baseline)",
    age_median = "84 months overall (72 months at baseline)",
    weight_range = "3.9-116 kg overall (3.2-103 kg at baseline)",
    weight_median = "24 kg overall (21 kg at baseline)",
    height_range = "51-190 cm overall (49-180 cm at baseline)",
    bsa_range = "0.25-2.40 m^2 overall (0.22-2.24 m^2 at baseline)",
    disease_state = "HIV-1-infected pediatric patients (PI-naive or PI-experienced) receiving oral fosamprenavir alone or boosted with ritonavir alongside background antiretroviral therapy.",
    dose_range = "Pediatric oral suspension or tablet FPV +/- RTV BID or QD across APV20002 (4 weeks to <2 years, e.g., 45/7 mg/kg BID), APV20003 (2-18 years, QD/BID), and APV29005 (2-18 years, 18/3 to 23/3 mg/kg BID or unboosted FPV 30 mg/kg BID; adult cap 700/100 mg BID).",
    studies = "APV20002 (N=51, 578 PK samples, interim 24-week data), APV20003 (N=59, 518 PK samples, final data), APV29005 (N=102, 1350 PK samples, interim 24-week data); all Phase 2, 48-week, open-label, multinational trials (Table 8).",
    notes = "Sponsor's population PK analysis (ViiV Healthcare Report 2011N118856; FDA Review Table 8 & Table 9). Fosamprenavir (FPV) is rapidly hydrolyzed in gut epithelium to active amprenavir (APV); PK parameters are scaled to the administered FPV mg dose and predict plasma APV concentrations in ug/mL. Partially vomited doses in the clinical trials were assigned F = 0.5 during model fitting (review p. 55) and are omitted from standard dosing simulations. Pooled sex and race percentages for all 212 subjects are not tabulated in the review (APV20002 alone was 57% female and 81% Black; Section 4.1.2). Supersedes the earlier interim pediatric model in Fisher_2008_fosamprenavir (N=137, 1322 observations)."
  )

  ini({
    # Structural PK parameters (Table 9, NONMEM Estimate column, review p. 57).
    # Reference individual (Table 9 footnote c): >4 years (PNA >= 2*AG50),
    # 70 kg, non-Black, receiving FPV tablets or fasted oral suspension,
    # without concomitant ritonavir (CONMED_RTV = 0; CL/F = 52.1 L/h).
    # With ritonavir (CONMED_RTV = 1), CL/F = 52.1 * 0.5125 = 26.7 L/h.
    lka <- log(0.682);        label("First-order absorption rate constant Ka1 (1/h)")                     # Table 9: Ka1 = 0.682 hr-1 (RSE 16.3%)
    lcl <- log(52.1);         label("Apparent oral clearance without ritonavir at 70 kg (L/h)")         # Table 9: CL/F (- RTV) = 52.1 L/hr (RSE 19.6%)
    lvc <- log(134);          label("Apparent central volume of distribution V2/F at 70 kg (L)")        # Table 9: V2/F = 134 L (RSE 27.4%)
    lq  <- log(74.2);         label("Apparent inter-compartmental clearance Q/F at 70 kg (L/h)")        # Table 9: Q/F = 74.2 L/hr (RSE 12.0%)
    lvp <- fixed(log(8000));  label("Apparent peripheral volume of distribution V3/F at 70 kg (L)")     # Table 9: V3/F = 8000 L (FIXED)

    # Allometric scaling exponents (Table 9; theory-based, fixed at 0.75 and 1.00).
    cov_wt_cl_q  <- fixed(0.75); label("Allometric exponent of body weight on CL/F and Q/F (unitless)")   # Table 9: CL/F~WT, Q/F~WT = 0.75 (FIXED)
    cov_wt_vc_vp <- fixed(1);    label("Allometric exponent of body weight on V2/F and V3/F (unitless)")  # Table 9: V2/F~WT, V3/F~WT = 1.00 (FIXED)

    # Concomitant ritonavir effect on CL/F (multiplicative ratio CL/F(+RTV) / CL/F(-RTV)).
    # Table 9 reports CL/F (+ RTV) = 26.7 L/h and CL/F (- RTV) = 52.1 L/h;
    # ratio = 26.7 / 52.1 = 0.512476 (a 49% decrease; review p. 57).
    cov_conmed_rtv_cl <- 0.5125; label("CL/F multiplier with concomitant ritonavir vs unboosted (unitless)") # Derived from Table 9: 26.7 / 52.1 = 0.5125 (49% decrease)

    # Piecewise age effect on CL/F (review p. 56 & Table 9 footnote c):
    # FAGE = 1 + AMAX * (1 - 0.5 * PNA / AG50) for PNA < 2*AG50; FAGE = 1 otherwise.
    emax_age_cl <- 0.809; label("Maximal age-effect shift on CL/F at birth (unitless)")                     # Table 9: AMAX = 0.809 (RSE 38.3%)
    age50_cl <- 24.6;  label("Postnatal age at half-maximal age effect on CL/F (month)")                 # Table 9: AG50 = 24.6 months (RSE 0.052%)

    # Categorical covariate effects (TVPi = theta1 * theta2^INDi; review p. 56 & Table 9).
    cov_race_black_cl <- 0.876; label("CL/F multiplier for Black race vs other race (unitless)")          # Table 9: CL/F~Black Race = 0.876 (RSE 8.42%)
    cov_fed_fdepot    <- 0.861; label("Relative bioavailability of fed oral suspension vs reference (fraction)") # Table 9: Fsus,fed = 0.861 (RSE 6.21%)

    # Inter-individual variability (Table 9 variances; diagonal Omega).
    etalcl ~ 0.199  # Table 9: 'etaCL variance' = 0.199 (RSE 18.2%, CV = 44.6%)
    etalvc ~ 0.252  # Table 9: 'etaVc variance' = 0.252 (RSE 61.9%, CV = 50.2%)
    etalq  ~ 1.01   # Table 9: 'etaQ variance' = 1.01 (RSE 34.9%, CV = 100%)

    # Combined proportional + additive residual variability (Table 9 variances -> SDs).
    propSd <- 0.505;  label("Proportional residual SD (fraction)") # Table 9: sigma^2_prop = 0.255 (RSE 8.82%, CV = 50.5%); sqrt(0.255) = 0.5050
    addSd  <- 0.2702; label("Additive residual SD (ug/mL)")        # Table 9: sigma^2_add = 0.073 (RSE 45.1%); sqrt(0.073) = 0.2702 ug/mL
  })

  model({
    # 1. Derived covariate terms
    wt70 <- WT / 70
    f_age <- 1 + emax_age_cl * max(0, 1 - 0.5 * PNA / age50_cl)
    f_rtv <- cov_conmed_rtv_cl ^ CONMED_RTV
    f_race <- cov_race_black_cl ^ RACE_BLACK

    # 2. Individual PK parameters
    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * wt70 ^ cov_wt_cl_q * f_rtv * f_age * f_race
    vc <- exp(lvc + etalvc) * wt70 ^ cov_wt_vc_vp
    q  <- exp(lq  + etalq)  * wt70 ^ cov_wt_cl_q
    vp <- exp(lvp)          * wt70 ^ cov_wt_vc_vp

    # 3. Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 4. Two-compartment oral disposition
    d/dt(depot)       <- -ka * depot
    d/dt(central)     <-  ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # 5. Relative bioavailability: F = Fsus,fed only for fed oral suspension
    # (FORM_TABLET = 0 and FED = 1); F = 1 for tablets or fasted suspension.
    f(depot) <- cov_fed_fdepot ^ ((1 - FORM_TABLET) * FED)

    # 6. Plasma amprenavir concentration (mg FPV-equivalent dose / L = ug/mL)
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
