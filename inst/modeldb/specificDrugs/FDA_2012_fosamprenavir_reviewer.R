FDA_2012_fosamprenavir_reviewer <- function() {
  description <- "Two-compartment population PK model with first-order absorption and linear elimination for oral fosamprenavir (FPV), measured as active plasma amprenavir (APV), in HIV-1-infected pediatric patients aged 2 months to 18 years (FDA pharmacometrics reviewer's rerun of the sponsor's final model, Model 1, Run217 in NONMEM 7.2; FDA Clinical Pharmacology / Pharmacometrics Review of NDA 021548 S-28 and NDA 022116 S-12, Table 13). Selected by the FDA reviewer for regulatory pediatric weight-band dosing simulations after independent re-estimation yielded estimates aligned with the sponsor's bootstrap (AG50 = 13.5 months vs sponsor point estimate 24.6 months). Retains the sponsor's structural and covariate equations: fixed theory-based allometry (reference 70 kg; exponents 0.75 on CL/F and Q/F, 1.0 on V2/F and V3/F), V3/F fixed at 8000 L, ritonavir reducing CL/F by 58.1%, piecewise linear postnatal-age effect below 2*AG50, Black race reducing CL/F by 11%, and fed oral suspension relative bioavailability 0.89. Partially vomited doses (assigned F = 0.5 in trial data handling) are not encoded as a simulation covariate."
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and Research.",
    "Lexiva (fosamprenavir calcium) NDA 021548 SUPPL-28 (tablet) and NDA 022116",
    "SUPPL-12 (oral suspension), Pediatric Clinical Pharmacology Review",
    "(OCP reviewer D. Green; Pharmacometrics Reviewer J. Florian; Team Leaders",
    "Y. Wang, S. Seo), Appendix 5.1 Pharmacometric Review, Section 4 Reviewer's",
    "Analysis, Table 13 'NONMEM Parameter Estimates from the Sponsor's Final",
    "Model, Bootstrap Analysis, Rerun of the Sponsor's Model, and Sensitivity",
    "Analysis Using Only FPV/RTV Data', column 'Reviewer's Rerun of Final Model'",
    "(Model 1, Run217; review p. 71, Reference ID 3111767; signed 2012-04-04;",
    "decision date 2012-04-27).",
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
      notes = "Time-varying. Standard allometric scaling centred at 70 kg (Table 9 footnote c) with fixed exponents 0.75 on CL/F and Q/F and 1.0 on V2/F and V3/F (Table 13). Analysis cohort overall median 24 kg (range 3.9-116 kg); baseline median 21 kg (range 3.2-103 kg; Table 8).",
      source_name = "WT"
    ),
    PNA = list(
      description = "Postnatal age",
      units = "months",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying postnatal age in months (Table 8 overall median 84 months, range 2-234 months; baseline median 72 months, range 2-216 months). Enters CL/F via FAGE = 1 + AMAX * (1 - 0.5 * PNA / AG50) for PNA < 2 * AG50 and FAGE = 1 for PNA >= 2 * AG50 (review p. 56 and Table 13; AG50 = 13.5 months, so 2 * AG50 = 27.0 months).",
      source_name = "AGE"
    ),
    CONMED_RTV = list(
      description = "Concomitant low-dose ritonavir (RTV) co-administration indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 = without ritonavir (unboosted FPV)",
      notes = "Time-varying categorical flag (0 = without RTV, 1 = with RTV) assuming maximal CYP3A4 inhibition at studied RTV booster doses (review p. 55). Reduces typical CL/F from 65.8 L/h (CONMED_RTV = 0) to 27.6 L/h (CONMED_RTV = 1), a 58.1% decrease (Table 13 column 3).",
      source_name = "RTV"
    ),
    RACE_BLACK = list(
      description = "Black / African American race indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 = non-Black (subjects of other race)",
      notes = "Time-fixed per subject. Multiplicative factor of 0.89 on CL/F for Black subjects relative to subjects of other race (Table 13 column 3 row 'CL/F -Black Race').",
      source_name = "Black Race"
    ),
    FORM_TABLET = list(
      description = "Tablet formulation indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 = oral suspension (50 mg/mL)",
      notes = "Time-varying per dosing record (1 = 700 mg tablet, 0 = 50 mg/mL oral suspension). Tablets (fed or fasted) and fasted oral suspension share the bioavailability reference F = 1; only oral suspension administered with food carries the Fsus,fed = 0.89 reduction (Table 9 footnote c and Table 13 column 3).",
      source_name = "Formulation"
    ),
    FED = list(
      description = "Fed-state indicator at dosing",
      units = "(binary)",
      type = "binary",
      reference_category = "0 = fasted",
      notes = "Time-varying per dosing record (1 = administered with food, 0 = fasted). Acts only on the oral suspension formulation via Fsus,fed = 0.89 when FORM_TABLET = 0 and FED = 1; tablets have no food effect on bioavailability (Table 9 footnote c and Table 13 column 3).",
      source_name = "Food"
    )
  )

  covariatesDataExcluded <- list(
    HT = list(
      description = "Height",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = "Considered prior to sponsor covariate modeling (Table 8 median 122 cm, range 51-190 cm) but not retained in the final model (review p. 55)."
    ),
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Considered prior to sponsor covariate modeling (Table 8 median 0.92 m^2, range 0.25-2.40 m^2) but not retained in the final model (review p. 55)."
    ),
    AAG = list(
      description = "Serum alpha-1-acid glycoprotein concentration",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Considered prior to sponsor covariate modeling (Table 8 median 0.78 g/L, range 0.31-4.37 g/L) but not evaluated because AAG was not collected for the majority of subjects in Study APV20002 (review p. 55)."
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
    studies = "APV20002 (N=51, 578 PK samples, interim 24-week data), APV20003 (N=59, 518 PK samples, final data), APV29005 (N=102, 1350 PK samples, interim 24-week data); same apv-nm.xpt dataset as the sponsor's model (Table 8 & Table 12).",
    notes = "FDA pharmacometrics reviewer's independent NONMEM 7.2 rerun of the sponsor's Run217.mod on the full 212-subject dataset (Model 1; Table 13 column 3). Selected by the FDA reviewer as the primary pediatric dosing simulation model (Figures 13-15) because its estimates agreed closely with the sponsor's bootstrap results (notably AG50 = 13.5 months vs bootstrap 14.5 months and sponsor point estimate 24.6 months). A companion sensitivity analysis removing RTV-negative subjects (Model 2, N=192, 2113 samples; Table 13 column 4) is excluded as a robustness check and summarized in the vignette. Supersedes the earlier interim pediatric model in Fisher_2008_fosamprenavir (N=137, 1322 observations)."
  )

  ini({
    # Structural PK parameters (Table 13 column 3, 'Reviewer's Rerun of Final Model', review p. 71).
    # Reference individual (Table 9 footnote c): PNA >= 2*AG50 (27.0 months),
    # 70 kg, non-Black, receiving FPV tablets or fasted oral suspension,
    # without concomitant ritonavir (CONMED_RTV = 0; CL/F = 65.8 L/h).
    # With ritonavir (CONMED_RTV = 1), CL/F = 65.8 * 0.4195 = 27.6 L/h.
    lka <- log(1.01);         label("First-order absorption rate constant Ka1 (1/h)")                     # Table 13 col 3: Ka1 = 1.01 hr-1 (RSE 21%)
    lcl <- log(65.8);         label("Apparent oral clearance without ritonavir at 70 kg (L/h)")         # Table 13 col 3: CL/F (- RTV) = 65.8 L/hr (RSE 12%)
    lvc <- log(210);          label("Apparent central volume of distribution V2/F at 70 kg (L)")        # Table 13 col 3: V2/F = 210 L (RSE 19%)
    lq  <- log(69.7);         label("Apparent inter-compartmental clearance Q/F at 70 kg (L/h)")        # Table 13 col 3: Q/F = 69.7 L/hr (RSE 12%)
    lvp <- fixed(log(8000));  label("Apparent peripheral volume of distribution V3/F at 70 kg (L)")     # Table 13 col 3: V3/F = 8000 L (FIXED)

    # Allometric scaling exponents (Table 13 col 3; theory-based, fixed at 0.75 and 1).
    cov_wt_cl_q  <- fixed(0.75); label("Allometric exponent of body weight on CL/F and Q/F (unitless)")   # Table 13 col 3: CL/F~WT, Q/F~WT = 0.75 (FIXED)
    cov_wt_vc_vp <- fixed(1);    label("Allometric exponent of body weight on V2/F and V3/F (unitless)")  # Table 13 col 3: V2/F~WT, V3/F~WT = 1 (FIXED)

    # Concomitant ritonavir effect on CL/F (multiplicative ratio CL/F(+RTV) / CL/F(-RTV)).
    # Table 13 col 3 reports CL/F + RTV = 27.6 L/h and CL/F (- RTV) = 65.8 L/h;
    # ratio = 27.6 / 65.8 = 0.419453 (a 58.1% decrease).
    cov_conmed_rtv_cl <- 0.4195; label("CL/F multiplier with concomitant ritonavir vs unboosted (unitless)") # Derived from Table 13 col 3: 27.6 / 65.8 = 0.4195

    # Piecewise age effect on CL/F (review p. 56 & Table 13 col 3):
    # FAGE = 1 + AMAX * (1 - 0.5 * PNA / AG50) for PNA < 2*AG50; FAGE = 1 otherwise.
    emax_age_cl <- 0.94; label("Maximal age-effect shift on CL/F at birth (unitless)")                      # Table 13 col 3: AMAX = 0.94 (RSE 21%)
    age50_cl <- 13.5; label("Postnatal age at half-maximal age effect on CL/F (month)")                  # Table 13 col 3: AG50 = 13.5 months (RSE 15%)

    # Categorical covariate effects (Table 13 col 3).
    cov_race_black_cl <- 0.89; label("CL/F multiplier for Black race vs other race (unitless)")           # Table 13 col 3: CL/F -Black Race = 0.89 (RSE 7%)
    cov_fed_fdepot    <- 0.89; label("Relative bioavailability of fed oral suspension vs reference (fraction)") # Table 13 col 3: Fsus, fed = 0.89 (RSE 6%)

    # Inter-individual variability (Table 13 col 3 reports 100 * sqrt(omega^2),
    # confirmed by comparing Table 13 col 1 Sponsor values 45, 50, 100 against
    # Table 9 Sponsor variances 0.199, 0.252, 1.01; omega^2 = (CV/100)^2).
    etalcl ~ 0.1681  # Table 13 col 3: 'CL' = 41% (RSE 8%); omega^2 = 0.41^2 = 0.1681
    etalvc ~ 0.09    # Table 13 col 3: 'V2' = 30% (RSE 32%); omega^2 = 0.30^2 = 0.09
    etalq  ~ 0.8281  # Table 13 col 3: 'Q/F' = 91% (RSE 17%); omega^2 = 0.91^2 = 0.8281

    # Combined proportional + additive residual variability (Table 13 col 3).
    # Table 13 reports Add as 100 * addSd (verified against Table 9 Sponsor
    # sqrt(0.073) = 0.270 -> '27' and Bootstrap sqrt(0.068) = 0.261 -> '26'),
    # so '26' corresponds to addSd = 0.26 ug/mL.
    propSd <- 0.5;  label("Proportional residual SD (fraction)") # Table 13 col 3: Prop = 0.5 (RSE 5%)
    addSd  <- 0.26; label("Additive residual SD (ug/mL)")        # Table 13 col 3: Add = 26 (RSE 28%), i.e. 0.26 ug/mL (100 * addSd convention)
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
