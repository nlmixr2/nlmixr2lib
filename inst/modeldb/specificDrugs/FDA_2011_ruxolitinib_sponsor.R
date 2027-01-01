FDA_2011_ruxolitinib_sponsor <- function() {
  description <- paste(
    "Two-compartment population PK model with first-order absorption, absorption",
    "lag time and linear elimination for oral ruxolitinib (INCB018424; Jakafi)",
    "in adults with myelofibrosis (sponsor's final model as summarised in the",
    "FDA Clinical Pharmacology and Biopharmaceutics Review of NDA 202192,",
    "Section 4.3.2 Pharmacometrics Review, Section 3.3.2 Table 7; pooled",
    "Studies 251 and 351 with Study 352 as external validation). Apparent oral",
    "clearance is stratified by sex (22.1 L/h in males, 17.7 L/h in females)",
    "and apparent central volume scales linearly with body weight about 72.9 kg",
    "(58.6 * WT / 72.9 L). Inter-individual variability on ka, CL/F, Vc/F and",
    "Vp/F; proportional residual error (35.5% CV). Output Cc is in nmol/L (nM)",
    "using the free-base molecular weight 306.37 g/mol. The FDA reviewer",
    "independently refitted this model on log-transformed concentrations with",
    "CL-Vc correlation (see FDA_2011_ruxolitinib_reviewer)."
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and Research.",
    "Jakafi (ruxolitinib phosphate) tablets, NDA 202192 (ORIG-1; Incyte",
    "Corporation), myelofibrosis: Clinical Pharmacology and Biopharmaceutics",
    "Review, Section 4.3.2 Pharmacometrics Review (primary reviewers S. Brar",
    "and J. Wang; secondary reviewer C. Garnett), Section 3.3.2 Table 7",
    "'Parameter Estimates and Standard Errors from the INCB018424 Final",
    "Population Pharmacokinetic Model - Sponsor's analysis' (PM Review p. 15,",
    "PDF p. 531; citing Sponsor Report dmb-11-04-1 Table 16, p. 65). Decision",
    "date 2011-11-16.",
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/2024/202192Orig1s000.pdf.",
    "Related publication: Chen X et al. (2013) J Clin Pharmacol",
    "doi:10.1002/jcph.102.",
    sep = " "
  )
  vignette <- "FDA_2011_ruxolitinib"
  units <- list(time = "h", dosing = "mg", concentration = "nmol/L")
  dosing <- "depot"

  compartmentData <- list(
    depot = list(
      analyte = "ruxolitinib",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "ruxolitinib",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "ruxolitinib",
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
      notes = paste(
        "Linear scaling on apparent central volume Vc/F centred at the",
        "population median weight of 72.9 kg: Vc/F_j = 58.6 * (WTKG_j / 72.9)",
        "(Table 7 footnote g, PM Review p. 15 / PDF p. 531; Section 2.2.5.4",
        "reports Vc/F ranging from 36.2 L at 45 kg to 120.6 L at 150 kg)."
      ),
      source_name = "WTKG"
    ),
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "Separate typical CL/F estimated for males (22.1 L/h) and females",
        "(17.7 L/h) sharing one log-normal IIV (39.1% CV; Table 7). Source",
        "column SEX coded 1 = male, 2 = female in reviewer plots (Figure 10)."
      ),
      source_name = "SEX"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Evaluated in formal covariate analysis; no apparent relationship with oral clearance (product label and Section 3.3.3)."
    ),
    HEPIMP = list(
      description = "Hepatic impairment category (NCI ODWG)",
      units = "(categorical)",
      type = "categorical",
      notes = "Evaluated in formal covariate analysis (normal, mild, moderate); no notable differences observed (Section 3.3.3; reviewer Figure 14A)."
    ),
    AST = list(
      description = "Aspartate aminotransferase",
      units = "U/L",
      type = "continuous",
      notes = "Evaluated in reviewer graphical covariate checks; no systematic trend with CL/F IIV (Section 4.3.4, Figure 14B)."
    ),
    CRCL = list(
      description = "Renal function (creatinine clearance / MDRD eGFR)",
      units = "mL/min",
      type = "continuous",
      notes = "No notable differences observed across renal dysfunction groups in the sponsor's formal covariate analysis (Section 3.3.3); reviewer noted lower median CL in N=2 severe renal impairment subjects (Section 4.3.4, Figure 14C-D)."
    ),
    CONMED_CYP3A4_INH = list(
      description = "Concomitant CYP3A4 inhibitor indicator",
      units = "(binary)",
      type = "binary",
      notes = "No statistically significant influence in the sponsor's formal covariate analysis (Section 3.3.3; only N=1 strong and N=4 moderate inhibitors in the PK dataset, Figure 13)."
    ),
    CONMED_CYP3A4_IND = list(
      description = "Concomitant CYP3A4 inducer indicator",
      units = "(binary)",
      type = "binary",
      notes = "No statistically significant influence in the sponsor's formal covariate analysis (Section 3.3.3; N=5 weak and N=2 moderate inducers, Figure 13)."
    ),
    CONMED_WARFARIN = list(
      description = "Concomitant warfarin indicator",
      units = "(binary)",
      type = "binary",
      notes = "Tested alongside digoxin and prednisone in the sponsor's formal covariate analysis; no statistically significant influence on INCB018424 PK (Section 3.3.3)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 272L,
    n_studies = 3L,
    age_range = "Study 251 mean 63.9 (SD 8.9) years; Study 351 median 68 (range 40-91) years; Study 352 median 66 (range 35-85) years",
    weight_range = "45-150 kg (Section 2.2.5.4; Figure 11)",
    weight_median = "72.9 kg",
    sex_female_pct = 44.1,
    race_ethnicity = "Study 251 ~95% Caucasian (Section 2.2.5.2); Study 351 ruxolitinib arm 89.0% White, 3.9% Black, 3.2% Asian, 0.6% Native Hawaiian/Pacific Islander, 3.2% Other (Statistical Review Table 2)",
    disease_state = "Primary myelofibrosis (PMF), post-polycythemia vera myelofibrosis (PPV-MF), or post-essential thrombocythemia myelofibrosis (PET-MF)",
    dose_range = "Study 251: 10-50 mg orally BID or 25-200 mg QD; Studies 351 and 352: starting dose 15 mg BID (baseline platelets 100-200 x 10^9/L) or 20 mg BID (>200 x 10^9/L), titrated up to 25 mg BID (Table 6)",
    regions = "United States, Canada, Australia and Europe (Studies 251, 351 and 352)",
    notes = paste(
      "Model-building dataset (pk_all.xpt, Table 8) pooled PK samples from",
      "Phase 1/2 Study INCB 18424-251 (N=154 enrolled) and Phase 3 Study INCB",
      "18424-351 (N=309 randomized 1:1 to ruxolitinib or placebo; active arm",
      "N=155), comprising N=272 ruxolitinib-treated patients (152 males, 120",
      "females; PM Review Figures 10, 11, 13 and 14). Phase 3 Study INCB",
      "18424-352 (N=219 randomized 2:1 to ruxolitinib or best available",
      "therapy) served as the external validation dataset (Section 2.2.1).",
      "Fitted in NONMEM 7.0 (Sponsor Report dmb-11-04-1; Table 7 MOFV =",
      "22819.031)."
    )
  )

  ini({
    lka <- log(4.12); label("First-order absorption rate constant ka (1/h)") # Table 7 (PM Review p. 15, PDF p. 531): ka = 4.12 h^-1 (%SEM 14.3)
    ltlag <- log(0.0545); label("Absorption lag time ALAG1 (h)") # Table 7: ALAG1 = 0.0545 h (%SEM 5.96)
    lcl_male <- log(22.1); label("Apparent oral clearance CL/F for males (L/h)") # Table 7: CL/F for Males = 22.1 L/hr (%SEM 3.40)
    lcl_female <- log(17.7); label("Apparent oral clearance CL/F for females (L/h)") # Table 7: CL/F for Females = 17.7 L/hr (%SEM 3.50)
    lvc <- log(58.6); label("Apparent central volume of distribution Vc/F at 72.9 kg (L)") # Table 7: Vc/F for 72.9 kg = 58.6 L (%SEM 2.80)
    cov_wt_vc <- fixed(1); label("Linear body-weight scaling exponent on Vc/F (unitless)") # Table 7 footnote g: Vc/F_j = 58.6 * (WTKG_j / 72.9)
    lvp <- log(11.2); label("Apparent peripheral volume of distribution Vp/F (L)") # Table 7: Vp/F = 11.2 L (%SEM 18.6)
    lq <- log(2.53); label("Apparent intercompartmental clearance Q/F (L/h)") # Table 7: Q/F = 2.53 L/hr (%SEM 20.3)

    # Log-normal IIV: Table 7 prints %CV; omega^2 = log(1 + CV^2)
    etalka ~ 0.44629 # Table 7: ka IIV = 75.0 %CV (%SEM 43.7); log(1 + 0.750^2)
    etalcl ~ 0.14226 # Table 7: CL/F IIV = 39.1 %CV (%SEM 9.22), shared across sex; log(1 + 0.391^2)
    etalvc ~ 0.07548 # Table 7: Vc/F IIV = 28.0 %CV (%SEM 12.7); log(1 + 0.280^2)
    etalvp ~ 0.71315 # Table 7: Vp/F IIV = 102 %CV (%SEM 36.6); log(1 + 1.02^2)

    propSd <- 0.355; label("Proportional residual error SD (fraction)") # Table 7: RV (%CV) = 35.5 (%SEM 6.19)
  })

  model({
    ka <- exp(lka + etalka)
    tlag <- exp(ltlag)
    cl_typ <- exp(lcl_male) * (1 - SEXF) + exp(lcl_female) * SEXF
    cl <- cl_typ * exp(etalcl)
    vc <- exp(lvc + etalvc) * (WT / 72.9)^cov_wt_vc
    vp <- exp(lvp + etalvp)
    q <- exp(lq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    alag(depot) <- tlag

    # Doses in mg free base; MW free base = 306.37 g/mol (Section 2.1, PDF line 14033)
    # central / vc in mg/L -> * (1e6 / 306.37) = nmol/L (nM)
    Cc <- (central / vc) * (1e6 / 306.37)
    Cc ~ prop(propSd)
  })
}
