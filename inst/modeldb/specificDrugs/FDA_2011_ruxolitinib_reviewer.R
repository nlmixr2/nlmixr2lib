FDA_2011_ruxolitinib_reviewer <- function() {
  description <- paste(
    "Two-compartment population PK model with first-order absorption, absorption",
    "lag time and linear elimination for oral ruxolitinib (INCB018424; Jakafi)",
    "in adults with myelofibrosis (FDA pharmacometrics reviewer's independent",
    "refit on log-transformed concentrations from the pooled Studies 251/351 PK",
    "dataset, N=272; FDA Clinical Pharmacology and Biopharmaceutics Review of",
    "NDA 202192, Section 4.3.4 Table 12). Apparent oral clearance is stratified",
    "by sex (23.1 L/h in males, 18.1 L/h in females) and apparent central volume",
    "scales linearly with body weight about 72.9 kg (59.1 * WT / 72.9 L, carried",
    "from the sponsor's Table 7 per Section 4.4 Summary item 4). Correlated IIV",
    "between CL/F and V2/F (rho = 0.7297), IIV on V3/F and ka, and log-normal",
    "(transform-both-sides) residual error (SD = 0.451 on log scale). Output Cc",
    "is in nmol/L (nM) using the free-base molecular weight 306.37 g/mol. See",
    "FDA_2011_ruxolitinib_sponsor for the sponsor's original fit."
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and Research.",
    "Jakafi (ruxolitinib phosphate) tablets, NDA 202192 (ORIG-1; Incyte",
    "Corporation), myelofibrosis: Clinical Pharmacology and Biopharmaceutics",
    "Review, Section 4.3.2 Pharmacometrics Review (primary reviewers S. Brar",
    "and J. Wang; secondary reviewer C. Garnett), Section 4.3.4 Table 12",
    "'Summary of Ruxolitinib population PK model parameter estimates' (PM",
    "Review p. 22, PDF p. 538) and Section 4.4 Summary (PM Review p. 28, PDF",
    "p. 544). Decision date 2011-11-16.",
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/2024/202192Orig1s000.pdf.",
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
        "Linear scaling on apparent central volume V2/F centred at 72.9 kg:",
        "V2/F_j = 59.1 * (WT / 72.9). Table 12 does not print a footnote for",
        "the weight equation, but Section 4.4 Summary item 4 states 'Body weight",
        "was found to be a significant covariate for central volume of",
        "distribution (Vc)' and V2/F = 59.1 L (IIV 26.57% CV) matches Sponsor",
        "Table 7's 58.6 L at 72.9 kg (IIV 28.0% CV); fixed linear scaling about",
        "72.9 kg is carried from Sponsor Table 7 footnote g."
      ),
      source_name = "Weight"
    ),
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "Separate typical CL/F estimated for males (23.1 L/h, Table 12 row 1)",
        "and females (18.1 L/h, Table 12 row 7 'CLFE'), sharing one log-normal",
        "IIV (40.74% CV). Source column SEX coded 1 = male (N=152), 2 = female",
        "(N=120) in Figure 10."
      ),
      source_name = "SEX"
    )
  )

  covariatesDataExcluded <- list(
    HEPIMP = list(
      description = "Hepatic impairment category (NCI ODWG)",
      units = "(categorical)",
      type = "categorical",
      notes = "Checked graphically against CL/F IIV (normal N=179, mild N=76, moderate N=15, unknown N=2); no systematic trend (Figure 14A)."
    ),
    AST = list(
      description = "Aspartate aminotransferase",
      units = "U/L",
      type = "continuous",
      notes = "Checked graphically against CL/F IIV; no systematic trend (Figure 14B)."
    ),
    CRCL = list(
      description = "Renal impairment category and MDRD eGFR",
      units = "mL/min",
      type = "continuous",
      notes = "Checked graphically against CL/F IIV (normal N=31, mild N=146, moderate N=91, severe N=2, unknown N=2); lower median CL in N=2 severe renal impairment subjects (16.0 vs 25.6 L/h) but not included in the popPK model (Figure 14C-D)."
    ),
    CONMED_CYP3A4_INH = list(
      description = "Concomitant CYP3A4 inhibitor category (CIH)",
      units = "(categorical)",
      type = "categorical",
      notes = "Checked graphically against CL/F IIV (none N=258, weak N=9, moderate N=4, strong N=1); slight trend supporting dedicated ketoconazole DDI study, not included in the popPK model (Figure 13)."
    ),
    CONMED_CYP3A4_IND = list(
      description = "Concomitant CYP3A4 inducer category (CID)",
      units = "(categorical)",
      type = "categorical",
      notes = "Checked graphically against CL/F IIV (none N=265, weak N=5, moderate N=2, no strong inducers); slight trend, not included in the popPK model (Figure 13)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 272L,
    n_studies = 2L,
    age_range = "Study 251 mean 63.9 (SD 8.9) years; Study 351 median 68 (range 40-91) years",
    weight_range = "45-150 kg (Figure 10 right and Figure 11 right; male median ~80 kg, female median ~62 kg)",
    weight_median = "72.9 kg",
    sex_female_pct = 44.1,
    disease_state = "Primary myelofibrosis (PMF), post-polycythemia vera myelofibrosis (PPV-MF), or post-essential thrombocythemia myelofibrosis (PET-MF)",
    dose_range = "Study 251: 10-50 mg BID or 25-200 mg QD; Study 351: 15 or 20 mg BID starting dose, titrated up to 25 mg BID",
    regions = "United States, Canada, Australia and Europe",
    notes = paste(
      "FDA pharmacometrics reviewer's independent analysis of the pooled",
      "Studies 251 and 351 PK dataset (pk_all.xpt, Table 8; N=272: 152 males",
      "and 120 females across Figures 10, 11, 13 and 14). Fitted in NONMEM on",
      "log-transformed plasma concentrations (Section 4.2.2 and Section 4.3.4,",
      "Table 12)."
    )
  )

  ini({
    lka <- log(3.56); label("First-order absorption rate constant KA (1/h)") # Table 12 row 5 (PM Review p. 22, PDF p. 538): KA = 3.56 (RSE 5.421%, 95% CI 3.182-3.938)
    ltlag <- log(0.057); label("Absorption lag time ALAG1 (h)") # Table 12 row 6: ALAG1 = 0.057 (RSE 4.632%, 95% CI 0.05183-0.06217)
    lcl_male <- log(23.1); label("Apparent oral clearance CL/F for males (L/h)") # Table 12 row 1: CL/F = 23.1 L/hr (RSE 3.506%, 95% CI 21.51-24.69)
    lcl_female <- log(18.1); label("Apparent oral clearance CL/F for females (L/h)") # Table 12 row 7: CLFE = 18.1 L/hr (RSE 3.536%, 95% CI 16.85-19.35)
    lvc <- log(59.1); label("Apparent central volume of distribution V2/F at 72.9 kg (L)") # Table 12 row 2: V2/F = 59.1 L (RSE 2.792%, 95% CI 55.87-62.33)
    cov_wt_vc <- fixed(1); label("Linear body-weight scaling exponent on V2/F taken from Sponsor Table 7 (unitless)") # Carried from Sponsor Table 7 footnote g per Section 4.4 Summary item 4
    lvp <- log(14.3); label("Apparent peripheral volume of distribution V3/F (L)") # Table 12 row 4: V3 = 14.3 L (RSE 25.59%, 95% CI 7.127-21.47)
    lq <- log(1.74); label("Apparent intercompartmental clearance Q/F (L/h)") # Table 12 row 3: Q = 1.74 L/hr (RSE 13.68%, 95% CI 1.274-2.206)

    # Correlated log-normal IIV: Table 12 prints %CV and Corr(CL-V2) = 0.7297
    # var_cl = log(1 + 0.4074^2) = 0.15356; var_vc = log(1 + 0.2657^2) = 0.06821
    # cov_cl_vc = 0.7297 * sqrt(0.15356 * 0.06821) = 0.07468
    etalcl + etalvc ~ c(0.15356, 0.07468, 0.06821) # Table 12 rows 11-13: CL/F 40.74% (RSE 5.151%, shr 9.604%), Corr(CL-V2) 0.7297 (RSE 9.051%), V2/F 26.57% (RSE 12.61%, shr 29.89%)
    etalvp ~ 0.94781 # Table 12 row 14: V3 = 125.7% (RSE 31.65%); log(1 + 1.257^2)
    etalka ~ 0.77905 # Table 12 row 15: KA = 108.6% (RSE 8.178%); log(1 + 1.086^2)

    # Log-transformed data residual error: PROP = 0.451 multiplying EPS(1) with SIGMA = 1 (PRO = 1, shr 11.14%)
    expSd <- 0.451; label("Log-scale residual error SD on log-transformed concentrations (unitless)") # Table 12 row 8 PROP = 0.451 (RSE 5.455%, 95% CI 0.4028-0.4992) and row 18 PRO = 1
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
    Cc ~ lnorm(expSd)
  })
}
