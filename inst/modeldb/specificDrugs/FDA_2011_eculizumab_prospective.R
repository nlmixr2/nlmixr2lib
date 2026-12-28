FDA_2011_eculizumab_prospective <- function() {
  description <- paste(
    "One-compartment population PK model for intravenous eculizumab in adult and adolescent",
    "patients with atypical hemolytic uremic syndrome (aHUS) from the prospective studies",
    "(C08-002A/B and C08-003A/B, N = 37) in FDA BLA 125166 SUPPL-172 (2011; sponsor-fitted",
    "by Alexion Pharmaceuticals as Step 1 prior to pooling retrospective pediatric/adult",
    "study C09-001r). Intrinsic clearance and central volume scale allometrically with",
    "baseline body weight referenced to 70 kg; during an active therapeutic plasma exchange",
    "session (APHERESIS_PLASMA_ACTIVE = 1), total clearance switches to 3.35 L/h. Log-normal",
    "IIV is correlated between CL and Vc (r = 0.458); residual error is proportional with",
    "additive error fixed to 0."
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA). Clinical Pharmacology and Biopharmaceutics",
    "Review, BLA 125166 SUPPL-172 (Soliris / eculizumab, atypical hemolytic uremic",
    "syndrome), approval date 2011-09-23 (Reviewers: Habtemariam BA, Bullock J, Garnett C;",
    "includes Alexion Pharmaceuticals Population PK/PD Analysis Final Report and Appendix 2",
    "dated 2011-02-14).",
    "https://www.accessdata.fda.gov/drugsatfda_docs/bla/2011/125166Orig1s172-2.pdf"
  )
  vignette <- "FDA_2011_eculizumab"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    central = list(analyte = "eculizumab", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Baseline body weight (Appendix 2 Table 3 footnote a: 'WT = Body weight at baseline').",
        "Allometric power scaling on intrinsic CL (exponent 0.764) and Vc (exponent 0.143)",
        "referenced to 70 kg. All 37 prospective patients weighed >=40 kg (up to 127 kg)."
      ),
      source_name = "WT"
    ),
    APHERESIS_PLASMA_ACTIVE = list(
      description = "Therapeutic plasma exchange (plasmapheresis) active-session indicator (1 during PE, 0 otherwise)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no plasma exchange session running)",
      notes = paste(
        "Time-varying per-session gate. When APHERESIS_PLASMA_ACTIVE = 1, total clearance",
        "switches from intrinsic weight-scaled CL to 3.35 L/h (FDA Review Table 6 footnote d,",
        "Sponsor Report Table 6 footnote b and Table 7 footnote d, Appendix 2 Table 4",
        "footnote d). Set to 0 throughout for patients not receiving plasma exchange."
      ),
      source_name = "PE"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age at baseline",
      units = "years",
      type = "continuous",
      notes = "Screened in NONMEM stepwise covariate modeling on CL and Vc in the prospective cohort (Sponsor Report Section 11.1.2, p. 26); not retained."
    ),
    SEXF = list(
      description = "Sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      notes = "Screened in NONMEM stepwise covariate modeling on CL and Vc in the prospective cohort (Sponsor Report Section 11.1.2, p. 26); not statistically significant and not retained."
    ),
    CRCL = list(
      description = "Estimated glomerular filtration rate (eGFR)",
      units = "mL/min/1.73m^2",
      type = "continuous",
      notes = "Time-varying eGFR evaluated on CL in place of CKD stage (Sponsor Report Section 11.1.2, p. 26); not retained."
    ),
    HGB = list(
      description = "Time-varying hemoglobin concentration",
      units = "g/L",
      type = "continuous",
      notes = "Selected statistically on CL in stepwise modeling (p < 0.01 forward / p < 0.001 backward), but did not reduce BSV(CL) and was excluded as not clinically relevant (Sponsor Report Section 11.1.2, p. 26)."
    ),
    HGB_BL = list(
      description = "Baseline hemoglobin concentration",
      units = "g/L",
      type = "continuous",
      notes = "Screened on CL and Vc in the prospective cohort (Sponsor Report Section 11.1.2, p. 26); not retained."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 37L,
    n_studies = 2L,
    age_range = "13-68 years (screening, Clinical Review Tables 12 and 17; upper bound 69.0 years in pooled PopPK Table 2)",
    age_median = "28 years in both C08-002 (N = 17) and C08-003 (N = 20)",
    weight_range = ">=40 to 127 kg (all 37 patients >=40 kg per Sponsor Report Table 9)",
    sex_female_pct = 64.9,
    race_ethnicity = c(White = 86.5, Black = 8.1, Asian = 2.7, Other = 2.7),
    disease_state = paste(
      "Atypical hemolytic uremic syndrome (aHUS): prospective single-arm studies C08-002A/B",
      "(N = 17, plasma-therapy-resistant, 16 adults and 1 adolescent) and C08-003A/B",
      "(N = 20, chronic plasma therapy, 15 adults and 5 adolescents). Prior renal transplant",
      "in 15/37 (40.5%); complement factor mutations positive in 27/37 (73.0%)."
    ),
    dose_range = paste(
      "IV infusions (nominal 35 min infusion duration): 900 mg weekly for 4 weeks (induction),",
      "followed by 1200 mg at Week 5 and 1200 mg every 2 weeks thereafter (maintenance),",
      "with supplemental doses after plasma exchange."
    ),
    notes = paste(
      "Demographics combined from FDA Clinical Review Tables 12 (C08-002, N = 17) and 17",
      "(C08-003, N = 20) and cross-checked by subtracting C09-001r (N = 20) from the pooled",
      "N = 57 counts in Appendix 2 Table 1 (PDF pp. 345-346): female 24/37 (64.9%), White",
      "32/37 (86.5%), Black 3/37 (8.1%), Asian 1/37 (2.7%), Other 1/37 (2.7%). Shrinkages",
      "reported in Sponsor Report Table 6 (p. 25): 6.74% for CL and 13.59% for Vc. Serum",
      "eculizumab measured by validated sandwich ELISA (9.4-600 ug/mL; FDA Review Section 2.7)."
    )
  )

  ini({
    # Structural parameters -- 70 kg reference patient (off plasma exchange)
    lcl <- log(0.0139); label("Typical intrinsic clearance for a 70 kg patient off plasma exchange (L/h)") # FDA Review Table 6 p. 15; Sponsor Table 6 p. 25 & Table 7 p. 27 (CL = 0.0139 L/h)
    lvc <- log(5.95);   label("Typical central volume of distribution for a 70 kg patient (L)") # FDA Review Table 6 p. 15; Sponsor Table 6 p. 25 & Table 7 p. 27 (Vc = 5.95 L)

    # Allometric baseline body-weight exponents (estimated; reference weight 70 kg)
    cov_wt_cl <- 0.764; label("Allometric baseline body-weight exponent on CL (unitless)") # FDA Review Table 6 p. 15; Sponsor Table 6 p. 25 & Table 7 p. 27
    cov_wt_vc <- 0.143; label("Allometric baseline body-weight exponent on Vc (unitless)") # FDA Review Table 6 p. 15; Sponsor Table 6 p. 25 & Table 7 p. 27

    # Therapeutic plasma exchange total clearance (replaces intrinsic CL while PE is active)
    lcl_plasma_exchange <- log(3.35); label("Total clearance during therapeutic plasma exchange (L/h)") # FDA Review Table 6 footnote d p. 15; Sponsor Table 6 footnote b p. 25 & Table 7 footnote d p. 27

    # Correlated IIV: omega^2 = log(CV^2 + 1), cov = r * sqrt(var_cl * var_vc)
    # BSV(CL) = 29.6% (0.083988), BSV(Vc) = 25.3% (0.062044), corr(CL, Vc) = 45.8% (0.033062)
    etalcl + etalvc ~ c(0.083988,
                        0.033062, 0.062044) # FDA Review Table 6 p. 15; Sponsor Table 6 p. 25 & Table 7 p. 27: BSV CL 29.6%, Vc 25.3%, corr 45.8%

    # Residual error (additive fixed to 0, proportional 30.7%)
    addSd  <- fixed(0); label("Additive residual error SD (ug/mL)") # FDA Review Table 6 p. 15; Sponsor Table 6 p. 25: Additive error = 0 Fix
    propSd <- 0.307;    label("Proportional residual error SD (fraction)") # FDA Review Table 6 p. 15; Sponsor Table 6 p. 25: Proportional error = 30.7%
  })

  model({
    # 1. Extracorporeal plasma exchange clearance arm (replaces intrinsic CL during PE)
    cl_plasma_exchange <- exp(lcl_plasma_exchange)

    # 2. Individual PK parameters (gated total clearance assigned directly to `cl`)
    cl <- (1 - APHERESIS_PLASMA_ACTIVE) * exp(lcl + etalcl) * (WT / 70)^cov_wt_cl +
      APHERESIS_PLASMA_ACTIVE * cl_plasma_exchange
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc

    # 3. Micro-constant
    kel <- cl / vc

    # 4. One-compartment IV ODE
    d/dt(central) <- -kel * central

    # 5. Serum concentration (mg / L == ug / mL) and residual error
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
