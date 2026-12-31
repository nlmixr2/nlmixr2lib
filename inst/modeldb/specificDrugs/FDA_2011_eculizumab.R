FDA_2011_eculizumab <- function() {
  description <- paste(
    "One-compartment population PK model for intravenous eculizumab in adult and pediatric",
    "patients with atypical hemolytic uremic syndrome (aHUS) from the pooled prospective",
    "(C08-002A/B, C08-003A/B) and retrospective (C09-001r) cohort (N = 57) in FDA BLA",
    "125166 SUPPL-172 (2011; sponsor-fitted by Alexion Pharmaceuticals and adopted in",
    "US prescribing information Section 12.3). Intrinsic clearance and central volume scale",
    "allometrically with baseline body weight referenced to 70 kg; during an active",
    "therapeutic plasma exchange session (APHERESIS_PLASMA_ACTIVE = 1), total clearance",
    "switches to 3.66 L/h. Log-normal IIV is diagonal on CL and Vc; residual error is",
    "combined additive plus proportional."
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
        "Allometric power scaling on intrinsic CL (exponent 0.669) and Vc (exponent 0.722)",
        "referenced to 70 kg. Cohort range 4.40-127 kg (median 56.2 kg, mean 54.7 kg)."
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
        "switches from intrinsic weight-scaled CL to 3.66 L/h (FDA Review Table 6 footnote d,",
        "Sponsor Report Table 7 footnote d, Appendix 2 Table 4 footnote d). In the pooled",
        "cohort of 57 patients, 3 patients underwent PE while on eculizumab (two had 5",
        "interventions and one had 1 intervention; Appendix 2 Table 1). Set to 0 throughout",
        "for patients not receiving plasma exchange."
      ),
      source_name = "PE"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age at baseline",
      units = "years",
      type = "continuous",
      notes = "Screened in NONMEM stepwise covariate modeling on CL and Vc (Sponsor Report Section 11.1.2, p. 26; FDA Review Section 2.5.1, p. 16); not retained in the final model."
    ),
    SEXF = list(
      description = "Sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      notes = "Screened in NONMEM stepwise covariate modeling on CL and Vc (Sponsor Report Section 11.1.2, p. 26; FDA Review Section 2.5.1, p. 16); not statistically significant and not retained."
    ),
    CRCL = list(
      description = "Estimated glomerular filtration rate (eGFR)",
      units = "mL/min/1.73m^2",
      type = "continuous",
      notes = "Time-varying eGFR was evaluated on CL in place of CKD stage (Sponsor Report Section 11.1.2, p. 26; baseline median 22.0 [range 4.97-162] mL/min/1.73m^2 in Appendix 2 Table 2); not retained."
    ),
    HGB = list(
      description = "Time-varying hemoglobin concentration",
      units = "g/L",
      type = "continuous",
      notes = "Selected statistically on CL during stepwise modeling in the prospective cohort, but did not reduce BSV(CL) and was excluded as not clinically relevant (Sponsor Report Section 11.1.2, p. 26)."
    ),
    HGB_BL = list(
      description = "Baseline hemoglobin concentration",
      units = "g/L",
      type = "continuous",
      notes = "Screened on CL and Vc (Sponsor Report Section 11.1.2, p. 26; baseline median 95.5 [range 62.0-134] g/L in Appendix 2 Table 2); not retained."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 57L,
    n_studies = 3L,
    age_range = "0.221-69.0 years",
    age_median = "24.2 years (mean 25.7 years, CV 67.6%)",
    weight_range = "4.40-127 kg",
    weight_median = "56.2 kg (mean 54.7 kg, CV 50.2%)",
    sex_female_pct = 59.6,
    race_ethnicity = c(White = 80.7, Black = 8.8, Asian = 3.5, Other = 7.0),
    disease_state = paste(
      "Atypical hemolytic uremic syndrome (aHUS): pooled prospective studies C08-002A/B",
      "(N = 17, plasma-therapy-resistant) and C08-003A/B (N = 20, chronic plasma therapy)",
      "plus retrospective pediatric/adult study C09-001r (N = 20 with PK data out of 30",
      "enrolled). Complement factor mutations positive in 37/57 (64.9%); renal transplant",
      "recipients 20/57 (35.1%)."
    ),
    dose_range = paste(
      "IV infusions (nominal 35 min infusion duration in adults). Weight-band dosing per",
      "FDA Review Table 1: >=40 kg: 900 mg weekly x 4 then 1200 mg Week 5 and Q2W;",
      "30-<40 kg: 600 mg weekly x 2 then 900 mg Week 3 and Q2W; 20-<30 kg: 600 mg weekly",
      "x 2 then 600 mg Week 3 and Q2W; 10-<20 kg: 600 mg weekly x 1 then 300 mg Week 2",
      "and Q2W; 5-<10 kg: 300 mg weekly x 1 then 300 mg Week 2 and Q3W. Supplemental",
      "doses (300 or 600 mg) administered within 60 min after plasma exchange."
    ),
    renal_function = "Baseline eGFR median 22.0 mL/min/1.73m^2 (mean 31.8, range 4.97-162; Appendix 2 Table 2).",
    notes = paste(
      "Demographics from Alexion Population PK/PD Analysis Appendix 2 Tables 1 and 2",
      "(PDF pp. 345-347, dated 2011-02-14). Weight-band counts (FDA Review Table 7,",
      "p. 16): >=40 kg (n = 43), 30-<40 kg (n = 1), 20-<30 kg (n = 5), 10-<20 kg (n = 4),",
      "5-<10 kg (n = 4). Additional screened covariates not retained: race, disease setting",
      "group (PT-chronic vs PT-resistant), complement factor mutations, hepatic function,",
      "study effect (prospective vs retrospective, p > 0.05 in Appendix 2 Table 3), and",
      "anti-eculizumab antibodies (1/37 prospective patients positive, non-neutralizing).",
      "Serum eculizumab measured by validated sandwich ELISA (validated range 9.4-600 ug/mL;",
      "FDA Review Section 2.7)."
    )
  )

  ini({
    # Structural parameters -- 70 kg reference patient (off plasma exchange)
    lcl <- log(0.0146); label("Typical intrinsic clearance for a 70 kg patient off plasma exchange (L/h)") # FDA Review Table 6 p. 15; Sponsor Table 7 p. 27; Appendix 2 Table 4 p. 9 (CL = 0.0146 L/h)
    lvc <- log(6.14);   label("Typical central volume of distribution for a 70 kg patient (L)") # FDA Review Table 6 p. 15; Sponsor Table 7 p. 27; Appendix 2 Table 4 p. 9 (Vc = 6.14 L)

    # Allometric baseline body-weight exponents (estimated; reference weight 70 kg)
    cov_wt_cl <- 0.669; label("Allometric baseline body-weight exponent on CL (unitless)") # FDA Review Table 6 p. 15; Sponsor Table 7 p. 27; Appendix 2 Table 4 p. 9
    cov_wt_vc <- 0.722; label("Allometric baseline body-weight exponent on Vc (unitless)") # FDA Review Table 6 p. 15; Sponsor Table 7 p. 27; Appendix 2 Table 4 p. 9

    # Therapeutic plasma exchange total clearance (replaces intrinsic CL while PE is active)
    lcl_plasma_exchange <- log(3.66); label("Total clearance during therapeutic plasma exchange (L/h)") # FDA Review Table 6 footnote d p. 15; Sponsor Table 7 footnote d p. 27; Appendix 2 Table 4 footnote d p. 9

    # Inter-individual variability: omega^2 = log(CV^2 + 1); uncorrelated in pooled model
    etalcl ~ 0.108784 # FDA Review Table 6 p. 15; Sponsor Table 7 p. 27: BSV on CL = 33.9% (log(0.339^2 + 1) = 0.108784)
    etalvc ~ 0.042754 # FDA Review Table 6 p. 15; Sponsor Table 7 p. 27: BSV on Vc = 20.9% (log(0.209^2 + 1) = 0.042754)

    # Residual error (combined additive + proportional)
    addSd  <- 23.0;  label("Additive residual error SD (ug/mL)") # FDA Review Table 6 p. 15; Sponsor Table 7 p. 27: Additive error = 23.0 ug/mL
    propSd <- 0.319; label("Proportional residual error SD (fraction)") # FDA Review Table 6 p. 15; Sponsor Table 7 p. 27: Proportional error = 31.9%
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

    # 5. Serum concentration (mg / L == ug / mL) and combined residual error
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
