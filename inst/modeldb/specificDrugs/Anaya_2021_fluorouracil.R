Anaya_2021_fluorouracil <- function() {
  description <- paste(
    "Two-compartment intravenous PK model for 5-fluorouracil (5-FU) used by",
    "Anaya 2021 to compute the systemic (plasma) 5-FU exposure of adults with",
    "colorectal cancer liver metastases receiving neoadjuvant FOLFOX / FOLFIRI",
    "(400 mg/m^2 bolus followed by 2400 mg/m^2 over 46 h each cycle). Linear",
    "clearance (65.3 L/h) and the inter-compartmental rate constants",
    "k12 = 5.35 1/h and k21 = 5.69 1/h are literature values (Collins 1980;",
    "Terret 2000) that Anaya 2021 fixed rather than estimated; the central",
    "(blood) volume is derived from body surface area with the Nadler-type",
    "relation V = 3.29 * BSA - 1.229 L (Anaya 2021 Eq. 8). Deterministic",
    "typical-value model (no inter-individual variability, no residual error).",
    "The paper's tumour-site concentration (eTSCC) layer is not included",
    "because its normalisation constant is not reported; see the vignette.",
    sep = " "
  )
  reference <- paste(
    "Anaya DA, Dogra P, Wang Z, Haider M, Ehab J, Jeong DK, Ghayouri M,",
    "Lauwers GY, Thomas K, Kim R, Butner JD, Nizzero S, Ruiz Ramirez J,",
    "Plodinec M, Sidman RL, Cavenee WK, Pasqualini R, Arap W, Fleming JB,",
    "Cristini V. A Mathematical Model to Estimate Chemotherapy Concentration",
    "at the Tumor-Site and Predict Therapy Response in Colorectal Cancer",
    "Patients with Liver Metastases. Cancers (Basel). 2021;13(3):444.",
    "doi:10.3390/cancers13030444. PMCID: PMC7866038.",
    "PK parameter values cited by Anaya 2021 from Collins JM et al.",
    "Clin Pharmacol Ther. 1980;28(2):235-246 (doi:10.1038/clpt.1980.156) and",
    "Terret C et al. Clin Pharmacol Ther. 2000;68(3):270-279",
    "(doi:10.1067/mcp.2000.109352); blood-volume relation from Hidalgo JU,",
    "Nadler SB, Bloch T. J Nucl Med. 1962;3:94-99.",
    sep = " "
  )
  vignette <- "Anaya_2021_fluorouracil"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  covariateData <- list(
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Determines the central (blood) volume through Anaya 2021 Eq. 8,",
        "V (mL) = (3.29 * BSA - 1.229) * 1000, i.e. 3.29 * BSA - 1.229 L.",
        "BSA also sets the dose (400 mg/m^2 bolus + 2400 mg/m^2 infusion),",
        "which the user supplies in the event table as an absolute amount in",
        "mg. The BSA formula (DuBois, Mosteller, ...) is not stated in the",
        "paper, and the cohort's BSA distribution is not reported (Table 1).",
        "Eq. 8 gives a non-positive volume for BSA <= 0.374 m^2; the model",
        "is for adults.",
        sep = " "
      ),
      source_name = "BSA"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = paste(
        "Tested with sex, tumour presentation, lesion count, extrahepatic",
        "disease and primary tumour location in a multivariable ordinal",
        "logistic regression for Tumor Regression Grade (Anaya 2021 Eq. 16,",
        "Supplemental Table S1); all coefficients p > 0.05 and not used in",
        "the PK model.",
        sep = " "
      )
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "categorical",
      notes = paste(
        "Gender entered the null ordinal regression of Tumor Regression",
        "Grade (Supplemental Table S1, beta2 = -0.03, p > 0.05); its coding",
        "is not stated. Not used in the PK model.",
        sep = " "
      )
    )
  )

  compartmentData <- list(
    central = list(analyte = "5-fluorouracil", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "5-fluorouracil", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 33L,
    n_studies = 1L,
    age_range = "42-83 years",
    age_median = "57 years",
    sex_female_pct = 40,
    disease_state = paste(
      "Colorectal cancer with liver metastases (CRLM) treated with",
      "first-line neoadjuvant chemotherapy before curative-intent liver",
      "resection",
      sep = " "
    ),
    dose_range = paste(
      "5-FU 400 mg/m^2 IV bolus followed by 2400 mg/m^2 IV infusion over",
      "46 h per cycle as part of FOLFOX (76%), FOLFIRI (3%) or",
      "FOLFOX/FOLFIRI combinations (21%); median 4 cycles (range 1-9);",
      "bevacizumab in 61%",
      sep = " "
    ),
    regions = "United States (Moffitt Cancer Center, Tampa, Florida), 2016-2018",
    notes = paste(
      "Retrospective single-centre cohort (Anaya 2021 Table 1). The PK",
      "parameters were not fitted to this cohort: k12, k21 and CL are",
      "literature values (refs 40-41 of the paper) and the central volume is",
      "the Nadler-type blood volume computed from each patient's BSA. No 5-FU",
      "concentrations were measured; the model was used to compute the",
      "time-averaged plasma concentration per cycle (Eqs. 9-11). Primary",
      "tumour site: right colon 36%, left colon 36%, rectum 28%; median CEA",
      "13.4 ng/mL (range 1-97); median largest lesion 3.2 cm (range 1-10).",
      sep = " "
    )
  )

  ini({
    lcl <- fixed(log(65.3)); label("5-FU clearance Cl (L/h)") # Methods Eqs. 6-7 text: 'Cl = 65.3 l.h-1 [40,41]'
    lk12 <- fixed(log(5.35)); label("Central-to-peripheral rate constant k12 (1/h)") # Methods Eqs. 6-7 text: 'k12 = 5.35 h-1'
    lk21 <- fixed(log(5.69)); label("Peripheral-to-central rate constant k21 (1/h)") # Methods Eqs. 6-7 text: 'k21 = 5.69 h-1'
    cov_bsa_vc <- fixed(3.29); label("Slope of central (blood) volume on BSA (L/m^2)") # Methods Eq. 8: V = (3.29*BSA - 1.229)*1000 mL
    vc_int <- fixed(-1.229); label("Intercept of the BSA-to-central volume relation (L)") # Methods Eq. 8: V = (3.29*BSA - 1.229)*1000 mL
  })
  model({
    # Central (blood) volume from BSA (Anaya 2021 Eq. 8, converted from mL to L)
    vc <- cov_bsa_vc * BSA + vc_int

    cl <- exp(lcl)
    k12 <- exp(lk12)
    k21 <- exp(lk21)
    kel <- cl / vc

    # Amount form of Anaya 2021 Eqs. 6-7; the paper's peripheral
    # concentration is referenced to the central volume, so its
    # concentration ODEs are this system divided by vc.
    d / dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d / dt(peripheral1) <- k12 * central - k21 * peripheral1

    # mg / L = ug/mL
    Cc <- central / vc
  })
}
