FDA_2009_gadobenate_sponsor <- function() {
  description <- paste(
    "Sponsor's (Bracco) two-compartment population PK model for gadolinium",
    "in blood after a single 0.1 mmol/kg intravenous dose of MultiHance",
    "(gadobenate dimeglumine) to healthy children aged 3 to 15.6 years",
    "(study 43,779-10), fitted with P-PHARM and reprinted in the FDA Office",
    "of Clinical Pharmacology pharmacometric review of NDA 21-357",
    "supplement S-006 (2009). CL and V1 are proportional to body weight",
    "(per-kg parameters); k12 and k21 are rate constants. Doses are entered",
    "in mg of gadolinium. No residual error was reported. The FDA",
    "reviewer's model on the pooled data is packaged as",
    "FDA_2009_gadobenate_reviewer."
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Office of Clinical Pharmacology",
    "(Fourie J, Tornoe CW). Office of Clinical Pharmacology: Pharmacometric",
    "Review, NDA 21-357/S-006 (MultiHance / gadobenate dimeglumine injection,",
    "0.1 mmol/kg; Bracco Diagnostics Inc.), submission date 2009-04-17,",
    "signed 2009-12-07. Pediatric Clinical Pharmacology (PREA) review posted",
    "under Drugs@FDA NDA021357 (original approval 2004-11-23). Section 4",
    "'Results of Sponsor's Analysis', Table 1 (p. 4), reproducing Table D of",
    "sponsor study report 43,779-10.",
    "URL: https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/021357_Gadobendate_Clinpharm_PREA.pdf"
  )
  vignette <- "FDA_2009_gadobenate"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ug/mL"
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Baseline. CL and V1 are reported per kg (L/h/kg, L/kg), so both",
        "are proportional to body weight; k12 and k21 do not depend on it."
      ),
      source_name = "WT"
    )
  )

  compartmentData <- list(
    central = list(
      analyte = "gadobenate (as gadolinium)",
      units = "mg",
      specimen = "whole blood",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "gadobenate (as gadolinium)",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 25L,
    n_studies = 1L,
    age_range = "3.1-15.6 years",
    weight_range = "adolescents 45-79 kg; children not reliably reported",
    sex_female_pct = 44,
    race_ethnicity = c(Hispanic = 84, Black = 16),
    disease_state = "Healthy children and adolescents",
    dose_range = "Single intravenous dose of 0.1 mmol/kg MultiHance over 5 minutes",
    regions = "not reported",
    notes = paste(
      "Study 43,779-10 only (review Sections 4 and 4.1, Table 2): 16",
      "children (11 male, 5 female; all Hispanic) and 9 adolescents (3 male,",
      "6 female; 5 Hispanic, 4 Black). Section 4.1 gives the age range as",
      "3.1 to 15.6 years with one subject younger than 5 years. Table 2's",
      "weight row for the children (98.04, range 63.10-150, labelled kg) is",
      "not consistent with kilograms. The sponsor's multiple regression found",
      "no effect of age or sex on clearance or volume."
    )
  )

  ini({
    # Review Table 1 = sponsor study report 43,779-10 Table D 'Population
    # estimates (SD) of the pharmacokinetic parameters of gadolinium'.
    # Footnote 1: 'Parameters derived from the model'.
    lcl <- log(0.199)
    label("Blood clearance per kg body weight (L/h/kg)") # Table 1: CLb = 0.199 (SD 0.016) L/h/kg, CV 7.86%
    lvc <- log(0.170)
    label("Central (blood) volume per kg body weight (L/kg)") # Table 1: V1 = 0.170 (SD 0.031) L/kg, CV 18.2%
    lk12 <- log(2.36)
    label("Rate constant from central to peripheral compartment (1/h)") # Table 1: k12 = 2.36 (SD 0.57) 1/h, CV 24.3%
    lk21 <- log(1.98)
    label("Rate constant from peripheral to central compartment (1/h)") # Table 1: k21 = 1.98 (SD 0.11) 1/h, CV 5.39%

    # IIV: P-PHARM reports the population mean and the between-subject SD
    # of each parameter; the table's CV is SD/mean. Log-normal IIV with
    # omega^2 = log(1 + CV^2).
    etalcl ~ 0.006159 # Table 1: CLb CV 7.86%; log(1 + 0.0786^2)
    etalvc ~ 0.032586 # Table 1: V1 CV 18.2%; log(1 + 0.182^2)
    etalk12 ~ 0.057352 # Table 1: k12 CV 24.3%; log(1 + 0.243^2)
    etalk21 ~ 0.002901 # Table 1: k21 CV 5.39%; log(1 + 0.0539^2)

    propSd <- fixed(0)
    label("Proportional residual error; not reported (fraction)") # not reported in the review; see vignette Assumptions and deviations
  })

  model({
    cl <- exp(lcl + etalcl) * WT
    vc <- exp(lvc + etalvc) * WT
    k12 <- exp(lk12 + etalk12)
    k21 <- exp(lk21 + etalk21)
    kel <- cl / vc

    d / dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d / dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
