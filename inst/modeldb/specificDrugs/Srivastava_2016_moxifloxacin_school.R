Srivastava_2016_moxifloxacin_school <- function() {
  description <- paste(
    "One-compartment population pharmacokinetic prior for moxifloxacin in",
    "school-aged children (older than 4 years and up to 9 years), used by Srivastava 2016 for 10,000-child Monte Carlo dose",
    "selection in disseminated (including meningeal) tuberculosis (Table 1).",
    "Clearance and volume are proportional to body weight (L/h/kg, L/kg) with",
    "log-normal between-child variability and no other covariates; the",
    "absorption process of the simulated oral doses is not reported, so doses",
    "enter the central compartment and the model is suited to the",
    "AUC0-24-based targets the paper used. Ccsf applies the paper's fixed",
    "CSF:plasma AUC0-24 ratio of 0.8. No residual error was used in the",
    "simulations, so propSd is fixed at 0."
  )
  reference <- paste(
    "Srivastava S, Deshpande D, Pasipanodya J, Nuermberger E, Swaminathan S,",
    "Gumbo T. Optimal clinical doses of faropenem, linezolid, and",
    "moxifloxacin in children with disseminated tuberculosis: Goldilocks.",
    "Clin Infect Dis. 2016;63(Suppl 3):S102-S109. doi:10.1093/cid/ciw483.",
    "PMCID: PMC5064158. Table 1 parameters for moxifloxacin are from the Bayer HealthCare paediatric study NCT01049022."
  )
  vignette <- "Srivastava_2016_faropenem_linezolid_moxifloxacin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "moxifloxacin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Clearance and volume are linear in body weight (Table 1 reports them per kg); doses were given in mg/kg.",
      source_name = "WT"
    )
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 1L,
    age_range = ">4 to 9 years",
    disease_state = "children with disseminated or intrathoracic tuberculosis, including tuberculous meningitis (simulated); the prior was observed in the Bayer HealthCare paediatric study NCT01049022",
    dose_range = "oral moxifloxacin 2.5, 5, 7.5, 10, 15 and 20 mg/kg once daily (simulated); 20 mg/kg/day selected",
    regions = NA_character_,
    notes = paste(
      "Srivastava 2016 entered the Table 1 means and %CV of clearance and",
      "volume into the ADAPT 5 PRIOR subroutine and simulated 10,000 children",
      "per age group; the paper's simulated mean (%CV) AUC0-24 after 5 mg/kg was 20.74 mg*h/L (37.35%), against 19.73 (30.53%) observed (Results). Table 1 reports arithmetic means of the",
      "log-normal parameters, so the typical (median) values encoded here are",
      "mean / sqrt(1 + CV^2)."
    )
  )

  paper_specific_parameters <- c("lratio_csf_central")

  ini({
    # Table 1 prints the arithmetic mean of a log-normal parameter; the median
    # (the exp(theta) of this model) is mean / sqrt(1 + CV^2).
    lcl <- log(0.25 / sqrt(1 + 0.3687^2))
    label("Clearance per kg body weight, median (L/h/kg)") # Table 1, 'Moxifloxacin' / 'School age', PRIOR 'Mean SCL, L/h/kg (%CV)' = 0.25 (36.87); simulated 0.25 (37.28)
    lvc <- log(2.08 / sqrt(1 + 0.3337^2))
    label("Central volume per kg body weight, median (L/kg)") # Table 1, 'Moxifloxacin' / 'School age', PRIOR 'Mean Volume, L/kg (%CV)' = 2.08 (33.37); simulated 2.08 (33.09)

    lratio_csf_central <- fixed(log(0.8))
    label("CSF:plasma AUC0-24 ratio (unitless)") # Methods, 'CSF/plasma AUC0-24 ratios of ... 0.8 for moxifloxacin'; 'The CSF AUC0-24/MIC ratios were calculated as 0.80 of those in plasma'

    # IIV printed as %CV of a log-normal parameter; omega^2 = log(1 + CV^2).
    etalcl ~ 0.12746 # Table 1, PRIOR SCL %CV 36.87 -> log(1 + 0.3687^2)
    etalvc ~ 0.10558 # Table 1, PRIOR volume %CV 33.37 -> log(1 + 0.3337^2)

    propSd <- fixed(0)
    label("Proportional residual error; not used in the simulations (fraction)") # No residual error reported or used in the Monte Carlo simulation
  })

  model({
    cl <- exp(lcl + etalcl) * WT
    vc <- exp(lvc + etalvc) * WT
    ratio_csf_central <- exp(lratio_csf_central)
    kel <- cl / vc

    d/dt(central) <- -kel * central

    Cc <- central / vc
    # CSF concentration used for the tuberculous-meningitis targets: the
    # paper scales the plasma AUC0-24 by a fixed CSF:plasma ratio.
    Ccsf <- ratio_csf_central * Cc

    Cc ~ prop(propSd)
  })
}
