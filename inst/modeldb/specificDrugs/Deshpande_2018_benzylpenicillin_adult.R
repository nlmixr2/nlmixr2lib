Deshpande_2018_benzylpenicillin_adult <- function() {
  description <- paste(
    "Monte Carlo simulation PK model for continuous intravenous",
    "benzylpenicillin in virtual nonpregnant adults with pulmonary",
    "tuberculosis (Deshpande 2018 Table 3). One compartment with linear",
    "elimination, parameters normalised to body weight (CL 0.3 L/h/kg, V 0.52",
    "L/kg), so doses are given in mg/kg and no weight covariate is needed.",
    "Log-normal IIV from the Table 3 'domain of input' percentages, no",
    "residual error (simulation-only model, ADAPT 5 PRIOR). Adapted by the",
    "authors from Komatsu 2016. Siblings: Deshpande_2018_benzylpenicillin_preterm",
    "and Deshpande_2018_benzylpenicillin_pregnant."
  )
  reference <- paste(
    "Deshpande D, Srivastava S, Bendet P, Martin KR, Cirrincione KN, Lee PS,",
    "Pasipanodya JG, Dheda K, Gumbo T. Antibacterial and sterilizing effect of",
    "benzylpenicillin in tuberculosis. Antimicrob Agents Chemother.",
    "2018;62(2):e02232-17. doi:10.1128/AAC.02232-17. PMID 29180526.",
    "PMCID PMC5786797. Parameters from Table 3 (domain of input). Source of",
    "the authors' prior: Komatsu T et al. (Deshpande 2018 reference 52)."
  )
  vignette <- "Deshpande_2018_benzylpenicillin"
  # Continuous intravenous infusion into the central compartment (Results,
  # 'treated using continuous infusion').
  dosing <- "central"
  units <- list(time = "h", dosing = "mg/kg", concentration = "mg/L")

  # Amounts are per kilogram of body weight because the doses (U/kg/h) and
  # the volume (L/kg) are both weight-normalised, so amount / volume is mg/L.
  compartmentData <- list(
    central = list(analyte = "benzylpenicillin", units = "mg/kg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 10000L,
    age_range = "not reported (virtual adults)",
    weight_range = "not reported (parameters are per kg; no weight covariate)",
    race_ethnicity = "not reported",
    disease_state = paste(
      "Virtual nonpregnant adults with pulmonary tuberculosis; the model is a",
      "Monte Carlo simulation prior, not fitted to patient data in this paper."
    ),
    dose_range = paste(
      "Continuous intravenous benzylpenicillin 5,000, 10,000, 20,000, 30,000",
      "and 40,000 U/kg/h (Figure 6E; 600 mg = 1 MIU, so 3 to 24 mg/kg/h)."
    ),
    regions = "not applicable (in silico)",
    notes = paste(
      "10,000 virtual subjects per dose in subroutine PRIOR of ADAPT 5, with",
      "the time above the MIC over a 24-h infusion as the exposure. The",
      "authors assumed a 1:1 ratio of effective lung to serum concentration",
      "(up to 2-fold penetration offset by 50% protein binding); a",
      "sensitivity analysis halved it. Komatsu 2016 (in this library as",
      "Komatsu_2016_penicillinG) has CL proportional to creatinine clearance",
      "and V 28.9 L; the per-kg values here are the authors' own."
    )
  )

  ini({
    # Deshpande 2018 Table 3 'Value for parameter in domain of input (% IIV)',
    # nonpregnant adults row.
    lcl <- log(0.3)
    label("Total clearance CL (L/h/kg)") # Table 3, nonpregnant adults, total clearance 0.3 (40)
    lvc <- log(0.52)
    label("Central volume of distribution V (L/kg)") # Table 3, nonpregnant adults, central vol 0.52 (104)

    # IIV printed as % CV; encoded as log-normal omega^2 = log(1 + CV^2). The
    # ADAPT PRIOR covariance is not reported, so the etas are uncorrelated.
    etalcl ~ 0.14842 # Table 3, CL IIV 40%: log(1 + 0.40^2)
    etalvc ~ 0.733137 # Table 3, V IIV 104%: log(1 + 1.04^2)

    # Residual error: not reported; the source performs simulation only.
    propSd <- fixed(0)
    label("Proportional residual SD; 0; not reported (fraction)") # not reported: simulation-only model
  })

  model({
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)

    kel <- cl / vc

    d/dt(central) <- -kel * central

    # (mg/kg) / (L/kg) = mg/L, serum
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
