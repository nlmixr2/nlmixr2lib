Deshpande_2018_benzylpenicillin_preterm <- function() {
  description <- paste(
    "Monte Carlo simulation PK model for continuous intravenous",
    "benzylpenicillin in virtual preterm infants of gestational age 32 weeks",
    "or less with disseminated tuberculosis (Deshpande 2018 Table 3). Two",
    "compartments with linear elimination, all parameters normalised to body",
    "weight (CL 0.10 L/h/kg, Vc 0.36 L/kg, Q 0.774 L/h/kg, Vp 0.152 L/kg),",
    "so doses are given in mg/kg and no weight covariate is needed.",
    "Log-normal IIV from the Table 3 'domain of input' percentages, no",
    "residual error (simulation-only model, ADAPT 5 PRIOR). Adapted by the",
    "authors from Muller 2007. Siblings: Deshpande_2018_benzylpenicillin_pregnant",
    "and Deshpande_2018_benzylpenicillin_adult."
  )
  reference <- paste(
    "Deshpande D, Srivastava S, Bendet P, Martin KR, Cirrincione KN, Lee PS,",
    "Pasipanodya JG, Dheda K, Gumbo T. Antibacterial and sterilizing effect of",
    "benzylpenicillin in tuberculosis. Antimicrob Agents Chemother.",
    "2018;62(2):e02232-17. doi:10.1128/AAC.02232-17. PMID 29180526.",
    "PMCID PMC5786797. Parameters from Table 3 (domain of input) and the",
    "paragraph after it. Source of the authors' prior: Muller AE et al.",
    "Antimicrob Agents Chemother. 2007;51(10):3720-3725 (Deshpande 2018",
    "reference 50)."
  )
  vignette <- "Deshpande_2018_benzylpenicillin"
  # Continuous intravenous infusion into the central compartment (Results,
  # 'treated using continuous infusion').
  dosing <- "central"
  units <- list(time = "h", dosing = "mg/kg", concentration = "mg/L")

  # Amounts are per kilogram of body weight because the doses (U/kg/h) and
  # the volumes (L/kg) are both weight-normalised, so amount / volume is mg/L.
  compartmentData <- list(
    central = list(analyte = "benzylpenicillin", units = "mg/kg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "benzylpenicillin", units = "mg/kg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 10000L,
    age_range = "preterm infants, gestational age 32 weeks or less",
    weight_range = "not reported (parameters are per kg; no weight covariate)",
    race_ethnicity = "not reported",
    disease_state = paste(
      "Virtual preterm neonates with disseminated tuberculosis; the model is a",
      "Monte Carlo simulation prior, not fitted to patient data in this paper."
    ),
    dose_range = paste(
      "Continuous intravenous benzylpenicillin 5,000, 7,500, 10,000, 12,500,",
      "15,000, 20,000 and 40,000 U/kg/h (Figure 6C; 600 mg = 1 MIU, so 3 to",
      "24 mg/kg/h)."
    ),
    regions = "not applicable (in silico)",
    notes = paste(
      "10,000 virtual subjects per dose in subroutine PRIOR of ADAPT 5, with",
      "the time above the MIC over a 24-h infusion as the exposure. Serum",
      "concentrations were used for disseminated disease, with no",
      "protein-binding adjustment. The typical values equal the absolute",
      "estimates of Muller 2007 (CL 0.103 L/h, V1 0.359 L, Q 0.774 L/h, V2",
      "0.152 L at a cohort-mean weight of 1.195 kg) reported here per kg; see",
      "the vignette."
    )
  )

  ini({
    # Deshpande 2018 Table 3 'Value for parameter in domain of input (% IIV)',
    # preterm infants row, and the paragraph after Table 3 for Q and Vp.
    lcl <- log(0.10)
    label("Total clearance CL (L/h/kg)") # Table 3, preterm infants, total clearance 0.10 (16)
    lvc <- log(0.36)
    label("Central volume of distribution Vc (L/kg)") # Table 3, preterm infants, central vol 0.36 (39)
    lq <- log(0.774)
    label("Intercompartmental clearance Q (L/h/kg)") # Results after Table 3, 'domain of input ... of 0.774 liter/h/kg (40%) ... for intercompartmental clearance'
    lvp <- log(0.152)
    label("Peripheral volume of distribution Vp (L/kg)") # Results after Table 3, '0.152 liter/kg (17%) ... for peripheral volume'

    # IIV printed as % CV; encoded as log-normal omega^2 = log(1 + CV^2). The
    # ADAPT PRIOR covariance is not reported, so the etas are uncorrelated.
    etalcl ~ 0.0252778 # Table 3, CL IIV 16%: log(1 + 0.16^2)
    etalvc ~ 0.141586 # Table 3, Vc IIV 39%: log(1 + 0.39^2)
    etalq ~ 0.14842 # Results after Table 3, Q IIV 40%: log(1 + 0.40^2)
    etalvp ~ 0.0284903 # Results after Table 3, Vp IIV 17%: log(1 + 0.17^2)

    # Residual error: not reported; the source performs simulation only.
    propSd <- fixed(0)
    label("Proportional residual SD; 0; not reported (fraction)") # not reported: simulation-only model
  })

  model({
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # (mg/kg) / (L/kg) = mg/L, serum
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
