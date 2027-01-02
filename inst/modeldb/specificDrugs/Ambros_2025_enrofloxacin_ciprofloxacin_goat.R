Ambros_2025_enrofloxacin_ciprofloxacin_goat <- function() {
  description <- paste(
    "Veterinary (pregnant goat). Joint parent + metabolite population PK model for",
    "enrofloxacin and its active metabolite ciprofloxacin after single 7.5 mg/kg",
    "intravenous and intramuscular enrofloxacin doses in five pregnant goats",
    "(Ambros 2025, Monolix). Enrofloxacin is two-compartment with first-order",
    "intramuscular absorption and incomplete bioavailability; only the unbound",
    "fraction (fu, estimated) distributes to the peripheral compartment, is cleared",
    "and is converted to ciprofloxacin. Ciprofloxacin is formed by a saturable",
    "Michaelis-Menten process driven by the unbound enrofloxacin concentration and",
    "is one-compartment, sharing the enrofloxacin central volume. Formation does not",
    "deplete the enrofloxacin central amount: Cl is the total enrofloxacin",
    "clearance. All parameters are body-weight normalised (doses in mg/kg,",
    "volumes in L/kg). No covariate was retained.",
    sep = " "
  )
  reference <- paste(
    "Ambros LA, Kreil V, de Lucas Burneo JJ, Tinti MG, San Andres Larrea MI,",
    "Lorenzutti AM. (2025). Pharmacokinetic and Pharmacodynamic Modeling of",
    "Enrofloxacin and Its Metabolite Ciprofloxacin in Pregnant Goats.",
    "Veterinary Sciences 12(6):588. doi:10.3390/vetsci12060588.",
    sep = " "
  )
  vignette <- "Ambros_2025_enrofloxacin_ciprofloxacin_goat"
  units <- list(
    time = "h",
    dosing = "mg/kg",
    concentration = "mg/L"
  )
  dosing <- c("depot", "central")

  compartmentData <- list(
    depot = list(
      analyte = "enrofloxacin",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "enrofloxacin",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "enrofloxacin",
      units = "mg/kg",
      specimen = "tissue",
      verified = TRUE
    ),
    central_cipro = list(
      analyte = "ciprofloxacin",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list()

  # Screened with the power model of Methods Eq. 6 but none retained
  # (Results 3.1: "None of the evaluated covariates produced a significant
  # effect on model parameters"); no point estimates are published.
  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Screened (Methods 2.6, Eq. 6) but not retained. Cohort mean 46.50 +/- 2.29 kg at the PK study."
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened (Methods 2.6, Eq. 6) but not retained. Cohort age range 2-3 years."
    ),
    PARITY = list(
      description = "Number of previous births (parity)",
      units = "count",
      type = "continuous",
      notes = "Screened as 'number of births' (Methods 2.6, Eq. 6) but not retained. Goats were in their first or second pregnancy."
    )
  )

  population <- list(
    species = "goat (pregnant)",
    n_subjects = 5L,
    n_studies = 1L,
    age_range = "2-3 years",
    weight_range = "mean 46.50 +/- 2.29 kg",
    sex_female_pct = 100,
    disease_state = "Clinically healthy pregnant goats, each carrying twin fetuses; first or second pregnancy",
    gestation = "Days 89-91 and 99-101 of gestation for the two crossover periods",
    dose_range = "Single 7.5 mg/kg enrofloxacin (Floxagen 5%) IV into the jugular vein and IM into the semitendinosus muscle, two-period randomised crossover with a 10-day washout",
    sampling = "Rich plasma sampling 0-24 h after each dose (18 IV and 16 IM time points); enrofloxacin and ciprofloxacin quantified separately by HPLC, LLOQ 0.025 ug/mL",
    regions = "Argentina (Faculty of Veterinary Sciences, University of Buenos Aires)",
    notes = "Ambros 2025 Methods 2.1-2.2. A separate caesarean-section experiment at 145-147 days measured fetal/maternal plasma ratios (0.56 enrofloxacin, 0.03 ciprofloxacin) but these data were not part of the PK model."
  )

  ini({
    # Enrofloxacin (parent) -- Ambros 2025 Table 1
    lfdepot <- log(0.80); label("Bioavailability of the intramuscular dose (fraction)")            # Table 1: F = 0.80 (bootstrap 95% CI 0.59-0.92)
    lka <- log(0.25); label("Intramuscular absorption rate constant (1/h)")                         # Table 1: Ka = 0.25 1/h (0.19-0.33)
    lfu <- log(0.39); label("Unbound fraction of enrofloxacin in plasma (fraction)")                 # Table 1: fu = 0.39 (0.30-0.84)
    lcl <- log(0.81); label("Enrofloxacin clearance of the unbound drug from central (L/h/kg)")      # Table 1: Cl = 0.81 L/h/kg (0.43-1.52)
    lvc <- log(0.65); label("Central volume, shared by enrofloxacin and ciprofloxacin (L/kg)")       # Table 1: Vc = 0.65 L/kg (0.56-0.75), no IIV
    lq <- log(0.28); label("Enrofloxacin intercompartmental clearance (L/h/kg)")                    # Table 1: Q = 0.28 L/h/kg (0.15-0.54), no IIV
    lvp <- log(2.83); label("Enrofloxacin peripheral volume (L/kg)")                                # Table 1: Vp = 2.83 L/kg (1.27-6.3)

    # Ciprofloxacin (metabolite) -- Ambros 2025 Table 1
    lcl_cipro <- log(4.56); label("Ciprofloxacin clearance (L/h/kg)")                               # Table 1: Clm = 4.56 L/h/kg (3.45-6.04)
    # Table 1 labels Vmax 'mg/L/h', but the supplement MLXTRAN code adds
    # Vmax * Cu / (Km + Cu) directly to ddt_A4 (an amount), so Vmax enters the
    # model as an amount rate per kg (mg/kg/h). Encoded as the code applies it.
    lvmax <- log(4.61); label("Maximum ciprofloxacin formation rate (mg/kg/h)")                     # Table 1: Vmax = 4.61 (3.62-5.86); applied as in supplement code
    lkm <- log(0.86); label("Unbound enrofloxacin concentration at half-maximal formation (mg/L)") # Table 1: Km = 0.86 mg/L (0.45-1.63); 'Kmax' in supplement code

    # Between-subject variability. Table 1 reports IIV as CV%; Methods Eq. 6
    # gives every parameter an exponential random effect, so omega^2 =
    # log(1 + CV^2). Vc and Q carry no IIV. No correlations are reported.
    etalfdepot ~ 0.009891 # Table 1: F IIV CV 9.97%
    etalka ~ 0.064491 # Table 1: Ka IIV CV 25.81%
    etalfu ~ 0.013527 # Table 1: fu IIV CV 11.67%
    etalcl ~ 0.026159 # Table 1: Cl IIV CV 16.28%
    etalvp ~ 0.19035 # Table 1: Vp IIV CV 45.79%
    etalcl_cipro ~ 0.061474 # Table 1: Clm IIV CV 25.18%
    etalvmax ~ 0.00027221 # Table 1: Vmax IIV CV 1.65%
    etalkm ~ 0.016913 # Table 1: Km IIV CV 13.06%

    # Residual error: proportional, Methods Eq. 5 CONCobs = CONCpred + b * CONCpred * eps
    propSd <- 0.37; label("Proportional residual error, enrofloxacin (fraction)")                  # Table 1: residual error model, Enrofloxacin b = 0.37
    propSd_cipro <- 0.18; label("Proportional residual error, ciprofloxacin (fraction)")           # Table 1: residual error model, Ciprofloxacin b = 0.18
  })

  model({
    # Individual parameters (Methods Eq. 6 without covariates)
    fdepot <- exp(lfdepot + etalfdepot)
    ka <- exp(lka + etalka)
    fu <- exp(lfu + etalfu)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp + etalvp)
    cl_cipro <- exp(lcl_cipro + etalcl_cipro)
    vmax <- exp(lvmax + etalvmax)
    km <- exp(lkm + etalkm)

    # Unbound enrofloxacin concentration in central
    Cc_unbound <- fu * central / vc

    # ODEs as in the supplement MLXTRAN code: clearance, distribution and
    # metabolite formation act on the unbound drug; formation does not
    # subtract from the enrofloxacin central amount.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - cl * Cc_unbound - q * Cc_unbound + q / vp * peripheral1
    d/dt(peripheral1) <- q * Cc_unbound - q / vp * peripheral1
    d/dt(central_cipro) <- vmax * Cc_unbound / (km + Cc_unbound) - cl_cipro / vc * central_cipro

    f(depot) <- fdepot

    # Both analytes use the shared central volume (Methods 2.6)
    Cc <- central / vc
    Cc_cipro <- central_cipro / vc

    Cc ~ prop(propSd)
    Cc_cipro ~ prop(propSd_cipro)
  })
}
