Encinas_2021_bilastine <- function() {
  description <- paste(
    "Two-compartment population PK model for bilastine in healthy adult",
    "volunteers following multiple-dose ophthalmic solution (0.6%, 1 drop in",
    "each eye once daily for 5 days; 0.42 mg/day, Study BOFT-0318-PK, n = 12)",
    "and single-dose intravenous administration (10 mg IV, Study BILA-2909/BA,",
    "n = 12). Pooled NONMEM v7.3 FOCEI analysis with first-order ocular",
    "absorption (no lag time), logit-transformed ocular relative bioavailability",
    "(F1 = 1 - 1/(1 + Frac), typical F1 = 59.2%; F1 = 1 for IV), exponential",
    "inter-individual variability on CL, Q, Vp, Ka, and Frac (none on Vc), and",
    "proportional residual error. No covariate analysis was performed."
  )
  reference <- paste(
    "Encinas E, Leal N, Rodriguez M, Fernandez N, Gonzalo A, Hernandez G.",
    "Simulation of systemic exposure after multiple ocular administration of",
    "bilastine ophthalmic solution for safety assessment in children.",
    "PAGE 29 (2021) Abstr 9618 [www.page-meeting.org/?abstract=9618]."
  )
  vignette <- "Encinas_2021_bilastine"
  dosing <- c("depot", "central")
  units <- list(time = "h", dosing = "mg", concentration = "pg/mL")

  compartmentData <- list(
    depot = list(
      analyte = "bilastine",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "bilastine",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "bilastine",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  # No covariate analysis was carried out (Encinas 2021 abstract and poster Methods).
  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 24L,
    n_studies = 2L,
    age_range = "not reported in abstract or poster",
    weight_range = "not reported in abstract or poster",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported in abstract or poster",
    disease_state = "healthy adult volunteers",
    dose_range = paste(
      "bilastine 0.6% (6 mg/mL) ophthalmic solution, 1 drop in each eye once",
      "daily for 5 days (0.42 mg/day; Study BOFT-0318-PK, n = 12) and single",
      "10 mg IV injection (Study BILA-2909/BA, n = 12)"
    ),
    notes = paste(
      "Pooled healthy-adult PK analysis in NONMEM v7.3 (FOCEI) reported in",
      "PAGE 29 (2021) Abstr 9618 and its accompanying poster. No covariate",
      "analysis was carried out. The poster additionally bridges the estimated",
      "adult ophthalmic absorption parameters (Ka, F1) onto previously published",
      "paediatric oral bilastine systemic PK parameters (Vozmediano et al. 2019)",
      "to simulate 28-day ocular exposure in children aged 2 to <18 years."
    )
  )

  ini({
    # Structural PK parameters (Poster table 'PopPK parameter estimates for
    # ocular bilastine in adults').
    lcl <- log(12.6)
    label("Systemic clearance CL (L/h)") # Poster table 'PopPK parameter estimates for ocular bilastine in adults': CL = 12.6 L/h (SEE 5.1%)
    lvc <- log(19.5)
    label("Central volume of distribution V2 (L)") # Poster table 'PopPK parameter estimates for ocular bilastine in adults': V2 = 19.5 L (SEE 7.3%)
    lq <- log(15.9)
    label("Inter-compartmental clearance Q (L/h)") # Poster table 'PopPK parameter estimates for ocular bilastine in adults': Q = 15.9 L/h (SEE 28.3%)
    lvp <- log(31.7)
    label("Peripheral volume of distribution V3 (L)") # Poster table 'PopPK parameter estimates for ocular bilastine in adults': V3 = 31.7 L (SEE 18.8%)
    lka <- log(0.345)
    label("First-order ocular absorption rate constant Ka (1/h)") # Abstract Results and poster table: Ka = 0.345 1/h (SEE 11.3%)
    # Relative bioavailability for the ocular route is parameterized on the
    # poster as F1 = 1 - 1/(1 + Frac) = Frac / (1 + Frac) with Frac = 1.45
    # (SEE 31.2%), giving typical F1 = 1.45 / 2.45 = 0.5918 (abstract: F = 59%).
    # With exponential IIV on Frac (Frac_i = Frac * exp(eta)), logit(F1_i) =
    # log(Frac_i) = log(1.45) + eta, so expit(logitfdepot + etalogitfdepot)
    # reproduces the poster equation exactly.
    logitfdepot <- log(1.45)
    label("Logit of ocular relative bioavailability F1; F1 = Frac/(1 + Frac) with Frac = 1.45 giving F1 = 0.592 (unitless)") # Poster equation F1 = 1 - (1/(1 + Frac)) and table row 'Frac' = 1.45 (SEE 31.2%); abstract reports F = 59%

    # Inter-individual variability (exponential IIV; converted via log(CV^2 + 1)).
    # Significant for all structural parameters except central volume V2
    # (abstract and poster Results).
    etalcl ~ log(0.145^2 + 1) # Poster table: omega_CL = 14.5% (SEE 41.5%)
    etalq ~ log(0.973^2 + 1) # Poster table: omega_Q = 97.3% (SEE 46.5%)
    etalvp ~ log(0.821^2 + 1) # Poster table: omega_V3 = 82.1% (SEE 47.5%)
    etalka ~ log(0.113^2 + 1) # Poster table: omega_Ka = 11.3% (SEE 189%)
    etalogitfdepot ~ log(0.772^2 + 1) # Poster table: omega_Frac = 77.2% (SEE 41.6%); exponential IIV on Frac equals additive eta on logit(F1)

    # Residual error (proportional).
    propSd <- 0.336
    label("Proportional residual error (fraction)") # Poster table: sigma = 33.6% (SEE 12.7%)
  })

  model({
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc)
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp)
    ka <- exp(lka + etalka)
    # Equivalent to Frac_i = 1.45 * exp(etalogitfdepot); F1 = 1 - 1 / (1 + Frac_i).
    fdepot <- expit(logitfdepot + etalogitfdepot)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Ocular relative bioavailability applies to depot doses; IV doses into
    # central have F = 1.
    f(depot) <- fdepot

    # State amounts are in mg and volumes in L, so central / vc is in mg/L;
    # multiply by 1e6 to obtain pg/mL (units of the poster GOF and VPC plots).
    Cc <- central / vc * 1e6
    Cc ~ prop(propSd)
  })
}
