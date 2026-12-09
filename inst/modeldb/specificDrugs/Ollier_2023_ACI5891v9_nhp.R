Ollier_2023_ACI5891v9_nhp <- function() {
  description <- "Preclinical (cynomolgus monkey). Two-compartment linear population PK model for the charge-reduced anti-TDP-43 humanized monoclonal antibody ACI-5891.9 (framework VH1-69-2/VK2-28) after a single 40 mg/kg IV bolus in non-human primates (Ollier 2023)."
  reference <- "Ollier R, Fuchs A, Do Carmo S, Dimitriou A, Krishnan K, Loukili N, et al. Improved antibody pharmacokinetics by disruption of contiguous positive surface potential and charge reduction using alternate human framework. MAbs. 2023;15(1):2232087. doi:10.1080/19420862.2023.2232087"
  vignette <- "Ollier_2023_ACI5891_charge_variants"
  units <- list(time = "h", dosing = "ug", concentration = "ug/mL")

  compartmentData <- list(
    central = list(analyte = "ACI-5891.9", units = "ug", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "ACI-5891.9", units = "ug", specimen = "serum", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "cynomolgus monkey (Macaca fascicularis)",
    n_subjects = 4,
    n_studies = 1,
    sex_female_pct = 0,
    disease_state = "Healthy male cynomolgus monkeys (>=2 years, >=2 kg) given a single 40 mg/kg IV bolus.",
    dose_range = "40 mg/kg single IV bolus",
    notes = "Parameters are body-weight-normalized (per kg) and encoded here on a 1 kg basis: volumes in mL, clearances in mL/h, so a 40 mg/kg dose is 40000 ug. Total antibody serum concentrations measured by ELISA. Model: 2-compartment with linear elimination from the central compartment, fit by NLME (Monolix SAEM). Charge reduction (Fv net charge +4.3 vs +10.1 for ACI-5891.1) gave a six-fold lower clearance. Estimates from Ollier 2023 Table 2 and Supplementary Table S2."
  )

  ini({
    # Structural parameters, per kg body weight (1 kg basis). Ollier 2023
    # Supplementary Table S2 (NHP), ACI-5891.9 column.
    lcl <- log(0.083) ; label("Clearance (mL/h/kg)")                        # Supp Table S2, ACI-5891.9: CL 0.083 mL/hr/kg
    lvc <- log(23.3) ; label("Central volume of distribution (mL/kg)")      # Supp Table S2, ACI-5891.9: Vc 23.3 mL/kg
    lq <- log(0.4) ; label("Inter-compartmental clearance (mL/h/kg)")       # Supp Table S2, ACI-5891.9: Q1 0.4 mL/hr/kg
    lvp <- log(12.3) ; label("Peripheral volume of distribution (mL/kg)")   # Supp Table S2, ACI-5891.9: Vp1 12.3 mL/kg

    # IIV (diagonal, log-scale variances). Ollier 2023 Supp Table S2 footnote:
    # all omegas fixed to 0.1 (CV 10%); a fixed omega of 0.1 (SD) is a
    # variance of 0.01.
    etalcl ~ fixed(0.01)                   # Supp Table S2 footnote: omega 0.1 (CV 10%)
    etalvc ~ fixed(0.01)                   # Supp Table S2 footnote: omega 0.1 (CV 10%)
    etalq ~ fixed(0.01)                    # Supp Table S2 footnote: omega 0.1 (CV 10%)
    etalvp ~ fixed(0.01)                   # Supp Table S2 footnote: omega 0.1 (CV 10%)

    # Residual error. error_ADD1 was not determined for ACI-5891.9 (Supp Table
    # S2 shows '.'), so the model carries the proportional term only. The
    # column names (error_PROP1 = fraction) are authoritative; the footnote
    # prose transposes the error descriptions (see vignette Errata).
    propSd <- 0.142 ; label("Proportional residual error (fraction)")       # Supp Table S2, ACI-5891.9: error_PROP1 0.142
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

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
