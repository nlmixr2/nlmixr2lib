Ollier_2023_ACI5891v9_tg32 <- function() {
  description <- "Preclinical (hFcRn Tg32 transgenic mouse). Two-compartment linear population PK model for the charge-reduced anti-TDP-43 humanized monoclonal antibody ACI-5891.9 (framework VH1-69-2/VK2-28) after a single 40 mg/kg IV bolus in Tg32 mice (Ollier 2023)."
  reference <- "Ollier R, Fuchs A, Do Carmo S, Dimitriou A, Krishnan K, Loukili N, et al. Improved antibody pharmacokinetics by disruption of contiguous positive surface potential and charge reduction using alternate human framework. MAbs. 2023;15(1):2232087. doi:10.1080/19420862.2023.2232087"
  vignette <- "Ollier_2023_ACI5891_charge_variants"
  units <- list(time = "h", dosing = "ug", concentration = "ug/mL")

  compartmentData <- list(
    central = list(analyte = "ACI-5891.9", units = "ug", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "ACI-5891.9", units = "ug", specimen = "serum", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "hFcRn Tg32 transgenic mouse",
    n_subjects = 21,
    n_studies = 1,
    sex_female_pct = 0,
    disease_state = "Male homozygous hFcRn Tg32 transgenic mice (human FcRn knock-in) given a single 40 mg/kg IV bolus, sparse-sampled (max two samples per animal).",
    dose_range = "40 mg/kg single IV bolus",
    notes = "Parameters are body-weight-normalized (per kg) and encoded here on a 1 kg basis: volumes in mL, clearances in mL/h, so a 40 mg/kg dose is 40000 ug. Total antibody serum concentrations measured by ELISA. Model: 2-compartment with linear elimination from the central compartment, fit by NLME (Monolix SAEM). Charge reduction gave the lowest clearance and longest half-life (16.4 days) of the three variants in Tg32 mice. Estimates from Ollier 2023 Table 5 and Supplementary Table S3."
  )

  ini({
    # Structural parameters, per kg body weight (1 kg basis). Ollier 2023
    # Supplementary Table S3 (Tg32 mice), ACI-5891.9 column.
    lcl <- log(0.183) ; label("Clearance (mL/h/kg)")                        # Supp Table S3, ACI-5891.9: CL 0.183 mL/h/kg
    lvc <- log(20.8) ; label("Central volume of distribution (mL/kg)")      # Supp Table S3, ACI-5891.9: Vc 20.8 mL/kg
    lq <- log(2.8) ; label("Inter-compartmental clearance (mL/h/kg)")       # Supp Table S3, ACI-5891.9: Q1 2.8 mL/h/kg
    lvp <- log(79.0) ; label("Peripheral volume of distribution (mL/kg)")   # Supp Table S3, ACI-5891.9: Vp1 79.0 mL/kg

    # IIV (diagonal, log-scale variances). Ollier 2023 Supp Table S3 footnote:
    # all omegas fixed to 0.1 (CV 10%); a fixed omega of 0.1 (SD) is a
    # variance of 0.01.
    etalcl ~ fixed(0.01)                   # Supp Table S3 footnote: omega 0.1 (CV 10%)
    etalvc ~ fixed(0.01)                   # Supp Table S3 footnote: omega 0.1 (CV 10%)
    etalq ~ fixed(0.01)                    # Supp Table S3 footnote: omega 0.1 (CV 10%)
    etalvp ~ fixed(0.01)                   # Supp Table S3 footnote: omega 0.1 (CV 10%)

    # Residual error. error_ADD1 was not determined for ACI-5891.9 (Supp Table
    # S3 shows '.'), so the model carries the proportional term only. The
    # column names (error_PROP1 = fraction) are authoritative; the footnote
    # prose transposes the error descriptions (see vignette Errata).
    propSd <- 0.304 ; label("Proportional residual error (fraction)")       # Supp Table S3, ACI-5891.9: error_PROP1 0.304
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
