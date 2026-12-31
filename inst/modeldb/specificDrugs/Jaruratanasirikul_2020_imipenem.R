Jaruratanasirikul_2020_imipenem <- function() {
  description <- paste(
    "Two-compartment IV infusion PK model for imipenem in 10 critically ill",
    "Thai adults with life-threatening severe infections on extracorporeal",
    "membrane oxygenation (Jaruratanasirikul 2020), as coded in the",
    "authors' published Monte Carlo simulation program (Supplementary 4).",
    "Individual log k12, log k21, log kel and log clearance per kg are",
    "linear in serum albumin, Cockcroft-Gault creatinine clearance, APACHE",
    "II score, 48-hour net fluid balance and ECMO blood flow rate, with",
    "coefficients and a correlated 4 x 4 inter-individual variability",
    "block derived from the authors' Cholesky factor of the covariate and",
    "PK-parameter correlation matrix. Clearance is per-kg times body weight",
    "and the central volume is clearance / kel. The infusion solution",
    "degrades in the container by first-order kinetics with a per-patient",
    "rate constant, so the delivery rate is Dose * exp(-kdeg * t) / TINF.",
    "Residual error was not reported."
  )
  reference <- paste(
    "Jaruratanasirikul S, Vattanavanit V, Wongpoowarak W, Nawakitrangsan M,",
    "Samaeng M. Pharmacokinetics and Monte Carlo dosing simulations of",
    "imipenem in critically ill patients with life-threatening severe",
    "infections during support with extracorporeal membrane oxygenation.",
    "Eur J Drug Metab Pharmacokinet. 2020;45(6):735-747.",
    "doi:10.1007/s13318-020-00643-3. Model as coded in Electronic",
    "Supplementary Material, Supplementary 4 (QBasic Monte Carlo source",
    "code); individual estimates in Table 2; covariate summary in Table 1."
  )
  vignette <- "Jaruratanasirikul_2020_imipenem"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- c("infusion_container", "central")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Clearance is the simulated clearance per kg times body weight",
        "(Supplementary 4: DrugClearance = CLperkg * kg). Weight carries no",
        "other effect and is not part of the Cholesky factor. The",
        "simulations drew it uniformly over the cohort range 54-78 kg."
      ),
      source_name = "kg"
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "The source uses g/dL centred on the cohort mean 2.27 g/dL (SD",
        "0.4668; Supplementary 4 'Albumin' data line, Table 1); the",
        "canonical g/L column is divided by 10 inside model(). Simulated",
        "range 1.7-3.0 g/dL."
      ),
      source_name = "Alb"
    ),
    CRCL = list(
      description = "Creatinine clearance (Cockcroft-Gault)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Raw Cockcroft-Gault creatinine clearance in mL/min, NOT",
        "BSA-normalised (Results; Table 1 'CLCR (mL/min)'). Centred on the",
        "cohort mean 76.303 mL/min (SD 52.28; Supplementary 4 'CrCL' data",
        "line). Simulated bands 15-29.9, 30-59.9 and 60-120 mL/min."
      ),
      source_name = "CrCl"
    ),
    APACHE_II = list(
      description = "APACHE II score",
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Centred on the cohort mean 31.6 (SD 7.891; Supplementary 4",
        "'APACHE' data line, Table 1). Simulated range 19-43."
      ),
      source_name = "APACHE"
    ),
    FLUID_NET_48H = list(
      description = "Net fluid balance (intake minus output) over 48 h during imipenem administration",
      units = "L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Table 1 footnote: 'fluid intake minus fluid output for 48 h during",
        "administration of imipenem'. Centred on the cohort mean 5.294 L",
        "(SD 2.995; Supplementary 4 'FluidBalance' data line). Simulated",
        "range 1.66-11.51 L."
      ),
      source_name = "FB"
    ),
    Q_ECMO = list(
      description = "ECMO circuit blood flow rate",
      units = "L/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "One representative flow per patient during the PK study (Table 1",
        "'Flow rate (L/min)'), so time-fixed here. Centred on the cohort",
        "mean 2.99 L/min (SD 0.9398; Supplementary 4 'ECMO' data line).",
        "Simulated bands 1-2.99 and 3-5.5 L/min."
      ),
      source_name = "ECMO"
    ),
    TINF = list(
      description = "Duration over which the current infusion container is delivered",
      units = "h",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Set it on each record to the infusion length of the dose most",
        "recently given into infusion_container (1 or 4 h for the",
        "intermittent regimens, 24 h for the continuous regimens of",
        "Tables 3-4). TINF must not exceed the dosing interval, since the",
        "delivery is computed from the most recent dose only (podo/tad of",
        "infusion_container)."
      ),
      source_name = "InfusionTime"
    )
  )

  compartmentData <- list(
    # The prepared infusion solution before it enters the patient.
    infusion_container = list(analyte = "imipenem", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "imipenem", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "imipenem", units = "mg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 10L,
    n_studies = 1L,
    age_range = "18-67 years (mean 47.20, SD 13.85)",
    weight_range = "54-78 kg (mean 63.20, SD 8.66)",
    sex_female_pct = 40,
    race_ethnicity = "Thai (single centre in southern Thailand; race not tabulated)",
    disease_state = paste(
      "Critically ill adults with respiratory and/or cardiac failure and",
      "life-threatening severe (mostly Gram-negative) infections supported",
      "with ECMO (6 venoarterial, 4 venovenous); APACHE II 19-43, SOFA",
      "10-20, half with septic shock."
    ),
    renal_function = "Cockcroft-Gault creatinine clearance 17.46-150.45 mL/min (mean 76.30, SD 52.28)",
    dose_range = "Imipenem/cilastatin 0.5 g as a 1-h infusion every 6 h; PK sampled over the fourth dose",
    regions = "Thailand (Songklanagarind Hospital ICU, Hat Yai)",
    n_observations = "11 plasma samples per patient (pre-dose and 0.25-6 h after the fourth dose)",
    notes = paste(
      "Individual two-compartment fits by log-scale least squares in an",
      "Excel/Visual Basic program (Supplementary 3), one patient at a time;",
      "the population model is the geometric mean, geometric SD and",
      "correlation structure of the ten individual estimates as coded in",
      "the authors' QBasic Monte Carlo program (Supplementary 4), which",
      "simulated 20,000 patients per condition for Tables 3-4 and Figure 1."
    )
  )

  ini({
    # Means and SDs of the log individual estimates, Supplementary 4 data
    # lines; they reproduce the Table 2 geometric means and geometric SDs.
    lk12 <- 0.969437106
    label("Central-to-peripheral rate constant k12 at the cohort-mean covariates (1/h)") # Supp 4 data 'lnk12', 0.969437106 (exp = 2.64 /h, Table 2 geometric mean 2.64)
    lk21 <- 0.623788692
    label("Peripheral-to-central rate constant k21 at the cohort-mean covariates (1/h)") # Supp 4 data 'lnk21', 0.623788692 (exp = 1.87 /h, Table 2 geometric mean 1.86)
    lkel <- -0.223313465
    label("Elimination rate constant at the cohort-mean covariates (1/h)") # Supp 4 data 'lnke', -0.223313465 (exp = 0.80 /h, Table 2 geometric mean 0.8)
    lcl <- -1.853626562
    label("Clearance per kg body weight at the cohort-mean covariates (L/h/kg)") # Supp 4 data 'lnCLPerkg', -1.853626562 (exp = 0.157 L/h/kg)

    # Covariate effects on the log parameters, per unit of the covariate
    # deviation from its cohort mean. Supplementary 4 adds
    # sd_P * L[P, c] * (X_c - mean_c) / sd_c to the log parameter, with
    # L[P, c] the Cholesky coefficient of the standardized covariate c in
    # the row for parameter P and sd_P, mean_c, sd_c from the data lines.
    # Each value below is written as that product.
    cov_alb_k12 <- 1.041535089 * -0.061482451271627 / 0.466785699
    label("Effect of albumin on log k12 (dL/g)") # Supp 4 zlnk12 coefficient of ozAlb
    cov_crcl_k12 <- 1.041535089 * -0.0286559809045964 / 52.28493411
    label("Effect of CRCL on log k12 (min/mL)") # Supp 4 zlnk12 coefficient of ozCrCl
    cov_apache_ii_k12 <- 1.041535089 * 0.366986007426273 / 7.890923055
    label("Effect of APACHE II score on log k12 (unitless)") # Supp 4 zlnk12 coefficient of ozApache
    cov_fluid_net_48h_k12 <- 1.041535089 * 0.0228847803565521 / 2.995267378
    label("Effect of 48-h net fluid balance on log k12 (1/L)") # Supp 4 zlnk12 coefficient of ozFB
    cov_qecmo_k12 <- 1.041535089 * -0.0897284845422577 / 0.939799033
    label("Effect of ECMO flow rate on log k12 (min/L)") # Supp 4 zlnk12 coefficient of ozECMO

    cov_alb_k21 <- 0.885237734 * -0.171360369559526 / 0.466785699
    label("Effect of albumin on log k21 (dL/g)") # Supp 4 zlnk21 coefficient of ozAlb
    cov_crcl_k21 <- 0.885237734 * 0.13472130674955 / 52.28493411
    label("Effect of CRCL on log k21 (min/mL)") # Supp 4 zlnk21 coefficient of ozCrCl
    cov_apache_ii_k21 <- 0.885237734 * 0.363856081414632 / 7.890923055
    label("Effect of APACHE II score on log k21 (unitless)") # Supp 4 zlnk21 coefficient of ozApache
    cov_fluid_net_48h_k21 <- 0.885237734 * -0.136245037819755 / 2.995267378
    label("Effect of 48-h net fluid balance on log k21 (1/L)") # Supp 4 zlnk21 coefficient of ozFB
    cov_qecmo_k21 <- 0.885237734 * -0.0664957988569292 / 0.939799033
    label("Effect of ECMO flow rate on log k21 (min/L)") # Supp 4 zlnk21 coefficient of ozECMO

    cov_alb_kel <- 0.617185805 * 0.437372609143794 / 0.466785699
    label("Effect of albumin on log kel (dL/g)") # Supp 4 zlnke coefficient of ozAlb
    cov_crcl_kel <- 0.617185805 * 0.648181675417325 / 52.28493411
    label("Effect of CRCL on log kel (min/mL)") # Supp 4 zlnke coefficient of ozCrCl
    cov_apache_ii_kel <- 0.617185805 * -0.0272198646769285 / 7.890923055
    label("Effect of APACHE II score on log kel (unitless)") # Supp 4 zlnke coefficient of ozApache
    cov_fluid_net_48h_kel <- 0.617185805 * 0.057022295441334 / 2.995267378
    label("Effect of 48-h net fluid balance on log kel (1/L)") # Supp 4 zlnke coefficient of ozFB
    cov_qecmo_kel <- 0.617185805 * -0.485174429852822 / 0.939799033
    label("Effect of ECMO flow rate on log kel (min/L)") # Supp 4 zlnke coefficient of ozECMO

    cov_alb_cl <- 0.561060107 * 0.00478202158485218 / 0.466785699
    label("Effect of albumin on log clearance (dL/g)") # Supp 4 zlnCLperkg coefficient of ozAlb
    cov_crcl_cl <- 0.561060107 * 0.350676357019302 / 52.28493411
    label("Effect of CRCL on log clearance (min/mL)") # Supp 4 zlnCLperkg coefficient of ozCrCl
    cov_apache_ii_cl <- 0.561060107 * 0.0614179196412854 / 7.890923055
    label("Effect of APACHE II score on log clearance (unitless)") # Supp 4 zlnCLperkg coefficient of ozApache
    cov_fluid_net_48h_cl <- 0.561060107 * -0.0958212312662288 / 2.995267378
    label("Effect of 48-h net fluid balance on log clearance (1/L)") # Supp 4 zlnCLperkg coefficient of ozFB
    cov_qecmo_cl <- 0.561060107 * -0.13795537955013 / 0.939799033
    label("Effect of ECMO flow rate on log clearance (min/L)") # Supp 4 zlnCLperkg coefficient of ozECMO

    # Degradation of imipenem in the infusion solution (Supp 4 header and
    # DifferentialEquation sub: 'Degradation rate is 0.015738084 /hr SE =
    # 0.002668125 /hr'; kdegrade = 0.015738084 + fnRandomZ# * 0.002668125).
    kdeg <- 0.015738084
    label("First-order degradation rate constant of imipenem in the infusion solution (1/h)") # Supp 4 'Degradation rate is 0.015738084 /hr'

    # Remaining variability of the log PK parameters given the covariates:
    # diag(sd_P) %*% Lpk %*% t(Lpk) %*% diag(sd_P), with Lpk the 4 x 4
    # lower-right PK block of the Supp 4 Cholesky factor (rows zlnk12,
    # zlnk21, zlnke, zlnCLperkg; columns ozlnk12, ozlnk21, ozlnke,
    # ozlnCLperkg) and sd_P = 1.041535089, 0.885237734, 0.617185805,
    # 0.561060107 from the data lines.
    etalk12 + etalk21 + etalkel + etalcl ~ c(
      0.924403034,
      0.722003694, 0.624652053,
      0.103306674, 0.042708833, 0.056825024,
      -0.204091371, -0.050519311, -0.112713391, 0.266001797
    )
    # Additive normal between-patient variability of kdeg, SD 0.002668125 /h
    # (Supp 4 kdegrade line); variance = 0.002668125^2.
    etakdeg ~ 7.118891e-06

    # Residual error: not reported. The individual fits minimised the sum of
    # squared log residuals (Methods equation), i.e. an exponential error
    # model, but no residual variance is given.
    expSd <- fixed(0)
    label("Residual SD on the log scale; not reported in Jaruratanasirikul 2020 (unitless)")
  })

  model({
    # Covariate deviations from the cohort means (Supp 4 data lines). The
    # source enters albumin in g/dL.
    d_alb <- ALB / 10 - 2.27
    d_crcl <- CRCL - 76.303
    d_apache <- APACHE_II - 31.6
    d_fb <- FLUID_NET_48H - 5.294
    d_ecmo <- Q_ECMO - 2.99

    k12 <- exp(
      lk12 +
        cov_alb_k12 * d_alb +
        cov_crcl_k12 * d_crcl +
        cov_apache_ii_k12 * d_apache +
        cov_fluid_net_48h_k12 * d_fb +
        cov_qecmo_k12 * d_ecmo +
        etalk12
    )
    k21 <- exp(
      lk21 +
        cov_alb_k21 * d_alb +
        cov_crcl_k21 * d_crcl +
        cov_apache_ii_k21 * d_apache +
        cov_fluid_net_48h_k21 * d_fb +
        cov_qecmo_k21 * d_ecmo +
        etalk21
    )
    kel <- exp(
      lkel +
        cov_alb_kel * d_alb +
        cov_crcl_kel * d_crcl +
        cov_apache_ii_kel * d_apache +
        cov_fluid_net_48h_kel * d_fb +
        cov_qecmo_kel * d_ecmo +
        etalkel
    )
    # Supp 4: DrugClearance = CLperkg * kg; Vd = DrugClearance / ke, and
    # Conc = Block(1) / Vd, so Vd is the central volume.
    cl <- WT *
      exp(
        lcl +
          cov_alb_cl * d_alb +
          cov_crcl_cl * d_crcl +
          cov_apache_ii_cl * d_apache +
          cov_fluid_net_48h_cl * d_fb +
          cov_qecmo_cl * d_ecmo +
          etalcl
      )
    vc <- cl / kel
    vp <- vc * k12 / k21

    # Degradation in the infusion container. Supp 4 delivers
    # InfusionRate * exp(-kdegrade * MonitorQ) while MonitorQ (time since
    # the start of the current dose) is within the infusion time; the
    # container therefore holds Dose * exp(-kdeg * t) * (1 - t / TINF).
    kdeg_container <- kdeg + etakdeg
    t_container <- tad(infusion_container)
    delivery <- 0
    if (t_container >= 0 && t_container < TINF) {
      delivery <- podo(infusion_container) * exp(-kdeg_container * t_container) / TINF
    }

    d/dt(infusion_container) <- -kdeg_container * infusion_container - delivery
    d/dt(central) <- delivery - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ lnorm(expSd)
  })
}
