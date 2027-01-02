Grimm_2023_gantenerumab <- function() {
  description <- "Gantenerumab PK model in cynomolgus monkeys (Grimm 2023): two-compartment plasma PK with brain extracellular distribution across six brain regions (brain_cerebellum, brain_hippocampus, brain_striatum, brain_cortex, choroid plexus, CSF)."
  reference <- paste(
    "Grimm HP, Schumacher V, Schafer M, Imhof-Jung S, Freskgard PO, Brady K,",
    "Hofmann C, Ruger P, Schlothauer T, Gopfert U, Hartl M, Rottach S, Zwick",
    "A, Seger S, Neff R, Niewoehner J, Janssen N. Delivery of the Brainshuttle",
    "amyloid-beta antibody fusion trontinemab to non-human primate brain and",
    "projected efficacious dose regimens in humans. MAbs. 2023;15(1):2261509.",
    "doi:10.1080/19420862.2023.2261509.",
    sep = " "
  )
  vignette <- "Grimm_2023"
  units <- list(time = "h", dosing = "mg/kg", concentration = "ng/mL")

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. analyte/specimen proposed by a local model from the
  # model description; units derived from the units block. verified = FALSE
  # means NOT checked against the source paper.
  compartmentData <- list(
    central = list(analyte = "gantenerumab", units = NA_character_, specimen = "plasma", verified = FALSE),
    peripheral1 = list(analyte = "gantenerumab", units = NA_character_, specimen = "plasma", verified = FALSE),
    brain_cerebellum = list(analyte = "gantenerumab", units = NA_character_, specimen = "tissue", verified = FALSE),
    brain_hippocampus = list(analyte = "gantenerumab", units = NA_character_, specimen = "tissue", verified = FALSE),
    brain_striatum = list(analyte = "gantenerumab", units = NA_character_, specimen = "tissue", verified = FALSE),
    brain_cortex = list(analyte = "gantenerumab", units = NA_character_, specimen = "tissue", verified = FALSE),
    brain_choroid_plexus = list(analyte = "gantenerumab", units = NA_character_, specimen = "tissue", verified = FALSE),
    csf = list(analyte = "gantenerumab", units = NA_character_, specimen = "CSF", verified = FALSE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric scaling of CL, Vc, Vp, and Q; reference weight 5 kg (cynomolgus monkey).",
      source_name = "WT"
    )
  )

  population <- list(
    n_subjects = "TODO: from source paper",
    n_studies = "TODO: from source paper",
    species = "cynomolgus monkey",
    age_range = "TODO: from source paper",
    weight_range = "TODO: from source paper (reference weight 5 kg)",
    sex_female_pct = "TODO: from source paper",
    disease_state = "Healthy non-human primates (cynomolgus monkey) used for gantenerumab brain-distribution PK characterization.",
    dose_range = "TODO: from source paper",
    regions = "Preclinical (non-human primate study)",
    notes = "Model is the reference gantenerumab (non-Brainshuttle) arm of Grimm 2023, used for comparison against trontinemab. Structural parameters from Table 1; brain-region parameters from Supplementary Table 1."
  )

  paper_specific_parameters <- c(
    "lfpla_cerebellum",
    "lfpla_hippocampus",
    "lfpla_striatum",
    "lfpla_cortex",
    "lfpla_choroid_plexus",
    "fpla_csf"
  )

  ini({
    # Structural plasma PK parameters — Table 1 (reference WT = 5 kg cynomolgus monkey)
    lvc <- log(50.8); label("Central volume of distribution (mL/kg)")                          # Table 1
    lcl <- log(0.537); label("Clearance (mL/h/kg)")                                            # Table 1
    lvp <- log(97.1); label("Peripheral volume of distribution (mL/kg)")                       # Table 1
    lq <- log(2.86); label("Intercompartmental clearance (mL/h/kg)")                           # Table 1
    cov_wt_cl_q  <- fixed(0.85); label("Allometric exponent for clearance; CL and Q (unitless)")           # text on page 11
    cov_wt_vc_vp <- fixed(1); label("Allometric exponent for volume; Vc and Vp (unitless)")                # text on page 11

    # Brain-region parameters — Supplementary Table 1
    # fpla_* are log-transformed so IIV follows the eta + transformed-name convention:
    # fpla_X = exp(lfpla_X + etalfpla_X) is mathematically equivalent to fpla_X * exp(eta).
    kp_cerebellum <- 0.726e-3; label("Brain distribution coefficient, brain_cerebellum (unitless)")  # Supp. Table 1
    kout_cerebellum <- 0.0624; label("Brain outflow rate, brain_cerebellum (1/h)")                   # Supp. Table 1
    lfpla_cerebellum <- log(1.26e-3); label("log residual plasma fraction, brain_cerebellum (fraction)")        # Supp. Table 1
    etalfpla_cerebellum ~ 1.93

    kp_hippocampus <- 0.298e-3; label("Brain distribution coefficient, brain_hippocampus (unitless)") # Supp. Table 1
    kout_hippocampus <- 0.0433; label("Brain outflow rate, brain_hippocampus (1/h)")                 # Supp. Table 1
    lfpla_hippocampus <- log(0.621e-3); label("log residual plasma fraction, brain_hippocampus (fraction)")     # Supp. Table 1
    etalfpla_hippocampus ~ 1.04

    kp_striatum <- 0.235e-3; label("Brain distribution coefficient, brain_striatum (unitless)")      # Supp. Table 1
    kout_striatum <- 0.0371; label("Brain outflow rate, brain_striatum (1/h)")                       # Supp. Table 1
    lfpla_striatum <- log(0.298e-3); label("log residual plasma fraction, brain_striatum (fraction)")           # Supp. Table 1
    etalfpla_striatum ~ 1.96

    kp_cortex <- 0.406e-3; label("Brain distribution coefficient, brain_cortex (unitless)")          # Supp. Table 1
    kout_cortex <- 0.0344; label("Brain outflow rate, brain_cortex (1/h)")                           # Supp. Table 1
    lfpla_cortex <- log(0.782e-3); label("log residual plasma fraction, brain_cortex (fraction)")               # Supp. Table 1
    etalfpla_cortex ~ 1.57

    kp_choroid_plexus <- 1.66e-3; label("Brain distribution coefficient, choroid plexus (unitless)") # Supp. Table 1
    kout_choroid_plexus <- 0.0318; label("Brain outflow rate, choroid plexus (1/h)")           # Supp. Table 1
    lfpla_choroid_plexus <- log(18.4e-3); label("log residual plasma fraction, choroid plexus (fraction)") # Supp. Table 1
    etalfpla_choroid_plexus ~ 1.09

    kp_csf <- 3.00e-3; label("Brain distribution coefficient, cerebrospinal fluid (unitless)") # Supp. Table 1
    kout_csf <- 0.0134; label("Brain outflow rate, cerebrospinal fluid (1/h)")                 # Supp. Table 1
    fpla_csf <- fixed(0); label("Residual plasma fraction, cerebrospinal fluid (fraction)")               # Supp. Table 1

    propSd <- 0; label("Proportional residual error (fraction)")
    addSd <- 0; label("Additive residual error (ng/mL)")
  })
  model({
    cl <- exp(lcl + log(WT/5)*cov_wt_cl_q)
    vc <- exp(lvc + log(WT/5)*cov_wt_vc_vp)
    vp <- exp(lvp + log(WT/5)*cov_wt_vc_vp)
    q <- exp(lq + log(WT/5)*cov_wt_cl_q)

    # Individual residual plasma fractions — exp(lfpla + etalfpla) keeps eta on log-scale
    # and matches the naming convention; equivalent to the original fpla * exp(bsv_fpla).
    fpla_cerebellum_i <- exp(lfpla_cerebellum + etalfpla_cerebellum)
    fpla_hippocampus_i <- exp(lfpla_hippocampus + etalfpla_hippocampus)
    fpla_striatum_i <- exp(lfpla_striatum + etalfpla_striatum)
    fpla_cortex_i <- exp(lfpla_cortex + etalfpla_cortex)
    fpla_choroid_plexus_i <- exp(lfpla_choroid_plexus + etalfpla_choroid_plexus)

    kel <- cl/vc
    k12 <- q/vc
    k21 <- q/vp

    d/dt(central) <- -kel*central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    # Unit conversion from mg/kg to ng/mL
    Cc <- central / vc * 1e6

    # Equation 1 (page 11): dCext/dt = kout*(Kp*Cpla - Cext)
    d/dt(brain_cerebellum) <- kout_cerebellum*(kp_cerebellum*Cc - brain_cerebellum)
    # Equation 2 (page 11): Cbrn = fpla*Cpla + Cext
    Cbrain_cerebellum <- fpla_cerebellum_i*Cc + brain_cerebellum

    d/dt(brain_hippocampus) <- kout_hippocampus*(kp_hippocampus*Cc - brain_hippocampus)
    Cbrain_hippocampus <- fpla_hippocampus_i*Cc + brain_hippocampus

    d/dt(brain_striatum) <- kout_striatum*(kp_striatum*Cc - brain_striatum)
    Cbrain_striatum <- fpla_striatum_i*Cc + brain_striatum

    d/dt(brain_cortex) <- kout_cortex*(kp_cortex*Cc - brain_cortex)
    Cbrain_cortex <- fpla_cortex_i*Cc + brain_cortex

    d/dt(brain_choroid_plexus) <- kout_choroid_plexus*(kp_choroid_plexus*Cc - brain_choroid_plexus)
    Cbrain_choroid_plexus <- fpla_choroid_plexus_i*Cc + brain_choroid_plexus

    d/dt(csf) <- kout_csf*(kp_csf*Cc - csf)
    Cbrain_csf <- fpla_csf*Cc + csf

    Cc ~ add(addSd) + prop(propSd)
  })
}
