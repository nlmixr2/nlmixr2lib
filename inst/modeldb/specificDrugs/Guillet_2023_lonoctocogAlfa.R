Guillet_2023_lonoctocogAlfa <- function() {
  description <- "Two-compartment population PK model for factor VIII (FVIII) activity (IU/dL) after intravenous rVIII-SingleChain (lonoctocog alfa, Afstyla) prophylaxis in French real-world patients with hemophilia A (OPERA study; Guillet 2023). Zero-order input into the central compartment, first-order elimination, and an estimated endogenous (basal) FVIII level added to the drug-derived activity. Clearance and central volume scale with body weight (power exponents 0.64 and 0.87, centred at 68 kg). The sparse real-world data were fitted in Monolix with the Zhang 2017 phase II/III model as a prior; log-normal IIV on CL, V1 and the endogenous level, and combined proportional plus additive residual error."
  reference <- paste(
    "Guillet B, Hassoun A, Wibaut B, Harroche A, Biron-Andreani C, Repesse Y,",
    "d'Oiron R, Tardy B, Pan Petesch B, Chamouni P, Gay V, Fouassier M,",
    "Pouplard C, Martin C, Catovic H, Delavenne X. A French Real-World",
    "Evidence Study Evaluating the Efficacy, Safety, and Pharmacokinetic",
    "Parameters of rVIII-SingleChain in Patients with Hemophilia A Receiving",
    "Prophylaxis. Thromb Haemost. 2023;123(5):490-500.",
    "doi:10.1055/s-0043-1761449. PMID:36758611.",
    "PMCID:PMC10113037. Final estimates are in Table 2; the prior model is",
    "Zhang Y et al. J Thromb Haemost. 2017;15(6):1106-1114",
    "(doi:10.1111/jth.13662).",
    sep = " "
  )
  vignette <- "Guillet_2023_lonoctocogAlfa"
  units <- list(time = "h", dosing = "IU", concentration = "IU/dL")
  dosing <- "central"

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power scaling of CL (exponent 0.64) and V1 (exponent 0.87), centred at 68 kg (Table 2 rows 'WT effect on CL' and 'WT effect on V1'; Table 2 footnote b gives the 68 kg reference weight). The footnote names 'V1 and V2' although V2 carries no weight effect; 68 kg is applied to both the CL and V1 effects, as in the Zhang 2017 prior model. PK cohort median 70 kg (range 15-100; Supplementary Table S1).",
      source_name = "WT"
    )
  )

  compartmentData <- list(
    central = list(
      analyte = "lonoctocog alfa (FVIII activity)",
      units = "IU",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "lonoctocog alfa (FVIII activity)",
      units = "IU",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 34L,
    n_studies = 1L,
    age_range = "3-69 years",
    age_median = "31 years",
    weight_range = "15-100 kg",
    weight_median = "70 kg",
    sex_female_pct = 0,
    race_ethnicity = NULL,
    disease_state = "Hemophilia A (severe, moderate or mild) without active FVIII inhibitors, on rVIII-SingleChain prophylaxis (or on-demand treatment) after switching from another FVIII product; 28 adolescents/adults (>= 12 years) and 6 children (< 12 years).",
    dose_range = "Real-world intravenous rVIII-SingleChain prophylaxis, typically about 2 infusions per week (mean weekly consumption about 80-93 IU/kg).",
    regions = "France (14 hemophilia treatment centres).",
    notes = "OPERA real-world study, interim analysis January 2018 - September 2021. 76 trough-type FVIII levels (19 chromogenic, 57 one-stage chronometric; mean 1.8 per patient, range 1-5) collected at routine visits; chronometric results were multiplied by 2 before analysis to put them on the chromogenic scale. LLOQ 1 IU/dL (4 samples below), handled by the SAEM right-truncated likelihood in Monolix. Typical structural values were estimated with the Zhang 2017 phase II/III model (130 patients) as a prior. Demographics: Supplementary Table S1 (39 patients with PK data) and Results text (34 analysed)."
  )

  ini({
    # Structural parameters. Table 2 'Population PK model parameter estimates
    # of FVIII activity' (Monolix, estimated with the Zhang 2017 prior).
    lcl <- log(1.90); label("Clearance at 68 kg (dL/h)") # Table 2 CL 1.90 dL/h (RSE 6.2%)
    lvc <- log(31.99); label("Central volume of distribution at 68 kg (dL)") # Table 2 V1 31.99 dL (RSE 5.2%)
    lq <- log(1.33); label("Intercompartmental clearance (dL/h)") # Table 2 Q 1.33 dL/h (RSE 0.1%)
    lvp <- log(2.6); label("Peripheral volume of distribution (dL)") # Table 2 V2 2.6 dL (RSE 0.2%)

    # Table 2 reports BASE, the variances and the residual error with no RSE
    # ('-'): they were not estimated in the final model, consistent with the
    # Methods' 'fix them to their previous estimated values' strategy. The
    # all-fixed model #1 (Supplementary Fig. S2A) shows the same baseline
    # distribution these values imply.
    lrbase <- fixed(log(0.76)); label("Endogenous (basal) FVIII activity (IU/dL)") # Table 2 BASE 0.76 IU/dL (RSE '-')

    cov_wt_cl <- 0.64; label("Power exponent of body weight on CL, centred at 68 kg (unitless)") # Table 2 'WT effect on CL' 0.64 (RSE 15.1%)
    cov_wt_vc <- 0.87; label("Power exponent of body weight on V1, centred at 68 kg (unitless)") # Table 2 'WT effect on V1' 0.87 (RSE 9.7%)

    # IIV, log-normal. Table 2 footnote a: 'Values shown represent the variance
    # of the random effect'. Reproducing the Figure 4 trough medians, 90% PIs
    # and percentages above 1 IU/dL confirms the variance reading.
    etalcl ~ fixed(0.0583) # Table 2 omega2 CL 0.0583 (variance; RSE '-')
    etalvc ~ fixed(0.0388) # Table 2 omega2 V1 0.0388 (variance; RSE '-')
    etalrbase ~ fixed(0.344) # Table 2 omega2 BASE 0.344 (variance; RSE '-')

    # Residual error. Table 2 headers the rows sigma2 (variances); the SDs are
    # their square roots.
    propSd <- fixed(0.330151); label("Proportional residual SD (fraction)") # Table 2 sigma2 prop 0.109; sqrt(0.109) = 0.3302 (RSE '-')
    addSd <- fixed(1.072381); label("Additive residual SD (IU/dL)") # Table 2 sigma2 add 1.15; sqrt(1.15) = 1.0724 IU/dL (RSE '-')
  })

  model({
    cl <- exp(lcl + etalcl) * (WT / 68)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 68)^cov_wt_vc
    q <- exp(lq)
    vp <- exp(lvp)
    rbase <- exp(lrbase + etalrbase)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Observed FVIII activity = endogenous level + drug-derived activity
    # (Methods: 'a parameter for basal FVIII level (baseline)').
    Cc <- rbase + central / vc
    Cc ~ prop(propSd) + add(addSd)
  })
}
