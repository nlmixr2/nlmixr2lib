Lamirande_2026_ranibizumab_rabbit <- function() {
  description <- "Preclinical (rabbit). One-compartment population PK model for ranibizumab in the eye after intravitreal bolus injection in adult female New Zealand White rabbits (Lamirande 2026, Supplementary S1.G). The eye is a single compartment with an apparent volume V and first-order elimination k; concentrations are measured in aqueous humour, which the authors use as a proxy for the vitreous. Between-animal variability and between-eye (inter-occasion, each eye of an animal one occasion) variability on k; no random effect on V."
  reference <- "Lamirande P, Gaffney EA, Gertz M, Kunnecke B, Bielser T, Bruns A, Crawshaw JR, Wessels U, Rampazzo A, Maini PK, Caruso A. Individual-Eye Pharmacokinetics of Intravitreal Ranibizumab: Linking Ocular Geometry to Drug Retention Using MRI and Modeling. Invest Ophthalmol Vis Sci. 2026;67(12):31. doi:10.1167/iovs.67.12.31."
  vignette <- "Lamirande_2026_ranibizumab_rabbit"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    central = list(analyte = "ranibizumab", units = "mg", specimen = "aqueous humour", verified = TRUE)
  )

  covariateData <- list(
    OCC = list(
      description = "Eye of the animal, treated as the occasion for the inter-occasion variability on k (1 = left eye, 2 = right eye).",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = "Supplementary S1.G: 'each eye of an individual treated as a separate occasion'. The supplement does not say which eye was occasion 1; the left / right assignment here is arbitrary and has no numeric effect because both occasions share one IOV variance. Each eye is a separate dynamic system (its own intravitreal dose and its own aqueous-humour samples), so simulate one eye per subject row with OCC constant within that eye, and carry the animal-level eta across the two eyes of an animal when the nesting matters (see the vignette).",
      source_name = "occasion (eye)"
    )
  )

  population <- list(
    species = "rabbit (New Zealand White)",
    n_subjects = 33L,
    n_studies = 3L,
    age_range = "23-27 weeks",
    weight_range = "2.9-4.0 kg",
    weight_mean = "3.4 kg",
    sex_female_pct = 100,
    disease_state = "Healthy adult rabbits (no ocular disease model).",
    dose_range = "0.5 mg ranibizumab in 30 uL per eye by intravitreal injection into both eyes: a single dose (group 2) or three doses at 0, 336 and 672 h (group 3).",
    regions = "F. Hoffmann-La Roche, Basel, Switzerland (studies SRS1638, SRS1836, SRS1837).",
    notes = "39 rabbits were enrolled (main text, Study Design and Table 1); PK data were obtained from 33 animals (Results, Experimental Pharmacokinetics). 378 in-life aqueous-humour samples, 90 (24%) below the LLQ and omitted (M1 method); terminal ex-vivo aqueous-humour samples were excluded (Supplementary S1.A). Anti-drug antibodies were detected in some animals but did not change the half-life materially (3.62 vs 3.67 days, main text)."
  )

  ini({
    # Supplementary S1.G Table G1: Monolix 2024R1 SAEM, log-normal population parameters.
    lvc <- log(14.6); label("Apparent ocular volume V (mL)") # Table G1 'Vpop (ml)' = 14.6 (SE 0.599)
    lkel <- log(0.00798); label("First-order ocular elimination rate constant k (1/h)") # Table G1 'kpop (h-1)' = 0.00798 (SE 0.000139)

    # Table G1 prints the random-effect STANDARD DEVIATIONS; variances = SD^2.
    etalkel ~ 0.00224676 # Table G1 'omega_k (IIV on k)' SD = 0.0474; 0.0474^2
    etaiov_kel_1 ~ 0.00087025 # Table G1 'gamma_k (IOV on k)' SD = 0.0295; 0.0295^2 (eye 1)
    etaiov_kel_2 ~ fixed(0.00087025) # same IOV variance for eye 2 (one gamma_k for both occasions)

    # The Monolix residual-error model is not reported. The main-text
    # likelihood for the same data and structural model is
    # ln y ~ N(ln C, sigma^2) with sigma fixed at 0.26 (Mathematical Methods
    # for Parameter Estimation; Supplementary S1.D).
    expSd <- fixed(0.26); label("Log-normal residual error SD on the log scale (unitless)") # Main text 'sigma = 0.26'; Supplementary S1.D
  })

  model({
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    iov_kel <- oc1 * etaiov_kel_1 + oc2 * etaiov_kel_2

    vc <- exp(lvc)
    kel <- exp(lkel + etalkel + iov_kel)

    d/dt(central) <- -kel * central

    # mg / mL -> ug/mL
    Cc <- central / vc * 1000
    Cc ~ lnorm(expSd)
  })
}
