Kang_2024_pyronaridine_human <- function() {
  description <- paste(
    "Allometric human projection (not fitted to human data). One-compartment",
    "PK model with first-order absorption for oral pyronaridine in whole",
    "blood, with ka, Vss/F and CL/F predicted for humans by simple",
    "allometric scaling (Y = a * W^b) of the hamster, rat and dog model",
    "estimates (Kang et al. 2024, Int J Mol Sci 25:6998, Figure 3). The",
    "paper predicts the parameters for a 70 kg man only; the allometric",
    "exponents are carried here as body-weight effects centred on 70 kg so",
    "that the 70 kg typical values equal the published predictions. The",
    "paper projects no structure for humans; the single volume is the",
    "predicted Vss/F. The paper reports that its predicted Vss/F is 3- to",
    "4-fold below published human population estimates, while ka and CL/F",
    "fall within 2-fold. No between-subject or residual variability."
  )
  reference <- paste(
    "Kang DW, Kim JH, Kim KM, Cho SJ, Choi GW, Cho HY. Inter-Species",
    "Pharmacokinetic Modeling and Scaling for Drug Repurposing of",
    "Pyronaridine and Artesunate. Int J Mol Sci. 2024;25(13):6998.",
    "doi:10.3390/ijms25136998.",
    sep = " "
  )
  vignette <- "Kang_2024_pyronaridine_artesunate_interspecies"
  units <- list(time = "h", dosing = "mg", concentration = "ug/L")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters through the interspecies allometric exponents of Kang 2024",
        "Figure 3, centred on the 70 kg human the paper projects to. The",
        "exponents were estimated across species (0.10-9.52 kg animals);",
        "the paper does not evaluate them within the human weight range."
      ),
      source_name = "W"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "pyronaridine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "pyronaridine", units = "mg", specimen = "whole blood", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 0L,
    n_studies = 0L,
    age_range = "adult",
    weight_range = "70 kg (projection reference)",
    disease_state = "Projected adult; no human data were fitted.",
    dose_range = "Not applicable (projection; doses in mg of pyronaridine base).",
    notes = paste(
      "Interspecies projection from 108 golden hamsters (0.10 kg), 11",
      "Sprague-Dawley rats (0.21 kg) and 9 beagle dogs (9.52 kg); see",
      "Kang 2024 Results 2.3 and Figure 3."
    )
  )

  ini({
    lka <- fixed(log(1.44))
    label("Predicted absorption rate constant ka for a 70 kg human (1/h)") # Kang 2024 Results 2.3: predicted ka = 1.44 1/h (Figure 3a: log Y = -0.1928 log W + 0.5146)
    lvc <- fixed(log(1721.75))
    label("Predicted apparent volume Vss/F for a 70 kg human (L)") # Kang 2024 Results 2.3: predicted Vss/F = 1721.75 L (= 24.60 L/kg; Figure 3b: log Y = 0.8220 log W + 1.7193)
    lcl <- fixed(log(28.25))
    label("Predicted apparent clearance CL/F for a 70 kg human (L/h)") # Kang 2024 Results 2.3: predicted CL/F = 28.25 L/h (= 0.40 L/h/kg; Figure 3c: log Y = 0.7296 log W + 0.1048)

    cov_wt_ka <- fixed(-0.1928)
    label("Interspecies allometric exponent on ka (unitless)") # Kang 2024 Figure 3a legend and Discussion: b = -0.1928 (r2 = 0.2103)
    cov_wt_vc <- fixed(0.8220)
    label("Interspecies allometric exponent on Vss/F (unitless)") # Kang 2024 Figure 3b legend and Discussion: b = 0.8220 (r2 = 0.9564)
    cov_wt_cl <- fixed(0.7296)
    label("Interspecies allometric exponent on CL/F (unitless)") # Kang 2024 Figure 3c legend and Discussion: b = 0.7296 (r2 = 0.9967)

    # No human data were fitted, so there is no residual error.
    propSd <- fixed(0)
    label("Proportional residual error (fraction)") # not applicable to a projection; fixed at zero
  })

  model({
    ka <- exp(lka) * (WT / 70)^cov_wt_ka
    vc <- exp(lvc) * (WT / 70)^cov_wt_vc
    cl <- exp(lcl) * (WT / 70)^cov_wt_cl
    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # mg over L gives mg/L; x 1000 gives ug/L.
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
