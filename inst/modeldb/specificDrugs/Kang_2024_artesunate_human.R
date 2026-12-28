Kang_2024_artesunate_human <- function() {
  description <- paste(
    "Allometric human projection (not fitted to human data). Parent-",
    "metabolite PK model for oral artesunate and dihydroartemisinin in",
    "whole blood, each with one compartment, with ka, Vss/F, CL/F,",
    "Vm/(F*Fm) and CLm/(F*Fm) predicted for humans by simple allometric",
    "scaling (Y = a * W^b) of the hamster and rat model estimates and",
    "published dog IV values (Kang et al. 2024, Int J Mol Sci 25:6998,",
    "Figure 4). The ka exponent is fixed at -0.25. The paper predicts the",
    "parameters for a 70 kg man only; the exponents are carried here as",
    "body-weight effects centred on 70 kg. The auto-induction parameters",
    "were not scaled, so this projection has no enzyme pool. The paper",
    "reports that its predicted artesunate Vss/F (0.014 L) and CL/F and the",
    "dihydroartemisinin Vss are more than 2-fold below published human",
    "values; ka and the dihydroartemisinin clearance fall within the",
    "reported human range. Amounts in nmol, concentrations in nmol/L. No",
    "between-subject or residual variability."
  )
  reference <- paste(
    "Kang DW, Kim JH, Kim KM, Cho SJ, Choi GW, Cho HY. Inter-Species",
    "Pharmacokinetic Modeling and Scaling for Drug Repurposing of",
    "Pyronaridine and Artesunate. Int J Mol Sci. 2024;25(13):6998.",
    "doi:10.3390/ijms25136998.",
    sep = " "
  )
  vignette <- "Kang_2024_pyronaridine_artesunate_interspecies"
  units <- list(time = "h", dosing = "nmol", concentration = "nmol/L")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters through the interspecies allometric exponents of Kang 2024",
        "Figure 4, centred on the 70 kg human the paper projects to. The",
        "exponents were estimated across species (0.10-9.52 kg animals);",
        "the paper does not evaluate them within the human weight range."
      ),
      source_name = "W"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "artesunate", units = "nmol", specimen = "administration site", verified = TRUE),
    central = list(analyte = "artesunate", units = "nmol", specimen = "whole blood", verified = TRUE),
    central_dihydroart = list(analyte = "dihydroartemisinin", units = "nmol", specimen = "whole blood", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 0L,
    n_studies = 0L,
    age_range = "adult",
    weight_range = "70 kg (projection reference)",
    disease_state = "Projected adult; no human data were fitted.",
    dose_range = "Not applicable (projection; doses in nmol of artesunate, MW 384.42 g/mol).",
    notes = paste(
      "Interspecies projection from golden hamsters (0.10 kg) and",
      "Sprague-Dawley rats (0.21 kg) fitted in the paper, plus dog values",
      "after IV artesunate taken from the literature (Kang 2024 ref. 42);",
      "see Kang 2024 Results 2.3 and Figure 4."
    )
  )

  ini({
    lka <- fixed(log(0.38))
    label("Predicted artesunate absorption rate constant ka for a 70 kg human (1/h)") # Kang 2024 Results 2.3: predicted ka = 0.38 1/h (Figure 4a: log Y = -0.250 log W + 0.0428)
    lvc <- fixed(log(0.0141))
    label("Predicted apparent artesunate volume Vss/F for a 70 kg human (L)") # Kang 2024 Figure 4b: log Y = -1.4725 log W + 0.8671 gives 0.0141 L at 70 kg; Results 2.3 prints it rounded as 0.01 L (= 0.0002 L/kg)
    lcl <- fixed(log(14.69))
    label("Predicted apparent artesunate clearance CL/F for a 70 kg human, forming dihydroartemisinin (L/h)") # Kang 2024 Results 2.3: predicted CL/F = 14.69 L/h (= 0.21 L/h/kg; Figure 4c: log Y = -0.1547 log W + 1.4524)
    lvc_dihydroart <- fixed(log(25.04))
    label("Predicted apparent dihydroartemisinin volume Vm/(F*Fm) for a 70 kg human (L)") # Kang 2024 Results 2.3: predicted Vm/(F*Fm) = 25.04 L (= 0.36 L/kg; Figure 4d: log Y = 1.2933 log W - 0.9876)
    lcl_dihydroart <- fixed(log(108.50))
    label("Predicted apparent dihydroartemisinin clearance CLm/(F*Fm) for a 70 kg human (L/h)") # Kang 2024 Results 2.3: predicted CLm/(F*Fm) = 108.50 L/h (= 1.55 L/h/kg; Figure 4e: log Y = 0.2509 log W + 1.5725)

    cov_wt_ka <- fixed(-0.25)
    label("Interspecies allometric exponent on artesunate ka (unitless)") # Kang 2024 Results 2.3 and Figure 4a: exponent fixed to -0.25 (ka not estimable in dogs)
    cov_wt_vc <- fixed(-1.4725)
    label("Interspecies allometric exponent on artesunate Vss/F (unitless)") # Kang 2024 Figure 4b legend and Discussion: b = -1.4725 (r2 = 0.9931)
    cov_wt_cl <- fixed(-0.1547)
    label("Interspecies allometric exponent on artesunate CL/F (unitless)") # Kang 2024 Figure 4c legend and Discussion: b = -0.1547 (r2 = 0.0254)
    cov_wt_vc_dihydroart <- fixed(1.2933)
    label("Interspecies allometric exponent on dihydroartemisinin Vm/(F*Fm) (unitless)") # Kang 2024 Figure 4d legend and Discussion: b = 1.2933 (r2 = 0.9352)
    cov_wt_cl_dihydroart <- fixed(0.2509)
    label("Interspecies allometric exponent on dihydroartemisinin CLm/(F*Fm) (unitless)") # Kang 2024 Figure 4e legend and Discussion: b = 0.2509 (r2 = 0.5105)

    # No human data were fitted, so there is no residual error.
    addSd <- fixed(0)
    label("Additive residual error for artesunate (nmol/L)") # not applicable to a projection; fixed at zero
    addSd_dihydroart <- fixed(0)
    label("Additive residual error for dihydroartemisinin (nmol/L)") # not applicable to a projection; fixed at zero
  })

  model({
    ka <- exp(lka) * (WT / 70)^cov_wt_ka
    vc <- exp(lvc) * (WT / 70)^cov_wt_vc
    cl <- exp(lcl) * (WT / 70)^cov_wt_cl
    vc_dihydroart <- exp(lvc_dihydroart) * (WT / 70)^cov_wt_vc_dihydroart
    cl_dihydroart <- exp(lcl_dihydroart) * (WT / 70)^cov_wt_cl_dihydroart

    kel <- cl / vc
    kel_dihydroart <- cl_dihydroart / vc_dihydroart

    # All artesunate elimination forms dihydroartemisinin (molar 1:1), as in
    # the animal parent-metabolite models of Kang 2024 Table 3, with the
    # enzyme pool at its drug-free value of 1.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central
    d/dt(central_dihydroart) <- kel * central - kel_dihydroart * central_dihydroart

    Cc <- central / vc
    Cc_dihydroart <- central_dihydroart / vc_dihydroart

    Cc ~ add(addSd)
    Cc_dihydroart ~ add(addSd_dihydroart)
  })
}
