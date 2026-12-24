Hubenak_2025_olanzapine_mouse_control <- function() {
  description <- paste(
    "Preclinical (mouse, male C57BL/6N, saline control). Joint parent-metabolite",
    "population PK model of olanzapine and its CYP1A2-formed metabolite",
    "N-desmethylolanzapine (DMO) after single oral (4 mg/kg) or intravenous",
    "(0.5 mg/kg) olanzapine or intravenous DMO (0.5 mg/kg) in control mice",
    "(Hubenak 2025). Both analytes follow linear two-compartment disposition",
    "with weight-normalised parameters (L/h/kg and L/kg) held fixed from",
    "single-analyte fits (Table S2). Presystemic first-pass DMO formation is",
    "modelled by splitting the absorbed oral fraction Fp.o.(O+DMO) (fdepot)",
    "into unchanged olanzapine (frel into depot at ka) and presystemic DMO",
    "(1 - frel into depot_ndmolz at ka_ndmolz); systemic plasma olanzapine",
    "converts unidirectionally to DMO at first-order rate kmet (partial",
    "metabolic clearance V1 * kmet, included within total plasma CL). For oral",
    "olanzapine, dose both depot and depot_ndmolz with the full oral dose in",
    "mg/kg; for IV olanzapine, dose central in mg/kg; for IV DMO, dose",
    "central_ndmolz directly in mg/kg DMO. Mass transfers from parent to",
    "metabolite carry the molar-mass ratio 298.41 / 312.43 so central_ndmolz",
    "holds DMO mass (mg/kg) and both Cc and Cc_ndmolz are in ng/mL."
  )
  reference <- paste(
    "Hubenak J, Mzik M, Lastuvkova H, Bayer D, Jandova L, Schreiberova J,",
    "Andrys C, Micuda S, Masopust J, Chladek J. Acute inflammation induced by",
    "the Escherichia coli lipopolysaccharide considerably increases the systemic",
    "and brain exposure of olanzapine after oral administration in mice.",
    "Int J Neuropsychopharmacol. 2025;28(6):pyaf036.",
    "doi:10.1093/ijnp/pyaf036"
  )
  vignette <- "Hubenak_2025_olanzapine_mouse"
  dosing <- c("depot", "depot_ndmolz", "central", "central_ndmolz")
  units <- list(time = "h", dosing = "mg/kg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(
      analyte = "olanzapine",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    depot_ndmolz = list(
      analyte = "olanzapine (first-pass fraction delivered as N-desmethylolanzapine)",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "olanzapine",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "olanzapine",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    central_ndmolz = list(
      analyte = "N-desmethylolanzapine",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1_ndmolz = list(
      analyte = "N-desmethylolanzapine",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (C57BL/6N, male)",
    n_subjects = 38L,
    n_studies = 1L,
    age_range = "16 weeks",
    weight_median = "25 g",
    sex_female_pct = 0,
    disease_state = "healthy saline-treated control mice (phosphate-buffered saline IP 24 h before PK dosing)",
    dose_range = "4 mg/kg PO olanzapine (n = 18), 0.5 mg/kg IV olanzapine (n = 10), or 0.5 mg/kg IV DMO (n = 10)",
    regions = "Czech Republic (Charles University, Faculty of Medicine in Hradec Kralove)",
    notes = paste(
      "Methods ('Animals' and 'Drug Administration and Sample Collections').",
      "Sparse destructive/semi-serial sampling: 2 blood samples per mouse after PO",
      "olanzapine (3 mice per time point over 0-24 h) and 3 blood samples per",
      "mouse after IV olanzapine or IV DMO (0-6 h). Baseline biochemistry in",
      "Table S4; plasma unbound fractions 41.6% (olanzapine) and 13.0% (DMO)."
    )
  )

  ini({
    # Olanzapine two-compartment disposition (Table S2, Olanzapine p.o., i.v.
    # column; estimated in Step 1 and held fixed in the Step 3 joint fit).
    lcl <- fixed(log(2.84)); label("Olanzapine total plasma clearance (L/h/kg)") # Table S2 CL = 2.84 L/h/kg (RSE 8.7%)
    lq  <- fixed(log(9.0));  label("Olanzapine intercompartmental clearance (L/h/kg)") # Table S2 Q = 9.0 L/h/kg (RSE 31%)
    lvc <- fixed(log(4.1));  label("Olanzapine central volume of distribution (L/kg)") # Table S2 V1 = 4.1 L/kg (RSE 13%)
    lvp <- fixed(log(3.5));  label("Olanzapine peripheral volume of distribution (L/kg)") # Table S2 V2 = 3.5 L/kg (RSE 18%)

    # N-desmethylolanzapine (DMO) two-compartment disposition (Table S2, DMO
    # i.v. column; estimated in Step 2 and held fixed in the Step 3 joint fit).
    lcl_ndmolz <- fixed(log(0.62)); label("N-desmethylolanzapine plasma clearance (L/h/kg)") # Table S2 DMO i.v. CL = 0.62 L/h/kg (RSE 19%)
    lq_ndmolz  <- fixed(log(2.51)); label("N-desmethylolanzapine intercompartmental clearance (L/h/kg)") # Table S2 DMO i.v. Q = 2.51 L/h/kg (RSE 30%)
    lvc_ndmolz <- fixed(log(1.6));  label("N-desmethylolanzapine central volume of distribution (L/kg)") # Table S2 DMO i.v. V1 = 1.6 L/kg (RSE 14%)
    lvp_ndmolz <- fixed(log(1.49)); label("N-desmethylolanzapine peripheral volume of distribution (L/kg)") # Table S2 DMO i.v. V2 = 1.49 L/kg (RSE 14%)

    # Joint parent-metabolite oral absorption, first-pass split, and systemic
    # conversion parameters (Table S3, Controls column).
    lfdepot    <- log(0.11);    label("Total oral bioavailable fraction as olanzapine plus N-desmethylolanzapine (fraction)") # Table S3 Controls Fp.o.(olanzapine+DMO) = 0.11 (RSE 8.0%)
    logitfrel  <- qlogis(0.73); label("Fraction of absorbed oral dose entering as unchanged olanzapine (fraction)") # Table S3 Controls Fd = 0.73 (RSE 2.0%); 1 - Fd = 0.27 absorbed as DMO
    lka        <- log(4.6);     label("Olanzapine first-order oral absorption rate constant (1/h)") # Table S3 Controls ka = 4.6 1/h (RSE 51%)
    lka_ndmolz <- log(2.0);     label("Presystemic N-desmethylolanzapine absorption rate constant (1/h)") # Table S3 Controls kaDMO = 2.0 1/h (RSE 38%)
    lkmet      <- log(0.068);   label("Systemic olanzapine-to-N-desmethylolanzapine conversion rate constant (1/h)") # Table S3 Controls kpm = 0.068 1/h (RSE 9.3%)

    # Inter-individual variability (Tables S2 and S3). Log-normal parameters
    # converted from reported %CV via omega^2 = log(CV^2 + 1); logit-normal
    # Fd uses logit-scale SD from Table S3 'omegaFd' = 6.3%.
    etalcl        ~ fixed(log(0.24^2 + 1)) # Table S2 'omegaCL' = 24% (RSE 37%); log(CV^2 + 1)
    etalq         ~ fixed(log(0.73^2 + 1)) # Table S2 'omegaQ' = 73% (RSE 49%); log(CV^2 + 1)
    etalvc        ~ fixed(log(0.45^2 + 1)) # Table S2 'omegaV1' = 45% (RSE 32%); log(CV^2 + 1)
    etalvp        ~ fixed(log(0.83^2 + 1)) # Table S2 'omegaV2' = 83% (RSE 20%); log(CV^2 + 1)
    etalcl_ndmolz ~ fixed(log(0.54^2 + 1)) # Table S2 DMO 'omegaCL' = 54% (RSE 34%); log(CV^2 + 1)
    etalq_ndmolz  ~ fixed(log(0.17^2 + 1)) # Table S2 DMO 'omegaQ' = 17% (RSE 90%); log(CV^2 + 1)
    etalvc_ndmolz ~ fixed(log(0.37^2 + 1)) # Table S2 DMO 'omegaV1' = 37% (RSE 18%); log(CV^2 + 1)
    etalvp_ndmolz ~ fixed(log(0.13^2 + 1)) # Table S2 DMO 'omegaV2' = 13% (RSE 122%); log(CV^2 + 1)
    etalfdepot    ~ log(0.14^2 + 1)        # Table S3 Controls 'omegaFp.o.' = 14% (RSE 79%); log(CV^2 + 1)
    etalogitfrel  ~ 0.063^2                # Table S3 Controls 'omegaFd' = 6.3% (RSE 63%), logit-scale SD
    etalka        ~ log(0.51^2 + 1)        # Table S3 Controls 'omegaka' = 51% (RSE 65%); log(CV^2 + 1)
    etalka_ndmolz ~ log(0.52^2 + 1)        # Table S3 Controls 'omegakaDMO' = 52% (RSE 73%); log(CV^2 + 1)
    etalkmet      ~ log(0.14^2 + 1)        # Table S3 Controls 'omegakpm' = 14% (RSE 82%); log(CV^2 + 1)

    # Residual variability (Table S3, Controls column)
    propSd        <- 0.071; label("Proportional residual error for plasma olanzapine (fraction)") # Table S3 Controls proportional error olanzapine = 0.071 (RSE 36%)
    propSd_ndmolz <- 0.17;  label("Proportional residual error for plasma N-desmethylolanzapine (fraction)") # Table S3 Controls proportional error DMO = 0.17 (RSE 22%)
  })

  model({
    # 1. Individual parameters
    cl <- exp(lcl + etalcl)
    q  <- exp(lq + etalq)
    vc <- exp(lvc + etalvc)
    vp <- exp(lvp + etalvp)

    cl_ndmolz <- exp(lcl_ndmolz + etalcl_ndmolz)
    q_ndmolz  <- exp(lq_ndmolz + etalq_ndmolz)
    vc_ndmolz <- exp(lvc_ndmolz + etalvc_ndmolz)
    vp_ndmolz <- exp(lvp_ndmolz + etalvp_ndmolz)

    fdepot        <- exp(lfdepot + etalfdepot)
    logitfrel_ind <- logitfrel + etalogitfrel
    frel          <- expit(logitfrel_ind)
    ka            <- exp(lka + etalka)
    ka_ndmolz     <- exp(lka_ndmolz + etalka_ndmolz)
    kmet          <- exp(lkmet + etalkmet)

    # 2. Micro-constants (kel = CL/V1 is total parent elimination, including
    # the partial metabolic pathway kmet -> DMO, Figure 1)
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    kel_ndmolz <- cl_ndmolz / vc_ndmolz
    k12_ndmolz <- q_ndmolz / vc_ndmolz
    k21_ndmolz <- q_ndmolz / vp_ndmolz

    # Molar-mass conversion from olanzapine (312.43 g/mol) to
    # N-desmethylolanzapine (298.41 g/mol); Supplement 'Pharmacokinetic
    # modelling of olanzapine and DMO' models DMO in olanzapine equivalents.
    mw_ratio <- 298.41 / 312.43

    # 3. ODE system (Figure 1)
    d/dt(depot) <- -ka * depot
    d/dt(depot_ndmolz) <- -ka_ndmolz * depot_ndmolz
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(central_ndmolz) <- ka_ndmolz * depot_ndmolz + kmet * mw_ratio * central -
      kel_ndmolz * central_ndmolz - k12_ndmolz * central_ndmolz + k21_ndmolz * peripheral1_ndmolz
    d/dt(peripheral1_ndmolz) <- k12_ndmolz * central_ndmolz - k21_ndmolz * peripheral1_ndmolz

    # 4. Bioavailability split of the oral olanzapine dose (Figure 1)
    f(depot) <- fdepot * frel
    f(depot_ndmolz) <- fdepot * (1 - frel) * mw_ratio

    # 5. Observations and residual error: (mg/kg) / (L/kg) * 1000 = ng/mL
    Cc <- central / vc * 1000
    Cc_ndmolz <- central_ndmolz / vc_ndmolz * 1000

    Cc ~ prop(propSd)
    Cc_ndmolz ~ prop(propSd_ndmolz)
  })
}
