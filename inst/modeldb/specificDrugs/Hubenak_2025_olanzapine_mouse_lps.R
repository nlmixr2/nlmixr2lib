Hubenak_2025_olanzapine_mouse_lps <- function() {
  description <- paste(
    "Preclinical (mouse, male C57BL/6N, LPS-induced acute endotoxemia). Joint",
    "parent-metabolite population PK model of olanzapine and its CYP1A2-formed",
    "metabolite N-desmethylolanzapine (DMO) after single oral (4 mg/kg) or",
    "intravenous (0.5 mg/kg) olanzapine or intravenous DMO (0.5 mg/kg) given",
    "24 h after intraperitoneal E. coli lipopolysaccharide (LPS) challenge",
    "(Hubenak 2025). Both analytes follow linear two-compartment disposition",
    "with weight-normalised parameters (L/h/kg and L/kg) held fixed at the",
    "LPS-adjusted Table S2 values (CL -35%, DMO CL -79%, DMO V1 -70%, DMO V2",
    "-43% relative to controls). Presystemic first-pass DMO formation is",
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
    weight_median = "25 g (12.8% mean body-weight loss at 24 h post-LPS)",
    sex_female_pct = 0,
    disease_state = "acute endotoxemia induced by IP E. coli O55:B05 LPS (4 mg/kg per Methods; 5 mg/kg printed in Abstract) 24 h before PK dosing",
    dose_range = "4 mg/kg PO olanzapine (n = 18), 0.5 mg/kg IV olanzapine (n = 10), or 0.5 mg/kg IV DMO (n = 10)",
    regions = "Czech Republic (Charles University, Faculty of Medicine in Hradec Kralove)",
    notes = paste(
      "Methods ('Animals' and 'Drug Administration and Sample Collections').",
      "Two LPS mice injected with olanzapine died after the first blood draw and",
      "were replaced. Sparse destructive/semi-serial sampling: 2 blood samples",
      "per mouse after PO olanzapine (0-24 h) and 3 blood samples per mouse after",
      "IV olanzapine or IV DMO (0-6 h). Baseline biochemistry in Table S4 (median",
      "IL-6 98 pg/mL vs 10.7 pg/mL in controls); plasma unbound fractions 40.1%",
      "(olanzapine) and 8.3% (DMO)."
    )
  )

  ini({
    # Olanzapine two-compartment disposition in LPS mice (Table S2, Olanzapine
    # p.o., i.v. column with significant LPS covariate effect betaCL_LPS = -0.43;
    # held fixed in the Step 3 joint fit).
    lcl <- fixed(log(2.84) - 0.43); label("Olanzapine total plasma clearance in LPS mice (L/h/kg)") # Table S2 CL = 2.84 L/h/kg (RSE 8.7%), betaCL_LPS = -0.43 (RSE 42%); 1.85 L/h/kg
    lq  <- fixed(log(9.0));         label("Olanzapine intercompartmental clearance (L/h/kg)") # Table S2 Q = 9.0 L/h/kg (RSE 31%)
    lvc <- fixed(log(4.1));         label("Olanzapine central volume of distribution (L/kg)") # Table S2 V1 = 4.1 L/kg (RSE 13%), betaV1_LPS ns
    lvp <- fixed(log(3.5));         label("Olanzapine peripheral volume of distribution (L/kg)") # Table S2 V2 = 3.5 L/kg (RSE 18%), betaV2_LPS ns

    # N-desmethylolanzapine (DMO) two-compartment disposition in LPS mice
    # (Table S2, DMO i.v. column with significant LPS covariate effects on CL,
    # V1, and V2; held fixed in the Step 3 joint fit).
    lcl_ndmolz <- fixed(log(0.62) - 1.54); label("N-desmethylolanzapine plasma clearance in LPS mice (L/h/kg)") # Table S2 DMO CL = 0.62 L/h/kg (RSE 19%), betaCL_LPS = -1.54 (RSE 21%); 0.133 L/h/kg
    lq_ndmolz  <- fixed(log(2.51));        label("N-desmethylolanzapine intercompartmental clearance (L/h/kg)") # Table S2 DMO Q = 2.51 L/h/kg (RSE 30%)
    lvc_ndmolz <- fixed(log(1.6) - 1.2);   label("N-desmethylolanzapine central volume of distribution in LPS mice (L/kg)") # Table S2 DMO V1 = 1.6 L/kg (RSE 14%), betaV1_LPS = -1.2 (RSE 15%); 0.482 L/kg
    lvp_ndmolz <- fixed(log(1.49) - 0.56); label("N-desmethylolanzapine peripheral volume of distribution in LPS mice (L/kg)") # Table S2 DMO V2 = 1.49 L/kg (RSE 14%), betaV2_LPS = -0.56 (RSE 38%); 0.851 L/kg

    # Joint parent-metabolite oral absorption, first-pass split, and systemic
    # conversion parameters (Table S3, LPS column).
    lfdepot    <- log(0.25);    label("Total oral bioavailable fraction as olanzapine plus N-desmethylolanzapine (fraction)") # Table S3 LPS Fp.o.(olanzapine+DMO) = 0.25 (RSE 13%)
    logitfrel  <- qlogis(0.84); label("Fraction of absorbed oral dose entering as unchanged olanzapine (fraction)") # Table S3 LPS Fd = 0.84 (RSE 3.9%); 1 - Fd = 0.16 absorbed as DMO
    lka        <- log(2.4);     label("Olanzapine first-order oral absorption rate constant (1/h)") # Table S3 LPS ka = 2.4 1/h (RSE 52%)
    lka_ndmolz <- log(1.7);     label("Presystemic N-desmethylolanzapine absorption rate constant (1/h)") # Table S3 LPS kaDMO = 1.7 1/h (RSE 37%)
    lkmet      <- log(0.033);   label("Systemic olanzapine-to-N-desmethylolanzapine conversion rate constant (1/h)") # Table S3 LPS kpm = 0.033 1/h (RSE 7.6%)

    # Inter-individual variability (Tables S2 and S3). Log-normal parameters
    # converted from reported %CV via omega^2 = log(CV^2 + 1); logit-normal
    # Fd uses logit-scale SD from Table S3 'omegaFd' = 8.2%.
    etalcl        ~ fixed(log(0.24^2 + 1)) # Table S2 'omegaCL' = 24% (RSE 37%); log(CV^2 + 1)
    etalq         ~ fixed(log(0.73^2 + 1)) # Table S2 'omegaQ' = 73% (RSE 49%); log(CV^2 + 1)
    etalvc        ~ fixed(log(0.45^2 + 1)) # Table S2 'omegaV1' = 45% (RSE 32%); log(CV^2 + 1)
    etalvp        ~ fixed(log(0.83^2 + 1)) # Table S2 'omegaV2' = 83% (RSE 20%); log(CV^2 + 1)
    etalcl_ndmolz ~ fixed(log(0.54^2 + 1)) # Table S2 DMO 'omegaCL' = 54% (RSE 34%); log(CV^2 + 1)
    etalq_ndmolz  ~ fixed(log(0.17^2 + 1)) # Table S2 DMO 'omegaQ' = 17% (RSE 90%); log(CV^2 + 1)
    etalvc_ndmolz ~ fixed(log(0.37^2 + 1)) # Table S2 DMO 'omegaV1' = 37% (RSE 18%); log(CV^2 + 1)
    etalvp_ndmolz ~ fixed(log(0.13^2 + 1)) # Table S2 DMO 'omegaV2' = 13% (RSE 122%); log(CV^2 + 1)
    etalfdepot    ~ log(0.24^2 + 1)        # Table S3 LPS 'omegaFp.o.' = 24% (RSE 52%); log(CV^2 + 1)
    etalogitfrel  ~ 0.082^2                # Table S3 LPS 'omegaFd' = 8.2% (RSE 78%), logit-scale SD
    etalka        ~ log(2.30^2 + 1)        # Table S3 LPS 'omegaka' = 230% (RSE 32%); log(CV^2 + 1)
    etalka_ndmolz ~ log(0.45^2 + 1)        # Table S3 LPS 'omegakaDMO' = 45% (RSE 32%); log(CV^2 + 1)
    etalkmet      ~ log(0.29^2 + 1)        # Table S3 LPS 'omegakpm' = 29% (RSE 34%); log(CV^2 + 1)

    # Residual variability (Table S3, LPS column)
    propSd        <- 0.26; label("Proportional residual error for plasma olanzapine (fraction)") # Table S3 LPS proportional error olanzapine = 0.26 (RSE 17%)
    propSd_ndmolz <- 0.15; label("Proportional residual error for plasma N-desmethylolanzapine (fraction)") # Table S3 LPS proportional error DMO = 0.15 (RSE 21%)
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
