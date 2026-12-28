Kovanda_2019_isavuconazole_rabbit <- function() {
  description <- paste(
    "Preclinical (rabbit, New Zealand White, Cryptococcus neoformans H99",
    "meningoencephalitis). Four-compartment population PK model for oral",
    "isavuconazole (given as the prodrug isavuconazonium sulfate) in plasma and",
    "CSF (Kovanda 2019): an absorption compartment feeding a central compartment",
    "that exchanges with a CSF compartment and with a peripheral compartment",
    "through asymmetric first-order transfer rate constants, with first-order",
    "elimination from central. Non-parametric (Pmetrics NPAG) population",
    "estimates. PK layer only: the linked CSF fungal-burden (CFU) PD model of",
    "the same paper is not packaged because its printed mean parameters do not",
    "reproduce the paper's observed CSF burden (see the vignette).",
    sep = " "
  )
  reference <- paste(
    "Kovanda LL, Giamberardino C, McEntee L, Toffaletti DL, Franke KS,",
    "Bartuska A, Smilnak G, de Castro GC, Ripple K, Hope WW, Perfect JR.",
    "Pharmacodynamics of isavuconazole in a rabbit model of cryptococcal",
    "meningoencephalitis. Antimicrob Agents Chemother. 2019;63(9):e00546-19.",
    "doi:10.1128/aac.00546-19.",
    sep = " "
  )
  vignette <- "Kovanda_2019_isavuconazole_rabbit"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(analyte = "isavuconazole", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "isavuconazole", units = "mg", specimen = "plasma", verified = TRUE),
    csf = list(analyte = "isavuconazole", units = "mg", specimen = "CSF", verified = TRUE),
    peripheral1 = list(analyte = "isavuconazole", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "rabbit (New Zealand White, male)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    weight_range = "2-3 kg",
    sex_female_pct = 0,
    disease_state = paste(
      "Experimental cryptococcal meningoencephalitis: 1e6 cells of",
      "Cryptococcus neoformans H99 inoculated intracisternally 48 h before",
      "the first dose, in rabbits immunosuppressed with hydrocortisone acetate",
      "5 mg/kg IM daily from day -1 to day 13 post-infection.",
      sep = " "
    ),
    dose_range = paste(
      "Isavuconazonium sulfate 83.8 or 111.8 mg/kg by oral gavage once daily",
      "for 12 days, delivering 45 or 60 mg/kg of isavuconazole.",
      sep = " "
    ),
    regions = "United States (Duke University Medical Center)",
    notes = paste(
      "The number of rabbits in the PK/PD fit is not stated; Figure 1a shows",
      "end-of-study brain cultures from roughly nine (83.8 mg/kg) and five",
      "(111.8 mg/kg) treated rabbits, and not all animals survived to day 14.",
      "Serial plasma PK was sampled on day 8 post-infection through an ear-artery",
      "catheter; CSF was sampled by cisternal tap at 48, 144 and 240 h",
      "post-inoculation. Fitted jointly with the CSF CFU data by the",
      "non-parametric adaptive grid algorithm of Pmetrics 1.5.2.",
      sep = " "
    )
  )

  ini({
    # Structural parameters -- Kovanda 2019 Table 2, 'Mean' column. The source
    # is a non-parametric (NPAG) fit that reports the mean and SD of the
    # support-point distribution per parameter. Volumes and clearance are
    # APPARENT (CL/F, Vc/F, Vb/F) because isavuconazole was given orally and no
    # bioavailability was estimated. Doses are entered in mg of isavuconazole
    # (not prodrug): the paper gives the isavuconazole equivalents (45 and
    # 60 mg/kg), and the plasma AUC0-24 this produces matches Table 3 (see the
    # vignette).
    lka            <- log(3.196);   label("Absorption rate constant Ka, depot to central (1/h)")                    # Kovanda 2019 Table 2: Ka mean 3.196 /h (SD 4.62)
    lcl            <- log(2.639);   label("Apparent clearance CL/F from central (L/h)")                             # Kovanda 2019 Table 2: CL/F mean 2.639 L/h (SD 2.26)
    lvc            <- log(12.255);  label("Apparent central volume Vc/F (L)")                                       # Kovanda 2019 Table 2: Vc/F mean 12.255 L (SD 5.79)
    lv_csf          <- log(165.876); label("Apparent CSF compartment volume, paper's Vb/F (L)")                      # Kovanda 2019 Table 2: Vb/F mean 165.876 L (SD 51.75)
    lk12           <- log(17.942);  label("Transfer rate constant central to peripheral1, paper's Kcp (1/h)")       # Kovanda 2019 Table 2: Kcp mean 17.942 /h (SD 9.82)
    lk21           <- log(20.135);  label("Transfer rate constant peripheral1 to central, paper's Kpc (1/h)")       # Kovanda 2019 Table 2: Kpc mean 20.135 /h (SD 9.83)
    lk_central_csf <- log(13.959);  label("Transfer rate constant central to CSF, paper's Kcm (1/h)")               # Kovanda 2019 Table 2: Kcm mean 13.959 /h (SD 13.52)
    lk_csf_central <- log(16.593);  label("Transfer rate constant CSF to central, paper's Kmc (1/h)")               # Kovanda 2019 Table 2: Kmc mean 16.593 /h (SD 9.00)

    # IIV. A non-parametric fit publishes a support-point distribution, not an
    # OMEGA matrix; Table 2 gives only a per-parameter SD. Each support-point
    # distribution is approximated here by a log-normal with the same mean and
    # SD, omega^2 = log(1 + (SD/mean)^2), with a DIAGONAL matrix because no
    # covariances are reported (the same approximation the Hope group used for
    # its flucytosine CSF model, Stott_2023_flucytosine).
    etalka            ~ 1.12805   # Kovanda 2019 Table 2: Ka   SD/mean = 4.62/3.196    (CV 144.6%) -> log(1 + 1.4456^2)
    etalcl            ~ 0.55008   # Kovanda 2019 Table 2: CL/F SD/mean = 2.26/2.639    (CV 85.6%)  -> log(1 + 0.8564^2)
    etalvc            ~ 0.20149   # Kovanda 2019 Table 2: Vc/F SD/mean = 5.79/12.255   (CV 47.2%)  -> log(1 + 0.4725^2)
    etalv_csf          ~ 0.09288   # Kovanda 2019 Table 2: Vb/F SD/mean = 51.75/165.876 (CV 31.2%)  -> log(1 + 0.3120^2)
    etalk12           ~ 0.26202   # Kovanda 2019 Table 2: Kcp  SD/mean = 9.82/17.942   (CV 54.7%)  -> log(1 + 0.5473^2)
    etalk21           ~ 0.21377   # Kovanda 2019 Table 2: Kpc  SD/mean = 9.83/20.135   (CV 48.8%)  -> log(1 + 0.4882^2)
    etalk_central_csf ~ 0.66170   # Kovanda 2019 Table 2: Kcm  SD/mean = 13.52/13.959  (CV 96.9%)  -> log(1 + 0.9686^2)
    etalk_csf_central ~ 0.25789   # Kovanda 2019 Table 2: Kmc  SD/mean = 9.00/16.593   (CV 54.2%)  -> log(1 + 0.5424^2)

    # Residual error. Kovanda 2019 Methods: 'Data were weighted by the inverse
    # of the estimated assay variance', but the Pmetrics assay-error polynomial
    # coefficients (and any gamma/lambda term) are not reported, and there is no
    # supplement. Both forms are carried for both outputs and fixed to zero
    # rather than invented.
    propSd      <- fixed(0); label("Proportional residual SD on plasma Cc; 0 -- not reported in the source (fraction)")    # Kovanda 2019 Methods: assay-variance weighting, coefficients not reported
    addSd       <- fixed(0); label("Additive residual SD on plasma Cc; 0 -- not reported in the source (mg/L)")            # Kovanda 2019 Methods: assay-variance weighting, coefficients not reported
    propSd_Ccsf <- fixed(0); label("Proportional residual SD on CSF Ccsf; 0 -- not reported in the source (fraction)")     # Kovanda 2019 Methods: assay-variance weighting, coefficients not reported
    addSd_Ccsf  <- fixed(0); label("Additive residual SD on CSF Ccsf; 0 -- not reported in the source (mg/L)")             # Kovanda 2019 Methods: assay-variance weighting, coefficients not reported
  })

  model({
    # Individual parameters. No covariate enters any parameter; doses are
    # mg/kg but the volumes and clearance are absolute (per animal).
    ka            <- exp(lka            + etalka)
    cl            <- exp(lcl            + etalcl)
    vc            <- exp(lvc            + etalvc)
    v_csf          <- exp(lv_csf          + etalv_csf)
    k12           <- exp(lk12           + etalk12)
    k21           <- exp(lk21           + etalk21)
    k_central_csf <- exp(lk_central_csf + etalk_central_csf)
    k_csf_central <- exp(lk_csf_central + etalk_csf_central)
    kel           <- cl / vc

    # Kovanda 2019 Equations 1-4. The source numbers its states 1 = absorption,
    # 2 = central, 3 = CSF, 4 = peripheral. Equations 3 and 4 are printed as
    # dX(3)/dt = Kcm*X(2) + Kmc*X(3) and dX(4)/dt = Kcp*X(2) + Kpc*X(4); Equation
    # 2 adds Kmc*X(3) and Kpc*X(4) to central, so mass balance requires those
    # return terms to be SUBTRACTED from compartments 3 and 4 (as printed, both
    # compartments would grow without bound). The minus signs are used here.
    d/dt(depot)       <- -ka * depot                                                                       # Equation 1: dX(1)/dt = -Ka*X(1)
    d/dt(central)     <-  ka * depot - (kel + k12 + k_central_csf) * central +
                          k21 * peripheral1 + k_csf_central * csf                                          # Equation 2: Ka*X(1) - (CL/V)*X(2) - Kcp*X(2) + Kpc*X(4) - Kcm*X(2) + Kmc*X(3)
    d/dt(csf)         <-  k_central_csf * central - k_csf_central * csf                                    # Equation 3, sign corrected: Kcm*X(2) - Kmc*X(3)
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1                                                # Equation 4, sign corrected: Kcp*X(2) - Kpc*X(4)

    # Outputs. The paper prints no output equations. Plasma concentration is
    # X(2)/Vc. CSF concentration is X(3)/Vb: Table 2's 'Vb/F, volume of
    # distribution of the brain compartment' has no other role in Equations 1-5
    # (there is no brain-tissue compartment; brain concentrations were not
    # modelled), and X(3)/Vb reproduces the observed CSF concentrations (Table
    # 1, Figure 2b) and the CSF:plasma ratio, whereas X(3)/Vc would put CSF
    # above 80% of plasma.
    Cc   <- central / vc
    Ccsf <- csf / v_csf

    Cc   ~ add(addSd)      + prop(propSd)
    Ccsf ~ add(addSd_Ccsf) + prop(propSd_Ccsf)
  })
}
