Bustion_2025_bedaquiline_rabbit <- function() {
  description <- paste(
    "Preclinical (rabbit). Plasma-to-caseous-lesion PK model for bedaquiline (BDQ)",
    "and its N-desmethyl metabolite M2 in New Zealand white rabbits with cavitary",
    "tuberculosis. Oral two-compartment parent disposition with one transit",
    "absorption compartment and linear elimination that forms a one-compartment M2",
    "metabolite; each compound additionally distributes into a necrotic caseous-lesion",
    "effect compartment (caseum) driven by its plasma concentration. The extent of",
    "partitioning into caseum declines with distance from the vascularized caseum edge",
    "as an inverse power law PC = exp(MAXPC) / (DIST + 10)^HILL, so the model resolves",
    "drug concentration as a function of depth into the necrotic core. The caseum",
    "states hold concentrations (mg/L), not amounts.",
    sep = " "
  )
  reference <- paste(
    "Bustion AE, Ernest JP, Kaya F, Silva C, Sarathy J, Blanc L, Imperial M,",
    "Gengenbacher M, Xie M, Zimmerman M, Robertson GT, Weiner D, Via LE, Barry CE,",
    "Savic RM, Dartois V. The Kinetics of Bedaquiline Diffusion in Tuberculous",
    "Cavities Open a Window for the Emergence of Resistance.",
    "J Infect Dis. 2025;232(3):e431-e441. doi:10.1093/infdis/jiaf303.",
    sep = " "
  )
  vignette <- "Bustion_2025_diarylquinolines_rabbit"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. analyte/specimen proposed by a local model from the
  # model description; units derived from the units block. verified = FALSE
  # means NOT checked against the source paper.
  compartmentData <- list(
    depot = list(analyte = "bedaquiline (BDQ)", units = "mg", specimen = "administration site", verified = FALSE),
    transit1 = list(analyte = "bedaquiline (BDQ)", units = "mg", specimen = "administration site", verified = FALSE),
    central = list(analyte = "bedaquiline (BDQ)", units = "mg", specimen = "plasma", verified = FALSE),
    peripheral1 = list(analyte = "bedaquiline (BDQ)", units = "mg", specimen = "plasma", verified = FALSE),
    central_m2 = list(analyte = "N-desmethyl metabolite M2", units = "mg", specimen = "plasma", verified = FALSE),
    caseum = list(analyte = "bedaquiline (BDQ)", units = "mg/L", specimen = "tissue", verified = FALSE),
    caseum_m2 = list(analyte = "N-desmethyl metabolite M2", units = "mg/L", specimen = "tissue", verified = FALSE)
  )

  covariateData <- list(
    CASEUM_DIST = list(
      description = "Distance in micrometers from the outer edge of the tuberculous caseum (the interface with the vascularized cellular rim) into the necrotic core.",
      units = "um",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Spatial covariate on the parent and metabolite caseum partition",
        "coefficients via the inverse-power law PC = exp(MAXPC) / (CASEUM_DIST + 10)^HILL",
        "(Bustion 2025 equation 2; the fixed 10-um offset avoids a singularity at",
        "the edge). Laser-capture microdissection sampled concentric caseum annuli",
        "equidistant from the cellular rim; the average distance from the outer",
        "border was computed from an Exact Euclidean Distance Transform of the caseum",
        "mask (Bustion 2025 Figure 1A, Supplementary Figure 8). Captured BDQ/M2",
        "caseum samples had a median distance of 440 um (range 0-1796 um)",
        "(Supporting Information, 'Plasma and tissue samples for model building').",
        "Each simulated depth is an independent value of CASEUM_DIST; the model is",
        "not a connected ring chain."
      ),
      source_name = "DIST"
    )
  )

  population <- list(
    species = "rabbit (New Zealand white)",
    n_subjects = 55L,
    disease_state = paste(
      "Active cavitary pulmonary tuberculosis. New Zealand white rabbits were",
      "infected via the aerosol route with Mycobacterium tuberculosis and disease",
      "was allowed to progress for 12-40 weeks until large caseous lesions and",
      "cavities were present. Uninfected (naive) rabbits contributed dose-finding",
      "plasma PK data.",
      sep = " "
    ),
    dose_range = paste(
      "Oral bedaquiline, 1-28 doses: 400 mg flat dose, or 20 mg/kg; for animals",
      "receiving >= 13 doses the daily dose was reduced to 1/10 of the target to",
      "prevent excessive lesion healing (accounted for in the modelling).",
      "Dose-finding studies in naive rabbits used 20, 80 and 160 mg/kg",
      "(Bustion 2025 Supplementary Table 1).",
      sep = " "
    ),
    notes = paste(
      "Plasma model: 55 rabbits contributed 464 BDQ/M2 plasma measurements; a subset",
      "of 9 rabbits contributed 140 caseous-lesion data points, of which 29 (21%)",
      "were below the limit of quantitation and modelled with the Beal M1 method.",
      "Fit in NONMEM 7.5.0 / PsN 5.3.0. Plasma parameters were fixed before the",
      "site-of-action (caseum) model was estimated (Bustion 2025 Methods,",
      "Supporting Information)."
    )
  )

  paper_specific_parameters <- c("lmaxpc", "lmaxpc_m2")

  ini({
    # Rabbit plasma PK (Bustion 2025 Table 1, BDQ column; footnote a: two
    # compartments, linear elimination, 1 transit compartment, metabolite (M2)
    # compartment). Apparent (over-F) disposition parameters. Parent clearance
    # CL/F is the metabolite-formation clearance (Figure 2A: the only elimination
    # route out of central forms M2); the apparent metabolite volume and
    # clearance absorb the fraction metabolised.
    lktr   <- log(0.41)  ; label("Transit absorption rate constant KTR (1/h)")                       # Table 1 BDQ 'KTR = 0.41 1/h' (RSE 18%)
    lcl    <- log(11.2)  ; label("Apparent bedaquiline clearance (metabolite formation) CL/F (L/h)") # Table 1 BDQ 'CL/F = 11.2 L/h' (RSE 9.8%)
    lvc    <- log(260)   ; label("Apparent bedaquiline central volume VC/F (L)")                      # Table 1 BDQ 'VC/F = 260 L' (RSE 21%)
    lq     <- log(26.0)  ; label("Apparent bedaquiline inter-compartmental clearance Q/F (L/h)")      # Table 1 BDQ 'Q/F = 26.0 L/h' (RSE 62%)
    lvp    <- log(302)   ; label("Apparent bedaquiline peripheral volume VP/F (L)")                   # Table 1 BDQ 'VP/F = 302 L' (RSE 34%)
    lcl_m2 <- log(27.2)  ; label("Apparent M2 metabolite clearance CL_M2/F (L/h)")                    # Table 1 BDQ metabolite 'CL/F = 27.2 L/h' (RSE 11%)
    lvc_m2 <- fixed(log(260)) ; label("Apparent M2 metabolite central volume VC_M2/F (L)")            # Table 1 BDQ metabolite 'VC/F = Fixed to VC' (= 260 L)

    # Caseous-lesion (site-of-action) model (Bustion 2025 Table 2, BDQ column;
    # equations 1-2). Each compound equilibrates with plasma into a caseum
    # effect compartment at rate Klesion, with a distance-dependent partition
    # coefficient PC = exp(MAXPC) / (CASEUM_DIST + 10)^HILL. MAXPC is already on
    # the log scale (model() applies exp()).
    lke0      <- log(0.00120) ; label("Parent caseum equilibration rate constant Klesion (1/h)")        # Table 2 BDQ parent 'Klesion = 0.00120 1/h' (RSE 192%)
    lmaxpc    <- 8.40         ; label("Parent caseum log-scale maximum partition coefficient MAXPC (unitless)") # Table 2 BDQ parent 'MAXPC = 8.40' (RSE 26%)
    hill      <- 1.13         ; label("Parent caseum partition-distance HILL exponent (unitless)")       # Table 2 BDQ parent 'HILL = 1.13' (RSE 12%)
    lke0_m2   <- log(0.00275) ; label("M2 caseum equilibration rate constant Klesion_M2 (1/h)")          # Table 2 BDQ metabolite 'Klesion = 0.00275 1/h' (RSE 85%)
    lmaxpc_m2 <- 9.59         ; label("M2 caseum log-scale maximum partition coefficient MAXPC_M2 (unitless)") # Table 2 BDQ metabolite 'MAXPC = 9.59' (RSE 11%)
    hill_m2   <- 1.14         ; label("M2 caseum partition-distance HILL exponent (unitless)")           # Table 2 BDQ metabolite 'HILL = 1.14' (RSE 9.6%)

    # Bioavailability. Apparent (over-F) parameters imply a typical F = 1;
    # lfdepot is fixed at log(1) so that IIV on F can be carried.
    lfdepot <- fixed(log(1)) ; label("Apparent oral bioavailability F (fraction)") # Table 1 apparent parameters: typical F fixed to 1

    # Inter-individual variability (Bustion 2025 Table 1, BDQ 'IIV, % CV' rows).
    # Reported on F and VP only; converted to log-scale variance via
    # omega^2 = log(1 + CV^2). No IIV was reported on the caseum parameters.
    etalfdepot ~ log(1 + 0.318^2) # Table 1 BDQ 'IIV F = 31.8% CV' (RSE 25%); IIV on bioavailability (typical F = 1)
    etalvp     ~ log(1 + 0.572^2) # Table 1 BDQ 'IIV VP/F = 57.2% CV' (RSE 16%)

    # Residual error. Plasma: proportional (Table 1). Caseum: proportional +
    # additive (Table 2). Proportional %CV entered as an SD fraction; additive
    # in mg/L.
    propSd           <- 0.276  ; label("Bedaquiline plasma residual; proportional SD (fraction)")   # Table 1 BDQ 'Prop error Parent = 27.6% CV' (RSE 7.8%)
    propSd_m2        <- 0.0388 ; label("M2 plasma residual; proportional SD (fraction)")             # Table 1 BDQ 'Prop error Metabolite = 3.88% CV' (RSE 16%)
    propSd_caseum    <- 0.0216 ; label("Bedaquiline caseum residual; proportional SD (fraction)")    # Table 2 BDQ parent 'Prop error = 2.16% CV' (RSE 31%)
    addSd_caseum     <- 1.34   ; label("Bedaquiline caseum residual; additive SD (mg/L)")            # Table 2 BDQ parent 'Add error = 1.34 mg/L' (RSE 13%)
    propSd_caseum_m2 <- 0.0494 ; label("M2 caseum residual; proportional SD (fraction)")             # Table 2 BDQ metabolite 'Prop error = 4.94% CV' (RSE 28%)
    addSd_caseum_m2  <- 1.09   ; label("M2 caseum residual; additive SD (mg/L)")                     # Table 2 BDQ metabolite 'Add error = 1.09 mg/L' (RSE 16%)
  })

  model({
    # 1. Individual PK parameters (IIV on F and VP; log-normal).
    ktr   <- exp(lktr)
    cl    <- exp(lcl)
    vc    <- exp(lvc)
    q     <- exp(lq)
    vp    <- exp(lvp + etalvp)
    cl_m2 <- exp(lcl_m2)
    vc_m2 <- exp(lvc_m2)

    # 2. Caseum partition coefficients as an inverse power law of distance from
    #    the caseum edge (Bustion 2025 equation 2). The 10-um offset is a fixed
    #    structural constant that avoids a singularity at CASEUM_DIST = 0.
    ke0    <- exp(lke0)
    ke0_m2 <- exp(lke0_m2)
    pc     <- exp(lmaxpc)    / (CASEUM_DIST + 10)^hill
    pc_m2  <- exp(lmaxpc_m2) / (CASEUM_DIST + 10)^hill_m2

    # 3. Plasma concentrations (mg/L) that drive the caseum effect compartments;
    #    caseum states already hold concentrations.
    Cc    <- central    / vc
    Cc_m2 <- central_m2 / vc_m2

    # 4. ODE system. One transit absorption compartment at rate KTR (a single
    #    transit compartment is a first-order input); two-compartment parent
    #    disposition whose linear clearance forms the one-compartment M2
    #    metabolite (Figure 2A). The caseum effect compartments equilibrate with
    #    the respective plasma concentration (equation 1).
    d/dt(depot)      <- -ktr * depot
    d/dt(transit1)   <-  ktr * depot - ktr * transit1
    d/dt(central)    <-  ktr * transit1 -
                          cl * central / vc -
                          q  * central / vc + q * peripheral1 / vp
    d/dt(peripheral1) <- q  * central / vc - q * peripheral1 / vp
    d/dt(central_m2) <-  cl    * central    / vc -
                          cl_m2 * central_m2 / vc_m2
    d/dt(caseum)     <-  ke0    * (pc    * Cc    - caseum)
    d/dt(caseum_m2)  <-  ke0_m2 * (pc_m2 * Cc_m2 - caseum_m2)

    # 5. Bioavailability. Apparent parameters imply typical F = 1; IIV on F is
    #    applied as a multiplicative bioavailability on the dose.
    f(depot) <- exp(lfdepot + etalfdepot)

    Cc        ~ prop(propSd)
    Cc_m2     ~ prop(propSd_m2)
    caseum    ~ prop(propSd_caseum)    + add(addSd_caseum)
    caseum_m2 ~ prop(propSd_caseum_m2) + add(addSd_caseum_m2)
  })
}
