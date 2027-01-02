Bustion_2025_tbaj587_rabbit <- function() {
  description <- paste(
    "Preclinical (rabbit). Plasma-to-caseous-lesion PK model for the next-generation",
    "diarylquinoline TBAJ-587 and its active metabolite M3 in New Zealand white rabbits",
    "with cavitary tuberculosis. Oral two-compartment parent disposition with one",
    "transit absorption compartment and linear elimination that forms a two-compartment",
    "M3 metabolite; each compound additionally distributes into a necrotic caseous-lesion",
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
    depot = list(analyte = "TBAJ-587", units = "mg", specimen = "administration site", verified = FALSE),
    transit1 = list(analyte = "TBAJ-587", units = "mg", specimen = "administration site", verified = FALSE),
    central = list(analyte = "TBAJ-587", units = "mg", specimen = "plasma", verified = FALSE),
    peripheral1 = list(analyte = "TBAJ-587", units = "mg", specimen = "plasma", verified = FALSE),
    central_m3 = list(analyte = "TBAJ-587 metabolite M3", units = "mg", specimen = "plasma", verified = FALSE),
    peripheral1_m3 = list(analyte = "TBAJ-587 metabolite M3", units = "mg", specimen = "plasma", verified = FALSE),
    caseum = list(analyte = "TBAJ-587", units = "mg/L", specimen = "tissue", verified = FALSE),
    caseum_m3 = list(analyte = "TBAJ-587 metabolite M3", units = "mg/L", specimen = "tissue", verified = FALSE)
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
        "mask (Bustion 2025 Figure 1A, Supplementary Figure 8). Captured TBAJ-587/M3",
        "caseum samples had a median distance of 514 um (range 78-3155 um)",
        "(Supporting Information, 'Plasma and tissue samples for model building').",
        "Each simulated depth is an independent value of CASEUM_DIST; the model is",
        "not a connected ring chain."
      ),
      source_name = "DIST"
    )
  )

  population <- list(
    species = "rabbit (New Zealand white)",
    n_subjects = 23L,
    disease_state = paste(
      "Active cavitary pulmonary tuberculosis. New Zealand white rabbits were",
      "infected via the aerosol route with Mycobacterium tuberculosis and disease",
      "was allowed to progress for 12-40 weeks until large caseous lesions and",
      "cavities were present. Uninfected (naive) rabbits contributed dose-finding",
      "plasma PK data.",
      sep = " "
    ),
    dose_range = paste(
      "Oral TBAJ-587, 2-25 doses: 300 mg flat dose, or 30 mg flat dose (for animals",
      "receiving >= 13 doses the daily dose was reduced to 1/10 of the target to",
      "prevent excessive lesion healing). A projected efficacious dose of 125 mg/kg",
      "was identified from dose-finding studies (target AUC 15 ug*h/mL)",
      "(Bustion 2025 Supplementary Table 1, Supplementary Figure 2).",
      sep = " "
    ),
    notes = paste(
      "Plasma model: 23 rabbits contributed 402 TBAJ-587/M3 plasma measurements; a",
      "subset of 10 rabbits contributed 116 caseous-lesion data points, of which 2",
      "(1.7%) were below the limit of quantitation and removed (Beal M1 handling).",
      "Fit in NONMEM 7.5.0 / PsN 5.3.0. Plasma parameters were fixed before the",
      "site-of-action (caseum) model was estimated (Bustion 2025 Methods,",
      "Supporting Information)."
    )
  )

  paper_specific_parameters <- c("lmaxpc", "lmaxpc_m3")

  ini({
    # Rabbit plasma PK (Bustion 2025 Table 1, TBAJ-587 column; footnote b: two
    # compartments, linear elimination, 1 transit compartment, metabolite (M3)
    # central compartment, and metabolite (M3) peripheral compartment). Apparent
    # (over-F) disposition parameters. Parent clearance CL/F is the
    # metabolite-formation clearance (Figure 2A).
    lktr   <- log(0.283) ; label("Transit absorption rate constant KTR (1/h)")                       # Table 1 TBAJ-587 'KTR = 0.283 1/h' (RSE 18%)
    lcl    <- log(7.12)  ; label("Apparent TBAJ-587 clearance (metabolite formation) CL/F (L/h)")    # Table 1 TBAJ-587 'CL/F = 7.12 L/h' (RSE 13%)
    lvc    <- log(89.4)  ; label("Apparent TBAJ-587 central volume VC/F (L)")                         # Table 1 TBAJ-587 'VC/F = 89.4 L' (RSE 12%)
    lq     <- log(13.5)  ; label("Apparent TBAJ-587 inter-compartmental clearance Q/F (L/h)")         # Table 1 TBAJ-587 'Q/F = 13.5 L/h' (RSE 31%)
    lvp    <- log(182)   ; label("Apparent TBAJ-587 peripheral volume VP/F (L)")                      # Table 1 TBAJ-587 'VP/F = 182 L' (RSE 30%)
    lcl_m3 <- log(12.8)  ; label("Apparent M3 metabolite clearance CL_M3/F (L/h)")                    # Table 1 TBAJ-587 metabolite 'CL/F = 12.8 L/h' (RSE 12%)
    lvc_m3 <- log(38.9)  ; label("Apparent M3 metabolite central volume VC_M3/F (L)")                 # Table 1 TBAJ-587 metabolite 'VC/F = 38.9 L' (RSE 54%)
    lq_m3  <- log(41.3)  ; label("Apparent M3 metabolite inter-compartmental clearance Q_M3/F (L/h)") # Table 1 TBAJ-587 metabolite 'Q/F = 41.3 L/h' (RSE 25%)
    lvp_m3 <- log(353)   ; label("Apparent M3 metabolite peripheral volume VP_M3/F (L)")              # Table 1 TBAJ-587 metabolite 'VP/F = 353 L' (RSE 20%)

    # Caseous-lesion (site-of-action) model (Bustion 2025 Table 2, TBAJ-587
    # column; equations 1-2). MAXPC is on the log scale (model() applies exp()).
    lke0      <- log(0.00601) ; label("Parent caseum equilibration rate constant Klesion (1/h)")        # Table 2 TBAJ-587 parent 'Klesion = 0.00601 1/h' (RSE 33%)
    lmaxpc    <- 11.7         ; label("Parent caseum log-scale maximum partition coefficient MAXPC (unitless)") # Table 2 TBAJ-587 parent 'MAXPC = 11.7' (RSE 6.6%)
    hill      <- 1.70         ; label("Parent caseum partition-distance HILL exponent (unitless)")       # Table 2 TBAJ-587 parent 'HILL = 1.70' (RSE 8.7%)
    lke0_m3   <- log(0.0117)  ; label("M3 caseum equilibration rate constant Klesion_M3 (1/h)")          # Table 2 TBAJ-587 metabolite 'Klesion = 0.0117 1/h' (RSE 27%)
    lmaxpc_m3 <- 13.5         ; label("M3 caseum log-scale maximum partition coefficient MAXPC_M3 (unitless)") # Table 2 TBAJ-587 metabolite 'MAXPC = 13.5' (RSE 6.6%)
    hill_m3   <- 1.94         ; label("M3 caseum partition-distance HILL exponent (unitless)")           # Table 2 TBAJ-587 metabolite 'HILL = 1.94' (RSE 8.4%)

    # Bioavailability. Apparent (over-F) parameters imply a typical F = 1;
    # lfdepot is fixed at log(1) so that IIV on F can be carried.
    lfdepot <- fixed(log(1)) ; label("Apparent oral bioavailability F (fraction)") # Table 1 apparent parameters: typical F fixed to 1

    # Inter-individual variability (Bustion 2025 Table 1, TBAJ-587 'IIV, % CV').
    # Reported on F only; converted via omega^2 = log(1 + CV^2). No IIV was
    # reported on the caseum parameters.
    etalfdepot ~ log(1 + 0.637^2) # Table 1 TBAJ-587 'IIV F = 63.7% CV' (RSE 22%); IIV on bioavailability (typical F = 1)

    # Residual error. Plasma: proportional (Table 1). Caseum: proportional +
    # additive (Table 2).
    propSd           <- 0.473  ; label("TBAJ-587 plasma residual; proportional SD (fraction)") # Table 1 TBAJ-587 'Prop error Parent = 47.3% CV' (RSE 6.5%)
    propSd_m3        <- 0.387  ; label("M3 plasma residual; proportional SD (fraction)")        # Table 1 TBAJ-587 'Prop error Metabolite = 38.7% CV' (RSE 10%)
    propSd_caseum    <- 0.243  ; label("TBAJ-587 caseum residual; proportional SD (fraction)")  # Table 2 TBAJ-587 parent 'Prop error = 24.3% CV' (RSE 26%)
    addSd_caseum     <- 0.0613 ; label("TBAJ-587 caseum residual; additive SD (mg/L)")          # Table 2 TBAJ-587 parent 'Add error = 0.0613 mg/L' (RSE 70%)
    propSd_caseum_m3 <- 0.205  ; label("M3 caseum residual; proportional SD (fraction)")        # Table 2 TBAJ-587 metabolite 'Prop error = 20.5% CV' (RSE 24%)
    addSd_caseum_m3  <- 0.0609 ; label("M3 caseum residual; additive SD (mg/L)")                # Table 2 TBAJ-587 metabolite 'Add error = 0.0609 mg/L' (RSE 77%)
  })

  model({
    # 1. Individual PK parameters (IIV on F only; log-normal).
    ktr   <- exp(lktr)
    cl    <- exp(lcl)
    vc    <- exp(lvc)
    q     <- exp(lq)
    vp    <- exp(lvp)
    cl_m3 <- exp(lcl_m3)
    vc_m3 <- exp(lvc_m3)
    q_m3  <- exp(lq_m3)
    vp_m3 <- exp(lvp_m3)

    # 2. Caseum partition coefficients (Bustion 2025 equation 2); fixed 10-um
    #    offset avoids a singularity at CASEUM_DIST = 0.
    ke0    <- exp(lke0)
    ke0_m3 <- exp(lke0_m3)
    pc     <- exp(lmaxpc)    / (CASEUM_DIST + 10)^hill
    pc_m3  <- exp(lmaxpc_m3) / (CASEUM_DIST + 10)^hill_m3

    # 3. Plasma concentrations (mg/L) that drive the caseum effect compartments.
    Cc    <- central    / vc
    Cc_m3 <- central_m3 / vc_m3

    # 4. ODE system. One transit absorption compartment at rate KTR;
    #    two-compartment parent disposition whose linear clearance forms a
    #    two-compartment M3 metabolite (Figure 2A). Caseum effect compartments
    #    equilibrate with the respective plasma concentration (equation 1).
    d/dt(depot)          <- -ktr * depot
    d/dt(transit1)       <-  ktr * depot - ktr * transit1
    d/dt(central)        <-  ktr * transit1 -
                              cl * central / vc -
                              q  * central / vc + q * peripheral1 / vp
    d/dt(peripheral1)    <-  q  * central / vc - q * peripheral1 / vp
    d/dt(central_m3)     <-  cl    * central    / vc -
                              cl_m3 * central_m3 / vc_m3 -
                              q_m3  * central_m3 / vc_m3 + q_m3 * peripheral1_m3 / vp_m3
    d/dt(peripheral1_m3) <-  q_m3  * central_m3 / vc_m3 - q_m3 * peripheral1_m3 / vp_m3
    d/dt(caseum)         <-  ke0    * (pc    * Cc    - caseum)
    d/dt(caseum_m3)      <-  ke0_m3 * (pc_m3 * Cc_m3 - caseum_m3)

    # 5. Bioavailability. Apparent parameters imply typical F = 1; IIV on F
    #    applied as a multiplicative bioavailability on the dose.
    f(depot) <- exp(lfdepot + etalfdepot)

    Cc        ~ prop(propSd)
    Cc_m3     ~ prop(propSd_m3)
    caseum    ~ prop(propSd_caseum)    + add(addSd_caseum)
    caseum_m3 ~ prop(propSd_caseum_m3) + add(addSd_caseum_m3)
  })
}
