Bustion_2025_tbaj876_rabbit <- function() {
  description <- paste(
    "Preclinical (rabbit). Plasma-to-caseous-lesion PK model for the next-generation",
    "diarylquinoline TBAJ-876 and its active metabolite M3 in New Zealand white rabbits",
    "with cavitary tuberculosis. Oral two-compartment parent disposition with two",
    "transit absorption compartments and saturable (Michaelis-Menten) elimination that",
    "forms a one-compartment M3 metabolite; each compound additionally distributes into",
    "a necrotic caseous-lesion effect compartment (caseum) driven by its plasma",
    "concentration. The extent of partitioning into caseum declines with distance from",
    "the vascularized caseum edge as an inverse power law",
    "PC = exp(MAXPC) / (DIST + 10)^HILL, so the model resolves drug concentration as a",
    "function of depth into the necrotic core. The caseum states hold concentrations",
    "(mg/L), not amounts.",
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
    depot = list(analyte = "TBAJ-876", units = "mg", specimen = "administration site", verified = FALSE),
    central = list(analyte = "TBAJ-876", units = "mg", specimen = "plasma", verified = FALSE),
    peripheral1 = list(analyte = "TBAJ-876", units = "mg", specimen = "plasma", verified = FALSE),
    central_m3 = list(analyte = "TBAJ-876 metabolite M3", units = "mg", specimen = "plasma", verified = FALSE),
    caseum = list(analyte = "TBAJ-876", units = "mg/L", specimen = "tissue", verified = FALSE),
    caseum_m3 = list(analyte = "TBAJ-876 metabolite M3", units = "mg/L", specimen = "tissue", verified = FALSE)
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
        "mask (Bustion 2025 Figure 1A, Supplementary Figure 8). Captured TBAJ-876/M3",
        "caseum samples had a median distance of 545 um (range 70-2527 um)",
        "(Supporting Information, 'Plasma and tissue samples for model building').",
        "Each simulated depth is an independent value of CASEUM_DIST; the model is",
        "not a connected ring chain."
      ),
      source_name = "DIST"
    )
  )

  population <- list(
    species = "rabbit (New Zealand white)",
    n_subjects = 31L,
    disease_state = paste(
      "Active cavitary pulmonary tuberculosis. New Zealand white rabbits were",
      "infected via the aerosol route with Mycobacterium tuberculosis and disease",
      "was allowed to progress for 12-40 weeks until large caseous lesions and",
      "cavities were present. Uninfected (naive) rabbits contributed dose-finding",
      "plasma PK data.",
      sep = " "
    ),
    dose_range = paste(
      "Oral TBAJ-876, 2-28 doses: 125 mg flat dose, 12.5 mg flat dose, or 10 mg/kg",
      "(for animals receiving >= 13 doses the daily dose was reduced to 1/10 of the",
      "target to prevent excessive lesion healing). A projected efficacious dose of",
      "100 mg/kg was identified from dose-finding studies (target AUC 4 ug*h/mL)",
      "(Bustion 2025 Supplementary Table 1, Supplementary Figure 2).",
      sep = " "
    ),
    notes = paste(
      "Plasma model: 31 rabbits contributed 494 TBAJ-876/M3 plasma measurements; a",
      "subset of 12 rabbits contributed 192 caseous-lesion data points, of which 27",
      "(14%) were below the limit of quantitation and modelled with the Beal M1",
      "method. Fit in NONMEM 7.5.0 / PsN 5.3.0. Plasma parameters were fixed before",
      "the site-of-action (caseum) model was estimated (Bustion 2025 Methods,",
      "Supporting Information)."
    )
  )

  paper_specific_parameters <- c("lmaxpc", "lmaxpc_m3")

  ini({
    # Rabbit plasma PK (Bustion 2025 Table 1, TBAJ-876 column; footnote c: two
    # compartments, saturated elimination, 2 transit compartments, metabolite
    # (M3) compartment). Apparent (over-F) disposition parameters. Parent
    # elimination is saturable Michaelis-Menten and is the metabolite-formation
    # route (Figure 2A). The two estimated elimination parameters are the
    # low-concentration apparent intrinsic clearance CLINT/F and the Michaelis
    # constant KM; the maximum rate is the derived VMAX = KM * CLINT (Table 1
    # abbreviation). model() computes vmax = km * clint, so the IIV reported on
    # CL/F (= CLINT/F) propagates to VMAX exactly as the paper's reparameterised
    # CLINT fit intends.
    lka    <- log(1.39)  ; label("Absorption rate constant KA (1/h)")                            # Table 1 TBAJ-876 'KA = 1.39 1/h' (RSE 21%)
    lmtt   <- log(1.43)  ; label("Mean transit time MTT across 2 transit compartments (h)")       # Table 1 TBAJ-876 'MTT = 1.43 h' (RSE 10%)
    lclint <- log(37.3)  ; label("Apparent TBAJ-876 intrinsic clearance CLINT/F (L/h)")          # Table 1 TBAJ-876 'CLINT/F = 37.3 L/h' (RSE 11%)
    lkm    <- log(0.195) ; label("TBAJ-876 Michaelis-Menten constant KM (mg/L)")                 # Table 1 TBAJ-876 'KM = 0.195 mg/L' (RSE 39%)
    lvc    <- log(207)   ; label("Apparent TBAJ-876 central volume VC/F (L)")                     # Table 1 TBAJ-876 'VC/F = 207 L' (RSE 18%)
    lq     <- log(40.4)  ; label("Apparent TBAJ-876 inter-compartmental clearance Q/F (L/h)")     # Table 1 TBAJ-876 'Q/F = 40.4 L/h' (RSE 10%)
    lvp    <- log(1320)  ; label("Apparent TBAJ-876 peripheral volume VP/F (L)")                  # Table 1 TBAJ-876 'VP/F = 1320 L' (RSE 22%)
    lcl_m3 <- log(60.3)  ; label("Apparent M3 metabolite clearance CL_M3/F (L/h)")                # Table 1 TBAJ-876 metabolite 'CL/F = 60.3 L/h' (RSE 12%)
    lvc_m3 <- log(608)   ; label("Apparent M3 metabolite central volume VC_M3/F (L)")             # Table 1 TBAJ-876 metabolite 'VC/F = 608 L' (RSE 12%)

    # Caseous-lesion (site-of-action) model (Bustion 2025 Table 2, TBAJ-876
    # column; equations 1-2). MAXPC is on the log scale (model() applies exp()).
    lke0      <- log(0.384)   ; label("Parent caseum equilibration rate constant Klesion (1/h)")        # Table 2 TBAJ-876 parent 'Klesion = 0.384 1/h' (RSE 8.4%)
    lmaxpc    <- 13.2         ; label("Parent caseum log-scale maximum partition coefficient MAXPC (unitless)") # Table 2 TBAJ-876 parent 'MAXPC = 13.2' (RSE 12%)
    hill      <- 2.04         ; label("Parent caseum partition-distance HILL exponent (unitless)")       # Table 2 TBAJ-876 parent 'HILL = 2.04' (RSE 14%)
    lke0_m3   <- log(0.378)   ; label("M3 caseum equilibration rate constant Klesion_M3 (1/h)")          # Table 2 TBAJ-876 metabolite 'Klesion = 0.378 1/h' (RSE 11%)
    lmaxpc_m3 <- 15.2         ; label("M3 caseum log-scale maximum partition coefficient MAXPC_M3 (unitless)") # Table 2 TBAJ-876 metabolite 'MAXPC = 15.2' (RSE 13%)
    hill_m3   <- 2.37         ; label("M3 caseum partition-distance HILL exponent (unitless)")           # Table 2 TBAJ-876 metabolite 'HILL = 2.37' (RSE 16%)

    # Inter-individual variability (Bustion 2025 Table 1, TBAJ-876 'IIV, % CV').
    # Reported on CL/F (= CLINT/F) and metabolite CL/F; converted via
    # omega^2 = log(1 + CV^2). No IIV was reported on the caseum parameters.
    etalclint ~ log(1 + 0.299^2) # Table 1 TBAJ-876 'IIV CL/F = 29.9% CV' (RSE 15%); IIV on CLINT/F
    etalcl_m3 ~ log(1 + 0.351^2) # Table 1 TBAJ-876 'IIV Metabolite CL/F = 35.1% CV' (RSE 14%)

    # Residual error. Plasma: proportional (Table 1). Caseum: parent has a
    # near-zero proportional plus additive error; the metabolite caseum error
    # is additive only (Table 2 prints '...' for the M3 caseum proportional CV).
    propSd          <- 0.515   ; label("TBAJ-876 plasma residual; proportional SD (fraction)") # Table 1 TBAJ-876 'Prop error Parent = 51.5% CV' (RSE 10%)
    propSd_m3       <- 0.201   ; label("M3 plasma residual; proportional SD (fraction)")        # Table 1 TBAJ-876 'Prop error Metabolite = 20.1% CV' (RSE 7.9%)
    propSd_caseum   <- 0.00005 ; label("TBAJ-876 caseum residual; proportional SD (fraction)")  # Table 2 TBAJ-876 parent 'Prop error = 0.005% CV' (RSE 24%)
    addSd_caseum    <- 0.744   ; label("TBAJ-876 caseum residual; additive SD (mg/L)")          # Table 2 TBAJ-876 parent 'Add error = 0.744 mg/L' (RSE 25%)
    addSd_caseum_m3 <- 0.641   ; label("M3 caseum residual; additive SD (mg/L)")                # Table 2 TBAJ-876 metabolite 'Add error = 0.641 mg/L' (RSE 33%)
  })

  model({
    # 1. Individual PK parameters (IIV on CLINT and metabolite CL; log-normal).
    ka     <- exp(lka)
    mtt    <- exp(lmtt)
    clint  <- exp(lclint + etalclint)
    km     <- exp(lkm)
    vc     <- exp(lvc)
    q      <- exp(lq)
    vp     <- exp(lvp)
    cl_m3  <- exp(lcl_m3 + etalcl_m3)
    vc_m3  <- exp(lvc_m3)

    # Maximum Michaelis-Menten rate from the Table 1 abbreviation VMAX = KM *
    # CLINT; computing it here (rather than estimating VMAX directly) carries the
    # CLINT/F IIV into VMAX. At low concentration the rate approaches clint * Cc.
    vmax <- km * clint

    # 2. Caseum partition coefficients (Bustion 2025 equation 2); fixed 10-um
    #    offset avoids a singularity at CASEUM_DIST = 0.
    ke0    <- exp(lke0)
    ke0_m3 <- exp(lke0_m3)
    pc     <- exp(lmaxpc)    / (CASEUM_DIST + 10)^hill
    pc_m3  <- exp(lmaxpc_m3) / (CASEUM_DIST + 10)^hill_m3

    # 3. Plasma concentrations (mg/L) that drive Michaelis-Menten elimination
    #    and the caseum effect compartments.
    Cc    <- central    / vc
    Cc_m3 <- central_m3 / vc_m3

    # 4. ODE system. Two transit absorption compartments (Savic analytical
    #    transit input at mean transit time MTT) feed the depot, which absorbs
    #    into central at rate KA. Two-compartment parent disposition with
    #    saturable Michaelis-Menten elimination forming the one-compartment M3
    #    metabolite (Figure 2A). Caseum effect compartments equilibrate with the
    #    respective plasma concentration (equation 1).
    d/dt(depot)      <-  transit(2, mtt, 1) - ka * depot
    d/dt(central)    <-  ka * depot -
                          vmax * Cc / (km + Cc) -
                          q * central / vc + q * peripheral1 / vp
    d/dt(peripheral1) <- q * central / vc - q * peripheral1 / vp
    d/dt(central_m3) <-  vmax * Cc / (km + Cc) -
                          cl_m3 * central_m3 / vc_m3
    d/dt(caseum)     <-  ke0    * (pc    * Cc    - caseum)
    d/dt(caseum_m3)  <-  ke0_m3 * (pc_m3 * Cc_m3 - caseum_m3)

    # 5. Bioavailability. The analytical transit() input carries the full dose;
    #    f(depot) <- 0 suppresses the duplicate bolus into the depot.
    f(depot) <- 0

    Cc        ~ prop(propSd)
    Cc_m3     ~ prop(propSd_m3)
    caseum    ~ prop(propSd_caseum) + add(addSd_caseum)
    caseum_m3 ~ add(addSd_caseum_m3)
  })
}
