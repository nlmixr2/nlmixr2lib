Li_2021_trilaciclib <- function() {
  description <- paste(
    "Multi-species (mouse, rat, dog, human). Three-compartment allometric",
    "population PK submodel for trilaciclib (G1T28) with first-order",
    "extravascular absorption and linear elimination, extracted from the",
    "integrated preclinical and Phase I/IIa PK/PD analysis of Li et al. (2021).",
    "Pooled across four species (mouse, rat, beagle dog, healthy human",
    "volunteers; 8 studies, 191 individuals, 1628 PK observations) with",
    "body-weight allometric scaling on clearance and central volume (reference",
    "weight 1 kg; both exponents 1.00), oral bioavailability 0.62 (mouse),",
    "fast extravascular absorption (ka 20.0 1/h), and inter-compartmental",
    "micro-rate constants K23/K32/K24/K42. Intravenous doses enter central",
    "directly and oral doses enter depot. Between-subject and between-species",
    "variabilities on clearance and central volume were declared in Methods",
    "but no OMEGA variances are reported in the article or supplement, so",
    "etalcl and etalvc are encoded as fixed(0) (unreported magnitude, not",
    "estimated zero variability). The coupled semi-mechanistic hematopoiesis",
    "and G1-arrest PD layer is not packaged here because its ODEs and several",
    "structural constants are omitted from the publication and supplement.",
    sep = " "
  )
  reference <- paste(
    "Li C, Hart L, Owonikoko TK, Aljumaily R, Rocha Lima CM, Conkling PR,",
    "Webb RT, Jotte RM, Schuster S, Edenfield WJ, Smith DA, Sale M,",
    "Roberts PJ, Malik RK, Sorrentino JA. Trilaciclib dose selection: an",
    "integrated pharmacokinetic and pharmacodynamic analysis of preclinical",
    "data and Phase Ib/IIa studies in patients with extensive-stage small cell",
    "lung cancer. Cancer Chemother Pharmacol. 2021;87(5):689-700.",
    "doi:10.1007/s00280-021-04239-9. PMID 33595690; PMCID PMC8026479.",
    "PK parameters and clinical NCA tables in Electronic Supplementary",
    "Material Online Resources 1-7.",
    sep = " "
  )
  vignette <- "Li_2021_trilaciclib"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot       = list(analyte = "trilaciclib", units = "mg", specimen = "administration site", verified = TRUE),
    central     = list(analyte = "trilaciclib", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "trilaciclib", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral2 = list(analyte = "trilaciclib", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description        = "Body weight",
      units              = "kg",
      type               = "continuous",
      reference_category = NULL,
      notes              = paste(
        "Individual body weight across species (mouse, rat, beagle dog,",
        "human; Online Resource 4b plots CWRES vs body weight from <0.1 kg",
        "to ~70 kg). Scales CL and central volume as WT^cov_wt_cl and",
        "WT^cov_wt_vc with 1 kg reference weight (Online Resource 3 reports CL",
        "in L/(kg*h) and V in L/kg)."
      ),
      source_name        = "Weight"
    )
  )

  population <- list(
    species        = "mouse + rat + dog (beagle) + human",
    n_subjects     = 191L,
    n_studies      = 8L,
    age_range      = "18-60 years (human Study G1T28-1-01 eligibility; preclinical animal ages not reported)",
    weight_range   = ">=50 kg (human Study G1T28-1-01 eligibility; ~0.02-70 kg across all four species in Online Resource 4b)",
    disease_state  = paste(
      "Healthy preclinical animals (mouse, rat, beagle dog) and healthy human",
      "volunteers (Study G1T28-1-01); Online Resource 6 also reports clinical",
      "NCA for patients with extensive-stage small cell lung cancer in Phase",
      "Ib/IIa Studies G1T28-02 and G1T28-03.",
      sep = " "
    ),
    dose_range     = paste(
      "Mouse: 150 mg/kg single oral or 50-100 mg/kg IP infusion;",
      "Rat: 10, 50, or 150 mg/kg 30-min IV infusion daily x 7 days;",
      "Dog: 10, 25, or 62.5 mg/kg single 30-min IV infusion and 5, 15, or 45 mg/kg 30-min IV infusion daily x 7 days;",
      "Human (Study G1T28-1-01): 6, 12, 24, 48, 96, or 192 mg/m2 single 30-min IV infusion (n = 36 active).",
      sep = " "
    ),
    regions        = "United States (G1 Therapeutics; single-center Phase I study G1T28-1-01)",
    notes          = paste(
      "Pooled four-species PK dataset: 1628 PK observations from 191",
      "individuals across 8 studies (Online Resources 1 and 2): 1 rat IV",
      "study, 4 dog IV studies, 1 mouse oral study, 1 mouse IP study, and",
      "1 human IV study (Study G1T28-1-01, NCT02243150; 24 active SAD",
      "subjects plus 12 BED subjects at 192 mg/m2). Individual demographic",
      "summary tables are not reproduced in Li 2021 (human G1T28-1-01",
      "demographics are cited to Weiss et al. 2019). Online Resource 6",
      "additionally summarises noncompartmental PK from Phase Ib/IIa ES-SCLC",
      "Studies G1T28-02 (NCT02499770, 200-240 mg/m2 IV) and G1T28-03",
      "(NCT02514447, 200-280 mg/m2 IV), which were not included in the",
      "eight-study PK model fit.",
      sep = " "
    )
  )

  ini({
    # Structural PK parameters from Electronic Supplementary Material
    # Online Resource 3 (p. 5), 'PK model parameters for trilaciclib'.
    # Reference body weight is 1 kg (V reported in L/kg, CL in L/kg*h).
    lvc     <- log(1.32);         label("Central volume of distribution per kg body weight, V (L/kg)")             # Online Resource 3, p. 5: V (L/kg) = 1.32, Estimated
    lka     <- fixed(log(20.0));  label("First-order extravascular absorption rate constant, Ka (1/h)")            # Online Resource 3, p. 5 & footnote b: Ka (/h) = 20.0 (FIXED), Tmax ~10 min
    lcl     <- log(2.77);         label("Clearance per kg body weight, CL (L/h/kg)")                               # Online Resource 3, p. 5: CL (L/kg*h) = 2.77, Estimated
    lfdepot <- log(0.62);         label("Oral bioavailability for extravascular depot dosing, mouse (fraction)")   # Online Resource 3, p. 5: Bioavailability (oral, mouse) = 0.62, Estimated

    # Inter-compartmental micro-rate constants. Online Resource 3 uses NONMEM
    # ADVAN12 numbering (depot = 1, central = 2, peripheral1 = 3, peripheral2 = 4),
    # mapping K23/K32 -> k12/k21 and K24/K42 -> k13/k31 in canonical nlmixr2
    # notation (central = 1, peripheral1 = 2, peripheral2 = 3).
    lk12 <- log(15.94); label("Central to first peripheral compartment rate constant, K23 (1/h)")   # Online Resource 3, p. 5: Intercompartment rate constant K23 (/h) = 15.94, Estimated
    lk21 <- log(4.42);  label("First peripheral to central compartment rate constant, K32 (1/h)")   # Online Resource 3, p. 5: Intercompartment clearance [rate constant] K32 (/h) = 4.42, Estimated
    lk13 <- log(2.03);  label("Central to second peripheral compartment rate constant, K24 (1/h)")  # Online Resource 3, p. 5: Intercompartment clearance [rate constant] K24 (/h) = 2.03, Estimated
    lk31 <- log(0.29);  label("Second peripheral to central compartment rate constant, K42 (1/h)")  # Online Resource 3, p. 5: Intercompartment clearance [rate constant] K42 (/h) = 0.29, Estimated

    # Allometric scaling exponents on body weight (WT, kg).
    cov_wt_vc <- 1.00;        label("Body-weight allometric exponent on central volume (unitless)")                    # Online Resource 3, p. 5: Allometric exponent for V = 1.00, Estimated
    cov_wt_cl <- fixed(1.00); label("Body-weight allometric exponent on clearance; simplified from 0.945 (unitless)") # Online Resource 3, p. 5 & footnote c: Allometric exponent for CL = 1.00 (FIXED); earlier estimate 0.945

    # Inter-individual and between-species variability. Methods (p. 691) states
    # that lognormal between-subject variability and random between-species
    # variability were included on central volume and clearance, but zero OMEGA
    # variance values are published in the article or supplement. Encoded as
    # fixed(0) to document where random effects belong without inventing
    # variances; fixed(0) means magnitude unreported, not estimated zero.
    etalcl ~ fixed(0) # Methods p. 691: lognormal BSV and between-species variability on CL declared; variance not reported in paper or supplement
    etalvc ~ fixed(0) # Methods p. 691: lognormal BSV and between-species variability on V declared; variance not reported in paper or supplement

    # Combined additive + proportional residual error on plasma concentration (ng/mL).
    addSd  <- fixed(2.00); label("Additive residual error SD, 20% of 10 ng/mL LLOQ (ng/mL)") # Online Resource 3, p. 5 & footnote d: Additive error = 2.00 (FIXED), 20% of 10 ng/mL LLOQ
    propSd <- 0.32;        label("Proportional residual error SD (fraction)")                # Online Resource 3, p. 5: Proportional error = 0.32, Estimated
  })

  model({
    # 1. Individual PK parameters (allometric scaling relative to 1 kg)
    ka     <- exp(lka)
    fdepot <- exp(lfdepot)
    cl     <- exp(lcl + etalcl) * WT^cov_wt_cl
    vc     <- exp(lvc + etalvc) * WT^cov_wt_vc

    # 2. Micro-constants (Online Resource 3: K23/K32 -> k12/k21, K24/K42 -> k13/k31)
    kel <- cl / vc
    k12 <- exp(lk12)
    k21 <- exp(lk21)
    k13 <- exp(lk13)
    k31 <- exp(lk31)

    # 3. Three-compartment ODE system with first-order extravascular absorption
    #    IV doses enter central directly; oral doses enter depot with F = 0.62.
    d/dt(depot)       <- -ka * depot
    d/dt(central)     <-  ka * depot - (kel + k12 + k13) * central + k21 * peripheral1 + k31 * peripheral2
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1
    d/dt(peripheral2) <-  k13 * central - k31 * peripheral2

    # 4. Bioavailability for extravascular (oral) depot dosing
    f(depot) <- fdepot

    # 5. Plasma concentration (mg/L -> ng/mL) and combined residual error
    Cc <- central / vc * 1000
    Cc ~ add(addSd) + prop(propSd)
  })
}
