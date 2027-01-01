Nguyen_2023_tecovirimat_mpox_human <- function() {
  description <- paste(
    "Mechanistic PK/PD model projecting the antiviral effect of oral tecovirimat",
    "on mpox viral dynamics in human skin lesions (Nguyen 2023). Tecovirimat",
    "plasma PK is the two-compartment healthy-volunteer model of Leeds 2013",
    "(first-order absorption after a lag time, allometric weight scaling about",
    "78.4 kg) as reprinted in Nguyen 2023 S2 Table; an effect compartment",
    "(ke0) carries plasma tecovirimat to the site of action, where a Emax",
    "model (Emax = 1, Hill = 1, EC50 estimated in mpox-infected cynomolgus",
    "macaques) inhibits viral production. Viral dynamics follow a",
    "target-cell-limited model with an eclipse phase fitted to lesion viral",
    "loads of 54 untreated patients: target cells ('target') are infected by",
    "infectious virus ('virus') into eclipse-phase cells ('eclipse'), which",
    "become productively infected cells ('infected') at rate k and die at rate",
    "delta; produced virions are infectious with proportion mu ('virus') or",
    "non-infectious ('virus_ni'), both cleared at rate c. beta is derived from",
    "R0 = beta * p * T0 * mu / (c * delta). Time is days since INFECTION, with",
    "one eclipse-phase cell among T0 = 2e5 target cells at time 0; the lesion",
    "viral load is the total virion amount divided by a 0.5 mL lesion volume",
    "and is observed as log10 copies/mL. The drug effect follows the printed",
    "equations (inhibition of infectious and non-infectious virion",
    "production); the paper's Figure 4 projections are reproduced only when",
    "infectious virion production is left uninhibited (see the vignette).",
    "The cynomolgus-macaque fit that",
    "supplied ke0 and EC50 is modellib('Nguyen_2023_tecovirimat_mpox_cyno')."
  )
  reference <- paste(
    "Nguyen BT, Marc A, Suner C, Marks M, Ubals M, Hernandez-Rodriguez A,",
    "Melendez MA, The Movie Group, Hruby DE, Russo AT, Mentre F, Mitja O,",
    "Grosenbach DW, Guedj J. (2023). Early administration of tecovirimat",
    "shortens the time to mpox clearance in a model of human infection.",
    "PLoS Biol 21(12):e3002249. doi:10.1371/journal.pbio.3002249.",
    "PK model from Leeds JM et al. (2013) Antimicrob Agents Chemother",
    "57(3):1136-1143, doi:10.1128/AAC.00959-12; see",
    "modellib('Leeds_2013_tecovirimat_human').",
    sep = " "
  )
  vignette <- "Nguyen_2023_tecovirimat_mpox"

  paper_specific_compartments <- c("eclipse", "virus_ni")
  paper_specific_parameters <- c("lpmut0", "f_virus_infectious")

  units <- list(
    time = "day",
    dosing = "mg",
    concentration = paste(
      "ng/mL (tecovirimat Cc and effect compartment); lesion viral load in",
      "copies/mL, observed as log10 copies/mL; target, eclipse and infected",
      "in cells per lesion; virus and virus_ni in copies per lesion"
    )
  )

  dosing <- "depot"

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric scaling of the tecovirimat PK (exponent 0.75 on CL/F and Q/F, 1 on Vc/F and Vp/F) about 78.4 kg, the mean weight of the Leeds 2013 healthy volunteers, exactly as printed in Nguyen 2023 S2 Table. Nguyen 2023 simulated every patient at 78.4 kg (Materials and methods, 'Predicting concentration-effect relationship of tecovirimat in humans').",
      source_name = "wt"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "tecovirimat", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "tecovirimat", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "tecovirimat", units = "mg", specimen = "plasma", verified = TRUE),
    effect = list(
      analyte = "tecovirimat (effect-site concentration)",
      units = "ng/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    target = list(
      analyte = "uninfected skin-lesion keratinocytes susceptible to mpox infection",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    eclipse = list(
      analyte = "eclipse-phase (non-productively) mpox-infected cells",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    infected = list(
      analyte = "productively mpox-infected skin-lesion cells",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    virus = list(
      analyte = "infectious mpox virions (DNA copies)",
      units = "copies",
      specimen = "tissue",
      verified = TRUE
    ),
    virus_ni = list(
      analyte = "non-infectious mpox virions (DNA copies)",
      units = "copies",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 54L,
    n_studies = 1L,
    n_observations = 264L,
    age_range = "23-88 years",
    age_median = "35.5 years (IQR 31-45.5)",
    weight_range = "Not reported; simulations used 78.4 kg",
    sex_female_pct = 0,
    disease_state = "Mpox (clade IIb, 2022 outbreak) without severe disease, not treated with an antiviral; 32 of 54 (59%) coinfected with HIV (no CD4 count below 100 cells/uL). Only individuals with a known (putative) infection date were analysed.",
    dose_range = "Untreated cohort. Tecovirimat projections: oral 400 mg bid, 600 mg bid or 600 mg tid for 14 days, started at infection (post-exposure prophylaxis) or at symptom onset.",
    regions = "Spain (prospective multicentre cohort of Suner 2023).",
    notes = paste(
      "Viral-dynamic parameters fitted to 264 self-collected skin-lesion",
      "samples (qPCR LLOQ 2.9 log10 copies/mL) from 54 individuals; the text",
      "reports all participants as male while S3 Table lists 53 men and one",
      "transgender woman. Incubation period median 6 days (IQR 4-8, range",
      "0-14). The tecovirimat PK is from 91 healthy volunteers (Leeds 2013)",
      "and the concentration-effect parameters (ke0, EC50) from 24 mpox-",
      "infected cynomolgus macaques. Demographics: Nguyen 2023 Results",
      "'Modeling mpox viral dynamics in human skin lesions' and S3 Table."
    )
  )

  ini({
    # Tecovirimat plasma PK, uninfected humans -- Nguyen 2023 S2 Table, human
    # column (the Leeds 2013 healthy-volunteer model, male values; every
    # simulated patient was a 78.4 kg man). Rates printed per hour and
    # converted to per day in model().
    lka <- log(1.06); label("Absorption rate constant ka (1/h)") # S2 Table human 'ka (per hour)' = 1.06
    ltlag <- log(1.46); label("Absorption lag time Tlag (h)") # S2 Table human 'Tlag (hours)' = 1.46
    lcl <- log(41.15); label("Apparent clearance CL/F at WT = 78.4 kg (L/h)") # S2 Table human 'CL/F (liters/hour)' = 41.15 x (wt/78.4)^0.75
    lvc <- log(217.44); label("Apparent central volume Vc/F at WT = 78.4 kg (L)") # S2 Table human 'Vc/F (liters)' = 217.44 x (wt/78.4)^1
    lq <- log(36.79); label("Apparent intercompartmental clearance Q/F at WT = 78.4 kg (L/h)") # S2 Table human 'Q/F (liters/hour)' = 36.79 x (wt/78.4)^0.75
    lvp <- log(413.53); label("Apparent peripheral volume Vp/F at WT = 78.4 kg (L)") # S2 Table human 'Vp/F (liters)' = 413.53 x (wt/78.4)^1
    cov_wt_cl_q <- fixed(0.75); label("Allometric exponent on CL/F and Q/F (unitless)") # S2 Table human CL/F and Q/F formulae, exponent 0.75
    cov_wt_vc_vp <- fixed(1); label("Allometric exponent on Vc/F and Vp/F (unitless)") # S2 Table human Vc/F and Vp/F formulae, exponent 1

    # Concentration-effect relationship, estimated in mpox-infected
    # cynomolgus macaques and transposed to humans (Table 1, NHP block).
    lke0 <- log(0.004); label("Plasma-to-effect-compartment rate constant ke0 (1/day)") # Table 1 'ke0 (per day)' = 0.004 (RSE 61%)
    lec50 <- log(1.6); label("Effect-site tecovirimat concentration inhibiting 50% of viral production EC50 (ng/mL)") # Table 1 'EC50 (ng/mL)' = 1.6 (RSE 44%)
    hill <- fixed(1); label("Hill coefficient of the tecovirimat effect (unitless)") # Materials and methods 'Assumptions on parameter values': h fixed to 1

    # Human lesion viral dynamics -- Table 1, human block (N = 54).
    lreproduction_basic <- log(5.60); label("Within-host basic reproduction number R0 (unitless)") # Table 1 'R0' = 5.60 (RSE 21%)
    lpmut0 <- log(1.32e6); label("Product p x mu x T0 of production rate, infectious proportion and target cells (copies/day)") # Table 1 'pmuT0 (copies/mL/day)' = 1.32 x 10^6 (RSE 72%); per lesion, see vignette
    lkdeath_infected <- log(0.64); label("Loss rate of productively infected cells delta (1/day)") # Table 1 'delta (cells/day)' = 0.64 (RSE 10%)
    lktr_eclipse <- fixed(log(4)); label("Eclipse-to-productive transition rate k (1/day)") # Materials and methods 'Assumptions on parameter values': k fixed to 4 per day
    lkel_virus <- fixed(log(10)); label("Virion clearance rate c (1/day)") # Materials and methods 'Assumptions on parameter values': c fixed to 10 virions/day
    f_virus_infectious <- fixed(1e-3); label("Proportion of produced virions that are infectious mu (fraction)") # Materials and methods 'Model building and parameter estimation': mu fixed to 10^-3
    target0 <- fixed(2e5); label("Susceptible target cells per lesion at infection T0 (cells)") # S7 Fig caption reference model: T0 = 200,000 cells (Methods text derives 2.3 x 10^5); see vignette
    rbase_eclipse <- fixed(1); label("Eclipse-phase cells per lesion at infection I1(0) (cells)") # back-solved from the deposited individual predictions (S1 Data, Data C): I1(0)/T0 = 5e-6
    v_skin_lesion <- fixed(0.5); label("Skin-lesion distribution volume (mL)") # Materials and methods 'Model building and parameter estimation': volume approximately 0.5 mL; S7 Fig reference model

    # Inter-individual variability. Tecovirimat PK: S2 Table human 'IIV (%)'
    # read as the SD of the log-normal random effect, omega^2 = (IIV/100)^2,
    # as for Leeds_2013_tecovirimat_human. Viral dynamics: Monolix omegas are
    # SDs of the log-normal random effects (Table 1), so variance = omega^2.
    etalka ~ 0.1681 # S2 Table human 'ka' IIV = 41%; 0.41^2
    etaltlag ~ 0.0289 # S2 Table human 'Tlag' IIV = 17%; 0.17^2
    etalcl ~ 0.0961 # S2 Table human 'CL/F' IIV = 31%; 0.31^2
    etalvc ~ 0.0784 # S2 Table human 'Vc/F' IIV = 28%; 0.28^2
    etalq ~ 0.2916 # S2 Table human 'Q/F' IIV = 54%; 0.54^2
    etalvp ~ 0.2916 # S2 Table human 'Vp/F' IIV = 54%; 0.54^2
    etalreproduction_basic ~ 0.0484 # Table 1 'omega R0' = 0.22; 0.22^2
    etalpmut0 ~ 0.3249 # Table 1 'omega p' = 0.57; 0.57^2
    etalkdeath_infected ~ 0.09 # Table 1 'omega delta' = 0.30; 0.30^2
    etalke0 ~ 0.5476 # S1 Table 'omega ke0' = 0.74 (NHP), carried into the human projections (reproduces the S1 Data, Data B, efficacy interval); 0.74^2

    # Residual error. Tecovirimat plasma: S2 Table human, additive printed in
    # ug/L (= ng/mL). Lesion viral load: additive on log10 copies/mL.
    addSd <- 10.92; label("Additive residual error on tecovirimat plasma concentration (ng/mL)") # S2 Table human 'Additive error' = 10.92 ug/L
    propSd <- 0.27; label("Proportional residual error on tecovirimat plasma concentration (fraction)") # S2 Table human 'Proportional error (%)' = 27
    addSd_log10_viral_load <- 1.30; label("Additive residual error on lesion viral load (log10 copies/mL)") # Table 1 'sigma add (log10 copies/mL)' = 1.30 (RSE 7%)
  })

  model({
    # Tecovirimat PK; per-hour rates and the lag time converted to days.
    ka <- 24 * exp(lka + etalka)
    tlag <- exp(ltlag + etaltlag) / 24
    cl <- 24 * exp(lcl + etalcl) * (WT / 78.4)^cov_wt_cl_q
    vc <- exp(lvc + etalvc) * (WT / 78.4)^cov_wt_vc_vp
    q <- 24 * exp(lq + etalq) * (WT / 78.4)^cov_wt_cl_q
    vp <- exp(lvp + etalvp) * (WT / 78.4)^cov_wt_vc_vp

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    ke0 <- exp(lke0 + etalke0)
    ec50 <- exp(lec50)

    # Viral dynamics. beta follows from R0 = beta * p * T0 * mu / (c * delta)
    # (Materials and methods, Equation 1 block).
    R0 <- exp(lreproduction_basic + etalreproduction_basic)
    pmut0 <- exp(lpmut0 + etalpmut0)
    kdeath_infected <- exp(lkdeath_infected + etalkdeath_infected)
    ktr_eclipse <- exp(lktr_eclipse)
    kel_virus <- exp(lkel_virus)
    p <- pmut0 / (f_virus_infectious * target0)
    beta <- R0 * kel_virus * kdeath_infected / (p * target0 * f_virus_infectious)

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    alag(depot) <- tlag

    # Dose in mg and volume in L give mg/L; x 1000 for ng/mL, the unit of EC50.
    Cc <- 1000 * central / vc

    # Effect compartment and inhibition of viral production (Equations 2).
    d/dt(effect) <- ke0 * (Cc - effect)
    eps <- effect^hill / (effect^hill + ec50^hill)

    # Target-cell-limited model with an eclipse phase (Equations 1 and 2,
    # without the inoculum compartment used for the macaques).
    d/dt(target) <- -beta * virus * target
    d/dt(eclipse) <- beta * virus * target - ktr_eclipse * eclipse
    d/dt(infected) <- ktr_eclipse * eclipse - kdeath_infected * infected
    d/dt(virus) <- f_virus_infectious * p * (1 - eps) * infected - kel_virus * virus
    d/dt(virus_ni) <- (1 - f_virus_infectious) * p * (1 - eps) * infected - kel_virus * virus_ni
    target(0) <- target0
    eclipse(0) <- rbase_eclipse

    # Total (infectious + non-infectious) lesion viral load in copies/mL. The
    # 1e-5 copies/mL floor keeps the log finite at infection and matches the
    # -5 floor of the authors' deposited predictions.
    viral_load <- (virus + virus_ni) / v_skin_lesion
    log10_viral_load <- log10(max(viral_load, 1e-5))

    Cc ~ add(addSd) + prop(propSd)
    log10_viral_load ~ add(addSd_log10_viral_load)
  })
}
