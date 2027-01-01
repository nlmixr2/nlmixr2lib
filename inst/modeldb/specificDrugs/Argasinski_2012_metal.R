Argasinski_2012_metal <- function() {
  description <- paste(
    "QSP. Ecotoxicology (terrestrial invertebrate; ground beetle Pterostichus",
    "oblongopunctatus). Argasinski 2012 toxicokinetics cell demography (TKCD)",
    "model of metal / toxicant accumulation in the gut epithelium of an",
    "invertebrate. A mechanistic alternative to the classic one-compartment",
    "two-phase toxicokinetic model: instead of fixed absorption and excretion",
    "rate constants, metal is taken up by a population of gut epithelial cells",
    "that are killed by the toxicant they carry and continuously replaced,",
    "so the whole-organism absorption and excretion rates emerge from cell",
    "turnover. Five ODE states hold the number of cells in each of five",
    "discrete contamination classes (class i carries i-1 toxic particles per",
    "cell). New uncontaminated cells enter class 1 at a constant birth rate;",
    "each cell dies with a class-specific probability and, if it survives,",
    "absorbs a toxic particle with probability dc/N and moves up one class.",
    "The whole-gut toxicant burden Cint = sum_i N_i*(i-1) reproduces the",
    "empirical phase I-III metal kinetics (fast rise, overshoot, decline to a",
    "lower equilibrium) seen in nickel-exposed P. oblongopunctatus. Purely",
    "deterministic and illustrative: the source states the parameters were",
    "chosen arbitrarily (not fitted) because fitting a mechanistic model to",
    "the trajectory is not methodologically correct, so there is no IIV, no",
    "residual error and no estimated value. The exposure level dc is a",
    "per-scenario input; the three published figures use dc = 1 (low),",
    "9 (moderate) and 34 (high toxicity).",
    sep = " "
  )
  reference <- paste(
    "Argasinski K, Bednarska AJ, Laskowski R (2012). The toxicokinetics cell",
    "demography model to explain metal kinetics in terrestrial invertebrates.",
    "Ecotoxicology 21(8):2186-2194. doi:10.1007/s10646-012-0972-6.",
    "PMID: 22777689. PMCID: PMC3475973.",
    "Model equations from the Methods ordinary-differential-equation system",
    "(simplified forms) and the arbitrary parameter values given in the",
    "Methods; validation scenarios and figure targets from Figs. 1-4.",
    sep = " "
  )
  vignette <- "Argasinski_2012_metal"

  # Each state is the NUMBER OF CELLS in one contamination class of the gut
  # epithelium; none maps onto a canonical PK compartment role. The paper
  # writes them N_1 ... N_5 (N_i = cells carrying i-1 toxic particles each).
  paper_specific_compartments <- c(
    "nclass1",
    "nclass2",
    "nclass3",
    "nclass4",
    "nclass5"
  )

  paper_specific_parameters <- c(
    "brate",
    "rate_intake_toxic_particles",
    "ddeath1",
    "ddeath2",
    "ddeath3",
    "ddeath4",
    "ddeath5"
  )
  units <- list(
    time = "time_unit",
    dosing = "none (no drug is administered; metal exposure enters through the constant dc parameter, the number of toxic particles presented to the gut per time unit)",
    concentration = "toxic particles (count); the model output Cint is the total number of toxic particles aggregated in the gut"
  )

  # No drug is administered: there are no dosing events. Metal exposure is the
  # constant dc input, and every state starts at its uncontaminated steady
  # state (nclass1 = brate/ddeath1, the rest zero).
  dosing <- character(0)

  covariateData <- list()

  # Issue #482: what each ODE state holds and in what matrix. All five states
  # are counts of gut epithelial cells, differing only in how many toxic
  # particles each cell carries (class i -> i-1 particles). The total cell
  # count N(0) is scaled to 100 so the output reads as a percentage of the
  # uncontaminated gut epithelium (Methods).
  compartmentData <- list(
    nclass1 = list(
      analyte = "gut epithelial cells carrying 0 toxic particles",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    nclass2 = list(
      analyte = "gut epithelial cells carrying 1 toxic particle",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    nclass3 = list(
      analyte = "gut epithelial cells carrying 2 toxic particles",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    nclass4 = list(
      analyte = "gut epithelial cells carrying 3 toxic particles",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    nclass5 = list(
      analyte = "gut epithelial cells carrying 4 toxic particles",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "invertebrate (ground beetle, Pterostichus oblongopunctatus)",
    n_subjects = NA_integer_,
    disease_state = paste(
      "Not a clinical population. The model describes a single organ (the",
      "intestine) of a terrestrial invertebrate, reduced to a population of",
      "gut epithelial cells of one type, exposed to a toxic metal in food.",
      sep = " "
    ),
    dose_range = paste(
      "No drug. Three illustrative exposure scenarios in the paper:",
      "dc = 1 (low), dc = 9 (moderate) and dc = 34 (high toxicity) toxic",
      "particles introduced per time unit. The high-toxicity scenario was",
      "compared qualitatively with whole-body nickel concentrations in",
      "P. oblongopunctatus fed 2,500 mg Ni/kg dry food (Bednarska et al.",
      "2011); the model was not fitted to those data.",
      sep = " "
    ),
    notes = paste(
      "Mechanistic / illustrative model, not fitted to individual-level data.",
      "The parameter values (cell death probabilities and birth rate) were",
      "chosen arbitrarily to demonstrate the qualitative behaviour; the",
      "Methods state that fitting such a mechanistic model to observed",
      "toxicokinetic trajectories is not methodologically correct. The case",
      "for five contamination classes was run in SciLab 5.2.1.",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # Argasinski 2012, Methods. Time is in arbitrary (dimensionless) steps.
    # Every value below was CHOSEN ARBITRARILY by the authors to demonstrate
    # the model's qualitative behaviour (Methods: fitting a mechanistic model
    # to the data "is not methodologically correct"), so all are fixed();
    # there is no IIV and no residual error anywhere in the paper.
    # =====================================================================

    # --- Birth rate: new uncontaminated cells entering class 1 per time unit.
    brate <- fixed(10) ; label("New gut epithelial cells produced per time unit (cells/time_unit)") # Methods: "birth rate b = 10"; initial condition N1(0) = b/d1 = 100

    # --- Cell death probabilities per time unit for each contamination class
    #     (d_i; the paper requires d_i < d_{i+1}, d_1 > 0 and d_l = 1 so the
    #     most contaminated class is certain to die, which drives turnover).
    #     Named ddeath<i> rather than d<i> because the bare name d1 is the
    #     reserved canonical zero-order-duration parameter.
    ddeath1 <- fixed(0.1)  ; label("Death probability, contamination class 1 (uncontaminated cells) (fraction)")  # Methods: d1 = 0.1
    ddeath2 <- fixed(0.11) ; label("Death probability, contamination class 2 (fraction)")                         # Methods: d2 = 0.11
    ddeath3 <- fixed(0.2)  ; label("Death probability, contamination class 3 (fraction)")                         # Methods: d3 = 0.2
    ddeath4 <- fixed(0.9)  ; label("Death probability, contamination class 4 (fraction)")                         # Methods: d4 = 0.9
    ddeath5 <- fixed(1)    ; label("Death probability, contamination class 5 (most contaminated; certain death) (fraction)") # Methods: d5 = 1

    # --- Exposure: number of toxic particles (or toxic units) presented to the
    #     gut per time unit. This is the scenario input, held constant within a
    #     run. Default is the validated high-toxicity scenario (Fig. 3); the
    #     vignette also runs dc = 1 (Fig. 1) and dc = 9 (Fig. 2). Biologically
    #     sensible scenarios keep the per-cell absorption probability dc/N <= 1.
    rate_intake_toxic_particles <- fixed(34) ; label("Toxic particles presented to the gut per time unit; high-toxicity scenario (count/time_unit)") # Methods / Fig. 3: delta_C(t) = 34 (Fig. 1 uses 1, Fig. 2 uses 9)
  })

  model({
    # ===================================================================
    # Total number of cells currently in the gut and the per-cell toxic-
    # particle absorption probability. N(0) = brate/ddeath1 = 100, so N is
    # also the percentage of the uncontaminated gut epithelium that survives.
    # ===================================================================
    N <- nclass1 + nclass2 + nclass3 + nclass4 + nclass5
    absorp <- rate_intake_toxic_particles / N # delta_C(t) / N(t): probability a surviving cell absorbs a toxic particle (<= 1 for sensible scenarios)

    # ===================================================================
    # Contamination-class ODE system (Methods, simplified forms). For each
    # class a cell dies with probability ddeath_i or, surviving with
    # probability (1 - ddeath_i), absorbs a particle with probability absorp
    # and moves up one class. Class 1 is fed by the constant birth rate; the
    # top class (ddeath5 = 1) has no survival/absorption outflow, only death.
    # ===================================================================
    d/dt(nclass1) <- brate -
      (ddeath1 + (1 - ddeath1) * absorp) * nclass1 # Methods Eq. for N1 (simplified)
    d/dt(nclass2) <- (1 - ddeath1) * absorp * nclass1 -
      (ddeath2 + (1 - ddeath2) * absorp) * nclass2 # Methods Eq. for N2 (simplified)
    d/dt(nclass3) <- (1 - ddeath2) * absorp * nclass2 -
      (ddeath3 + (1 - ddeath3) * absorp) * nclass3 # Methods Eq. for Ni (simplified), i = 3
    d/dt(nclass4) <- (1 - ddeath3) * absorp * nclass3 -
      (ddeath4 + (1 - ddeath4) * absorp) * nclass4 # Methods Eq. for Ni (simplified), i = 4
    d/dt(nclass5) <- (1 - ddeath4) * absorp * nclass4 -
      nclass5 # Methods Eq. for Nl (simplified): with ddeath5 = 1 the outflow is just -N5

    # ===================================================================
    # Initial conditions: the uncontaminated steady state. Only class 1 is
    # populated, at N1(0) = brate/ddeath1 = 100 (Methods); classes 2-5 start
    # at 0 (rxode2 default).
    # ===================================================================
    nclass1(0) <- brate / ddeath1

    # ===================================================================
    # Outputs (Methods and Figs. 1-4; all paper-named, multi-output).
    #   Cint   -- total toxic particles aggregated in the gut,
    #             sum_i N_i*(i-1). The published Methods equation prints this
    #             sum with N_1 inside it, but that is a typesetting error:
    #             the physically meaningful burden, and the identical
    #             denominator of the elimination-rate equation, both use N_i.
    #             See the vignette Errata.
    #   Ncells -- surviving cells as a percentage of the uncontaminated
    #             epithelium (N scaled by its t=0 value of 100).
    #   kelim  -- instantaneous whole-organism elimination (decontamination)
    #             rate, sum_i N_i*d_i*(i-1) / sum_i N_i*(i-1) (Fig. 4). It
    #             starts at ddeath2 = 0.11 (the lowest class holding any
    #             toxicant) and rises to equilibrium.
    # ===================================================================
    Cint <- nclass2 + 2 * nclass3 + 3 * nclass4 + 4 * nclass5
    Ncells <- 100 * N / (brate / ddeath1)
    kelim <- (ddeath2 * nclass2 + 2 * ddeath3 * nclass3 +
      3 * ddeath4 * nclass4 + 4 * ddeath5 * nclass5) / Cint
  })
}
