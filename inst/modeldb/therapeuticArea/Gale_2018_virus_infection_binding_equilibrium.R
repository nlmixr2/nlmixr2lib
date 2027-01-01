Gale_2018_virus_infection_binding_equilibrium <- function() {
  description <- paste0(
    "Theoretical host (simulated 1 m mammalian intestinal lumen, 0.314 dm3, ",
    "4.15e8 susceptible epithelial cells). Mechanistic dose-response model ",
    "for the probability that an ingested virus challenge dose infects the ",
    "host, calibrated by thermodynamic association constants rather than by ",
    "fitting an infectivity data set (Gale 2018, microbial risk assessment). ",
    "Two successive reversible binding equilibria are solved with their ",
    "FINITE capacity retained -- the paper's 'difference equation approach', ",
    "which generated Figures 1 to 3: the ingested virus first partitions ",
    "between free virus and virus bound to a finite pool of mucin molecules ",
    "in saliva and gastrointestinal mucus (Eqs 8, 9, 14), and the virus ",
    "surviving that barrier then partitions between free virus and virus ",
    "bound to the finite epithelial cell surface, one virion per cell (Eqs 4, ",
    "5, 12). The host is infected if at least one cell with bound virus goes ",
    "on to be productively infected, each with probability prob_cell_infection ",
    "(Eq 2). There is no drug, no PK layer, no ODE and no time dimension: the ",
    "challenge dose enters as the DOSE_VIRUS_VIRIONS covariate column and the ",
    "model is a closed-form equilibrium solve. Because both capacities are ",
    "retained, free virus and free mucin are DEPLETED by binding, so the ",
    "fraction of cells with bound virus saturates at min(dose, cells) / cells ",
    "and the mucin barrier can be overwhelmed by a dose exceeding the mucin ",
    "pool. The companion model Gale_2018_virus_infection_binding_approximation ",
    "is the same mechanism under the no-depletion approximation (Eqs 7 and ",
    "11) that Gale 2018 recommends for routine risk assessment, and which it ",
    "uses for the worked scenarios of Tables 2 and 4; use this file instead ",
    "wherever the dose approaches the number of cells or of mucin molecules, ",
    "or wherever kaff_host_cell exceeds 1e13 /M, where the approximation ",
    "overestimates the bound fraction by orders of magnitude."
  )
  reference <- paste(
    "Gale P. Using thermodynamic parameters to calibrate a mechanistic",
    "dose-response for infection of a host by a virus.",
    "Microb Risk Anal. 2018 Apr;8:1-9.",
    "doi:10.1016/j.mran.2018.01.002. PMID 32289059. PMCID PMC7103988.",
    sep = " "
  )
  vignette <- "Gale_2018_virus_infection_doseresponse"

  paper_specific_parameters <- c(
    "kaff_host_cell",
    "kaff_mucin",
    "n_host_cell",
    "n_mucin",
    "v_intestine",
    "prob_cell_infection"
  )

  units <- list(
    time = "n/a (equilibrium dose-response model; no time dimension)",
    dosing = "virions (the ingested challenge dose enters as the DOSE_VIRUS_VIRIONS covariate column, not as a dosing event)",
    concentration = "association constants in 1/M (M = mol/dm3); n_host_cell and n_mucin are particle counts; prob_host_infection is a probability (0-1)"
  )

  covariateData <- list(
    DOSE_VIRUS_VIRIONS = list(
      description = "Ingested virus challenge dose presented to the host, as a number of virus particles",
      units = "virions",
      type = "continuous",
      no_reference = paste0(
        "The challenge dose is the model's INPUT, not a covariate acting on a ",
        "parameter: it enters the binding equilibria as a particle count that ",
        "is converted to a molar concentration, so there is no reference dose ",
        "at which its effect vanishes and nothing to centre it on."
      ),
      notes = paste0(
        "Gale 2018 writes this quantity 'Vinitial' and defines it in Table 1 ",
        "as the 'Challenge dose of virus to the host organism', an oral ",
        "exposure in microbial risk assessment. It is a COUNT of virus ",
        "particles, not a mass or a molar amount; the model converts it to a ",
        "molar concentration internally by dividing by the luminal volume ",
        "v_intestine and the Avogadro number. Figure 1 fixes it at 4.15e8 ",
        "virions (the number of susceptible epithelial cells, i.e. a 1:1 ",
        "virus:cell ratio) and varies the mucin pool around it; Figures 2 and ",
        "3 vary the dose reaching the epithelium over 1.0e3 to 4.15e11 ",
        "virions; Tables 2 and 4 use 1, 100, 1574, 10,000 and 1,574,000. The ",
        "column carries the dose BEFORE the mucin barrier, so this model ",
        "computes the surviving dose itself."
      ),
      source_name = "Vinitial"
    )
  )

  population <- list(
    species = "theoretical host (simulated mammalian intestine; epithelial cell density taken from dog kidney epithelia)",
    n_subjects = 0L,
    n_studies = 0L,
    disease_state = paste0(
      "Faecal-oral or mucosal virus infection in a generic susceptible host. ",
      "Gale 2018 motivates the model with norovirus (which binds histo-blood ",
      "group antigens on salivary decoy receptors and on mucin), with Ebola ",
      "virus glycoprotein binding TIM-1 and NPC1, with MERS-CoV binding CD26 ",
      "and with influenza A haemagglutinin binding sialylated glycans, but ",
      "fits no single virus: the association constants are the model's inputs ",
      "and are swept over the range the binding literature supports."
    ),
    dose_range = "1 to 4.15e11 virions across Figures 1 to 3 and Tables 2 and 4",
    notes = paste0(
      "NO SUBJECTS AND NO FITTED DATA. Gale 2018 is a theoretical ",
      "dose-response development for microbial risk assessment: every value ",
      "in ini() is a simulated-host geometry, a literature binding constant, ",
      "or a value the paper states it assumed for demonstration, and none was ",
      "estimated from infectivity data. The simulated host is a 100 cm length ",
      "of intestine of 1 cm radius: surface area 628.3 cm2, luminal volume ",
      "0.314 dm3. The epithelial cell density of 6.6e5 cells/cm2 is Rosen and ",
      "Misfeldt (1980) for dog kidney epithelia, giving 4.15e8 cells over that ",
      "surface, a cell concentration of 2.19e-15 M that Gale 2018 notes agrees ",
      "with the 4.1e-15 M of Nunes-Correia et al. (1999) for canine kidney ",
      "cells in influenza-binding experiments. The model assumes free virus ",
      "and mucin are homogeneously distributed along the lumen (Methods, ",
      "'Spatial heterogeneity in the model of the intestine')."
    )
  )

  ini({
    # ==================================================================
    # Gale 2018 Eq (5): Ka = [C.V] / ([Vfree][Cfree]), the equilibrium
    # ASSOCIATION constant for one virion binding one host epithelial
    # cell, in 1/M. The canonical stem for an equilibrium affinity
    # constant in reciprocal-concentration units is kaff (the register
    # entry lists 'Ka' as a source alias and directs that a paper which
    # prints the affinity constant use kaff rather than the reciprocal
    # kd); the suffix names the binding partner.
    #
    # Default 1.0e13 /M is the 'high affinity binding virus' of the
    # Table 2 / Table 4 demonstration, chosen there because it is close
    # to the 2.7e12 /M measured by Nunes-Correia et al. (1999) for the
    # high-affinity influenza A H5N1 site on canine kidney cells
    # (Table 3, Approach 1). Set it to 1.0e10 /M for the paper's 'low
    # affinity binding virus'; Figures 2 and 3 sweep 1e5 to 1e20 /M.
    # Not estimated from data: fixed().
    # ==================================================================
    kaff_host_cell <- fixed(1.0e13)
    label("Equilibrium association constant for binding of one virion to one host intestinal epithelial cell (1/M)")

    # ==================================================================
    # Gale 2018 Eq (9): Kmucin = [V.Muc] / ([Vintestine][Mucfree]), the
    # equilibrium association constant for one virion binding one mucin
    # molecule, in 1/M.
    #
    # Default 1.0e9 /M is the value used throughout the Table 2 and
    # Table 4 demonstration ('Fv is constant at 0.19 (Table 2) and is
    # calculated using Eq. (11) with a Kmucin of 109 M-1'), and is the
    # order the paper derives from lectin / glycan dissociation
    # constants acting singly ('Acting singly (i.e. using n = 1 in
    # Eq. (17)), these Kds would translate into Kmucin values of ~1010
    # M-1'). Figure 1 sweeps 1e5 to 1e22 /M. Not estimated: fixed().
    # ==================================================================
    kaff_mucin <- fixed(1.0e9)
    label("Equilibrium association constant for binding of one virion to one mucin molecule (1/M)")

    # ==================================================================
    # Gale 2018, 'The concentration of host cells in the model
    # intestine': 6.6e5 cells/cm2 (Rosen and Misfeldt 1980, dog kidney
    # epithelia) over the 628.3 cm2 surface of the simulated intestine
    # gives 4.15e8 cells, which Table 1 records as constant.
    # ==================================================================
    n_host_cell <- fixed(4.15e8)
    label("Number of susceptible cells in the host intestinal epithelium (cells)")

    # ==================================================================
    # Gale 2018 Table 1: Muctotal, the 'Total number of mucin molecules
    # in the host mucus in the host saliva and GI tract', which Figure 1
    # varies from 1.0e3 to 4.15e12 molecules against a fixed challenge
    # dose of 4.15e8 virions, i.e. mucin:virus ratios of 2.4e-6:1 to
    # 10,000:1.
    #
    # Default 4.15e9 molecules is the 10:1 mucin:virus ratio of Figure 1
    # at that fixed dose -- the ratio the Results discuss explicitly
    # ('even at Kmucin values as high as 1018 and 1020 M-1 large numbers
    # of viruses (20,330 and 180 respectively) are still free at mucin:
    # virus ratios of 10:1'). Unlike the companion approximation model,
    # this one takes the TOTAL mucin pool rather than the free-mucin
    # concentration, because retaining the pool's finite capacity is the
    # whole point of the equilibrium solve.
    # ==================================================================
    n_mucin <- fixed(4.15e9)
    label("Total number of mucin molecules in the host saliva and gastrointestinal mucus (molecules)")

    # ==================================================================
    # Gale 2018, 'The concentration of host cells in the model
    # intestine': 'a 100 cm length of host intestine with a radius of
    # 1 cm is simulated. The total surface area is therefore 628.3 cm2
    # and the volume inside the intestinal lumen is 0.314 dm3'. The
    # paper writes the unit dm3 and defines it as litres in the same
    # section ('an estimation of the volume in dm3 (i.e. litres)'), so
    # the label carries L: 1 dm3 is 1 L exactly and the value is
    # unchanged.
    # ==================================================================
    v_intestine <- fixed(0.314)
    label("Volume of the simulated intestinal lumen within which the challenge dose is diluted (L)")

    # ==================================================================
    # Gale 2018 Table 1, pcell: 'Probability that a host cell becomes
    # infected given virus has bound to its surface', explicitly 'Not
    # discussed further here' and assumed for the worked scenarios:
    # 'For the purpose of the demonstration, pcell is assumed to be 0.1,
    # i.e. a cell with bound virus has a 10% chance of successful
    # infection.' An assumed value, not a measurement: fixed().
    # ==================================================================
    prob_cell_infection <- fixed(0.1)
    label("Probability that a host cell is productively infected given a virion has bound to its surface (fraction)")

    # ==================================================================
    # The model is deterministic: Gale 2018 reports no uncertainty, no
    # between-host variability and no residual error, and Methods,
    # 'Effects of stochasticity', argues none is needed because the
    # bound counts are given integers. rxode2 requires an observation
    # declaration, so the deterministic probability is emitted with a
    # tiny placeholder additive residual, as in
    # Komatsu_2016_penicillinG_clinical_success.R and
    # Babel_2026_telisotuzumab_corneal.R.
    # ==================================================================
    addSd_prob_host_infection <- fixed(0.001)
    label("Placeholder additive residual SD on the typical-value infection probability; the source model is deterministic; no source residual (fraction)")
  })

  model({
    # Avogadro number, 6.02e23 particles per mole, the value Gale 2018
    # uses (Price and Dwek 1979) to convert the particle counts of
    # Eqs (12) and (14) into the molar concentrations of Eqs (5) and
    # (9). Dividing a count by v_intestine * avogadro gives mol/dm3.
    avogadro <- 6.02e23

    # ---- Mucin barrier, with the finite mucin pool retained ----------
    # Gale 2018 Eq (8): Vintestine + Mucfree <-> V.Muc, with
    # V.Muc = Muctotal - Mucfree (Methods) and
    # Vintestine = Vinitial - V.Muc (Eq 14). Substituting both into
    # Eq (9) and writing the bound count as y leaves a quadratic,
    #   a_mucin * y^2 - b_mucin * y + a_mucin * Vinitial * Muctotal = 0,
    # whose physical root is the smaller one (y <= min(Vinitial,
    # Muctotal), since neither partner can bind more than it has).
    # The paper reached the same equilibrium by enumerating integer
    # Mucfree values and back-calculating Kmucin at each; the closed
    # form below is that equilibrium solved forwards.
    #
    # a has units 1/particle: the association constant divided by the
    # particles-per-mole of the luminal volume.
    a_mucin <- kaff_mucin / (v_intestine * avogadro)
    b_mucin <- a_mucin * (DOSE_VIRUS_VIRIONS + n_mucin) + 1

    # Discriminant written as a_mucin^2 * (Vinitial - Muctotal)^2 +
    # 2 * a_mucin * (Vinitial + Muctotal) + 1, which is algebraically
    # identical to b^2 - 4ac but subtracts nothing, so it keeps full
    # precision at the 1:1 ratio where b^2 and 4ac nearly cancel.
    disc_mucin <-
      (a_mucin * (DOSE_VIRUS_VIRIONS - n_mucin))^2 +
      2 * a_mucin * (DOSE_VIRUS_VIRIONS + n_mucin) +
      1

    # Smaller root taken as 2c / (b + sqrt(disc)) rather than
    # (b - sqrt(disc)) / 2a, the numerically stable form when the two
    # roots are far apart (strong binding).
    n_virus_mucin_bound <-
      2 * a_mucin * DOSE_VIRUS_VIRIONS * n_mucin / (b_mucin + sqrt(disc_mucin))

    # Gale 2018 Eq (14): virus surviving the mucin barrier and reaching
    # the epithelium, and Eq (15), the fraction of the dose that does.
    n_virus_intestine <- DOSE_VIRUS_VIRIONS - n_virus_mucin_bound
    fraction_virus_free <- n_virus_intestine / DOSE_VIRUS_VIRIONS

    # ---- Epithelial binding, with the finite cell pool retained ------
    # Gale 2018 Eq (4): Cfree + Vfree <-> C.V, one virion per cell, with
    # C.V = Vintestine - Vfree (Eq 12) and Cfree = Ctotal - C.V
    # (Methods). The same quadratic as above, now in the surviving dose
    # and the cell pool.
    a_cell <- kaff_host_cell / (v_intestine * avogadro)
    b_cell <- a_cell * (n_virus_intestine + n_host_cell) + 1
    disc_cell <-
      (a_cell * (n_virus_intestine - n_host_cell))^2 +
      2 * a_cell * (n_virus_intestine + n_host_cell) +
      1
    n_cells_bound <-
      2 * a_cell * n_virus_intestine * n_host_cell / (b_cell + sqrt(disc_cell))

    # Gale 2018 Eq (13): Fc = C.V / Ctotal, the fraction of epithelial
    # cells carrying a bound virion. Saturates at min(dose, cells) /
    # cells, so at doses below the cell count it is capped by the dose
    # and at doses above it is capped at 1.
    fraction_cells_bound <- n_cells_bound / n_host_cell

    # Gale 2018 Eq (2): phost = 1 - (1 - pcell)^C.V, the probability
    # that at least one of the cells with bound virus is productively
    # infected.
    prob_host_infection <- 1 - (1 - prob_cell_infection)^n_cells_bound

    prob_host_infection ~ add(addSd_prob_host_infection)
  })
}
