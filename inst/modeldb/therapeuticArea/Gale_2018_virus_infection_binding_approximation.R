Gale_2018_virus_infection_binding_approximation <- function() {
  description <- paste0(
    "Theoretical host (simulated 1 m mammalian intestinal lumen, 0.314 dm3, ",
    "4.15e8 susceptible epithelial cells). Mechanistic dose-response model ",
    "for the probability that an ingested virus challenge dose infects the ",
    "host, calibrated by thermodynamic association constants rather than by ",
    "fitting an infectivity data set (Gale 2018, microbial risk assessment). ",
    "This is the form Gale 2018 recommends for routine risk assessment and ",
    "uses for the worked scenarios of Tables 2 and 4: the two binding ",
    "equilibria are evaluated under the NO-DEPLETION approximation, in which ",
    "the free-mucin concentration is replaced by the total mucin ",
    "concentration in Eq (11) and the free-virus concentration by the total ",
    "virus concentration reaching the epithelium in Eq (7). The surviving ",
    "fraction of the dose is 1 / (1 + kaff_mucin * conc_mucin_free) (Eq 11), ",
    "the fraction of epithelial cells with a bound virion is a Langmuir term ",
    "in the surviving virus concentration (Eq 7), and the host is infected if ",
    "at least one cell with bound virus is productively infected, each with ",
    "probability prob_cell_infection (Eq 2). There is no drug, no PK layer, ",
    "no ODE and no time dimension: the challenge dose enters as the ",
    "DOSE_VIRUS_VIRIONS covariate column. The approximation is cheap and ",
    "closed-form but has no capacity limit, so it can report a bound fraction ",
    "larger than the dose or the mucin pool allows; Gale 2018 delimits it to ",
    "kaff_host_cell up to about 1e13 /M at any dose, and to mucin:virus ratios ",
    "above 1:1 for the mucin barrier. Outside those bounds use the companion ",
    "model Gale_2018_virus_infection_binding_equilibrium, which retains both ",
    "capacities."
  )
  reference <- paste(
    "Gale P. Using thermodynamic parameters to calibrate a mechanistic",
    "dose-response for infection of a host by a virus.",
    "Microb Risk Anal. 2018 Apr;8:1-9.",
    "doi:10.1016/j.mran.2018.01.002. PMID 32289059. PMCID PMC7103988.",
    sep = " "
  )
  vignette <- "Gale_2018_virus_infection_doseresponse"

  paper_specific_parameters <- c("conc_mucin_unbound", "n_host_cell", "prob_cell_infection")

  units <- list(
    time = "n/a (equilibrium dose-response model; no time dimension)",
    dosing = "virions (the ingested challenge dose enters as the DOSE_VIRUS_VIRIONS covariate column, not as a dosing event)",
    concentration = "conc_mucin_free in M (mol/dm3) and association constants in 1/M; n_host_cell is a particle count; prob_host_infection is a probability (0-1)"
  )

  covariateData <- list(
    DOSE_VIRUS_VIRIONS = list(
      description = "Ingested virus challenge dose presented to the host, as a number of virus particles",
      units = "virions",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Gale 2018 writes this quantity 'Vinitial' and defines it in Table 1 ",
        "as the 'Challenge dose of virus to the host organism', an oral ",
        "exposure in microbial risk assessment. It is a COUNT of virus ",
        "particles, not a mass or a molar amount; the model converts it to a ",
        "molar concentration internally by dividing by the luminal volume ",
        "v_intestine and the Avogadro number. Table 2 uses 100 and 10,000 ",
        "virions and Table 4 uses 1, 1574 and 1,574,000. The column carries ",
        "the dose BEFORE the mucin barrier, so this model computes the ",
        "surviving dose itself."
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
    dose_range = "1 to 1,574,000 virions across Tables 2 and 4",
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
      "cells in influenza-binding experiments."
    )
  )

  paper_specific_compartments <- c("prob_host_infection")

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
    # affinity binding virus'. 1.0e13 /M is also the stated upper bound
    # of this approximation's validity: 'The results show that Eq. (7)
    # is appropriate to calculate Fc up to Ka values of at least 1013
    # M-1 irrespective of dose.' Not estimated from data: fixed().
    # ==================================================================
    kaff_host_cell <- fixed(1.0e13)
    label("Equilibrium association constant for binding of one virion to one host intestinal epithelial cell (1/M)")

    # ==================================================================
    # Gale 2018 Eq (9): Kmucin = [V.Muc] / ([Vintestine][Mucfree]), the
    # equilibrium association constant for one virion binding one mucin
    # molecule, in 1/M. Table 2 and Table 4: 'Kmucin (M-1) 1.0 x 109'
    # in every scenario, the paper noting that Eq (11) is appropriate at
    # that value. Not estimated: fixed().
    # ==================================================================
    kaff_mucin <- fixed(1.0e9)
    label("Equilibrium association constant for binding of one virion to one mucin molecule (1/M)")

    # ==================================================================
    # Gale 2018 Table 2 and Table 4: '[Mucfree] (M) 4.25 x 10-9'. Under
    # this approximation the FREE mucin concentration is set to the
    # TOTAL mucin concentration, which is what a host measurement
    # yields. The paper derives the value in the Results, 'Demonstration
    # of the potential application of the model': a salivary mucin mass
    # concentration of 1.7 mg/mL (Kejriwal et al. 2014), a 100-fold
    # dilution in the food or water matrix, and a mucin molecular weight
    # of 4,000,000 Da (Kesimer and Sheehan 2012). It adds that the value
    # 'is solely calculated for demonstration purposes in the absence of
    # published data', so it is an assumption rather than a measurement:
    # fixed().
    # ==================================================================
    conc_mucin_unbound <- fixed(4.25e-9)
    label("Concentration of mucin not bound to virus, approximated by the total mucin concentration (M)")

    # ==================================================================
    # Gale 2018, 'The concentration of host cells in the model
    # intestine': 6.6e5 cells/cm2 (Rosen and Misfeldt 1980, dog kidney
    # epithelia) over the 628.3 cm2 surface of the simulated intestine
    # gives 4.15e8 cells, which Table 1 records as constant and Tables 2
    # and 4 restate in the Ctotal row.
    # ==================================================================
    n_host_cell <- fixed(4.15e8)
    label("Number of susceptible cells in the host intestinal epithelium (cells)")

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
    # 'Effects of stochasticity', argues none is needed. rxode2 requires
    # an observation declaration, so the deterministic probability is
    # emitted with a tiny placeholder additive residual, as in
    # Komatsu_2016_penicillinG_clinical_success.R and
    # Babel_2026_telisotuzumab_corneal.R.
    # ==================================================================
    addSd_prob_host_infection <- fixed(0.001)
    label("Placeholder additive residual SD on the typical-value infection probability; the source model is deterministic; no source residual (fraction)")
  })

  model({
    # Avogadro number, 6.02e23 particles per mole, the value Gale 2018
    # uses (Price and Dwek 1979) to convert a virion count into the
    # molar concentration Eq (7) needs. Dividing a count by
    # v_intestine * avogadro gives mol/dm3.
    avogadro <- 6.02e23

    # ---- Mucin barrier, Eq (11) ---------------------------------------
    # Gale 2018 Eq (11): Fv = 1 / (1 + Kmucin * [Mucfree]), the fraction
    # of the dose NOT bound to mucin, obtained by substituting Eq (9)
    # into Eq (10). Setting [Mucfree] to the measurable total mucin
    # concentration is the approximation: it holds 'at low Kmucin values
    # or at high mucin: virus ratios (irrespective of Kmucin)' and fails
    # below a 1:1 mucin:virus ratio, where it can predict that 95.6% of
    # the virus is bound by a mucin pool 10,000-fold smaller than the
    # dose.
    fraction_virus_unbound <- 1 / (1 + kaff_mucin * conc_mucin_unbound)

    # Gale 2018 Eq (1): Vintestine = Fv * Vinitial, the virus surviving
    # the mucin barrier and reaching the epithelium.
    n_virus_intestine <- fraction_virus_unbound * DOSE_VIRUS_VIRIONS

    # ---- Epithelial binding, Eq (7) -----------------------------------
    # Converting the surviving virion count to mol/dm3. The
    # approximation here is that the free-virus concentration equals the
    # total virus concentration in the lumen, which Gale 2018 justifies
    # when 'the total number of virus particles, Vintestine, greatly
    # exceeds the number of host cells (Ctotal) such that [Vfree] is
    # relatively unaffected by virus binding'.
    conc_virus_unbound <- n_virus_intestine / (v_intestine * avogadro)

    # Gale 2018 Eq (7): Fc = [Vfree] / ([Vfree] + 1/Ka), the fraction of
    # epithelial cells with a bound virion. A Langmuir term with no
    # capacity limit on the virus side, so it rises above the fraction
    # the dose can physically cover once Ka exceeds about 1e15 /M.
    fraction_cells_bound <- conc_virus_unbound / (conc_virus_unbound + 1 / kaff_host_cell)

    # Gale 2018 Eq (3): C.V = Fc * Ctotal, the number of cells with
    # bound virus. It is a fraction rather than an integer under this
    # approximation, which Methods, 'Effects of stochasticity', examines
    # and concludes is not a problem because dose-response is linear at
    # low doses.
    n_cells_bound <- fraction_cells_bound * n_host_cell

    # Gale 2018 Eq (2): phost = 1 - (1 - pcell)^C.V, the probability
    # that at least one of the cells with bound virus is productively
    # infected.
    prob_host_infection <- 1 - (1 - prob_cell_infection)^n_cells_bound

    prob_host_infection ~ add(addSd_prob_host_infection)
  })
}
