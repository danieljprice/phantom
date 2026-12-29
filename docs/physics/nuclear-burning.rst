Nuclear burning
===============

Phantom can evolve the nuclear composition of each gas particle and add the
energy released to the internal energy, using a small nuclear reaction network.
The main application is hydrogen and helium shell burning in stars.

The network
-----------

The network (``src/main/nuclear_network.f90``) has 8 species: h1, he3, he4, c12,
n14, o16, ne20 and mg24. Short-lived intermediate nuclei are assumed to be in
equilibrium, so that each reaction in the network is a chain which proceeds at the
rate of its slowest link:

.. list-table::
   :header-rows: 1

   * - Reaction in the network
     - Rate from
   * - 3 h1 → he3
     - p(p,e\ :sup:`+`\ ν)d
   * - 2 he3 → he4 + 2 h1
     - he3(he3,2p)he4
   * - he3 + he4 + h1 → 2 he4
     - he3(he4,γ)be7
   * - c12 + 2 h1 → n14
     - c12(p,γ)n13
   * - n14 + 2 h1 → c12 + he4, or → o16
     - n14(p,γ)o15, branching from n15(p,α)c12 and n15(p,γ)o16
   * - o16 + 2 h1 → n14 + he4
     - o16(p,γ)f17
   * - 3 he4 → c12
     - triple alpha
   * - c12 + he4 → o16
     - c12(α,γ)o16
   * - n14 + 3/2 he4 → ne20
     - n14(α,γ)f18, with the products counted as ne20
   * - o16 + he4 → ne20
     - o16(α,γ)ne20
   * - ne20 + he4 → mg24
     - ne20(α,γ)mg24
   * - 2 c12 → ne20 + he4
     - c12 + c12, all channels

The reaction rates are the fits from the `JINA REACLIB <https://reaclib.jinaweb.org>`__
database (Cyburt et al. 2010), which should be cited along with Phantom if you use this
module. The table of coefficients in the source file was written by
``scripts/reaclib2phantom.py`` from the REACLIB library file, and the source of each fit is given there. Adding a reaction means
adding its fit to the table and a column to the table of reactions.

Things to be aware of:

- screening uses the weak (Debye-Hückel) or strong (ion sphere) formula of
  Salpeter (1954), whichever gives the smaller correction
- the energy released is the change in rest mass, using atomic masses from the 2020
  atomic mass evaluation, less the mean energy of the neutrinos emitted in the weak
  decays in each chain. Thermal neutrino losses are not included
- reverse reactions (photodisintegration) are not included, so the network should not be
  used above :math:`10^9` K. At higher temperatures the rates are evaluated at :math:`10^9` K
- the timestep is limited so that burning cannot change the thermal energy of a particle
  by more than a fraction ``C_cool`` in one step
- each burn is performed at fixed density and temperature over the timestep,
  using a linearly implicit method with sub-stepping
- there is no burning below :math:`10^6` K
- there is no burning inside the softening radius of a sink particle. This is
  because the gas there is not physical when a sink particle is used to replace
  the core of a star, see :doc:`/examples/softstar`

Summed over the zones of a MESA model of a thermally pulsing AGB star, the network
gives a hydrogen shell luminosity within 2 per cent, and a helium shell
luminosity within about 10 per cent, of the values from the much larger network
used in the MESA calculation. The energy generation rate also agrees to better than
10 per cent with the ``aprox8`` network of Timmes (1999) for the pp chain, the CNO cycle,
the triple alpha reaction and carbon burning. This comparison is part of the unit tests.

Switching it on
---------------

Nuclear burning is a runtime option in the input file::

   inuclear =           1    ! nuclear burning (0=off, 1=H and He burning network)

The energy equation must be evolved, i.e. it does not work with ISOTHERMAL=yes.
Nuclear burning is not implemented in general relativity (GR=yes).
The mass fractions of the 8 species are stored on the particles only when
burning is switched on, or when they were set by the setup routine, and are written
to the dump files with the labels ``h1``, ``he3``, ``he4``, ``c12``, ``n14``,
``o16``, ``ne20`` and ``mg24``.

The total nuclear luminosity is written to the ``.ev`` file in code units, split
into the contribution from particles which contain hydrogen (``Lnuc H``)
and those which do not (``Lnuc noH``).

Setting the composition
-----------------------

When setting up a star from a MESA, Kepler or ATON profile with ``use_var_comp = T``
(see :doc:`/examples/softstar`), the species are interpolated onto the particles
from the columns of the profile with the same names as the species (``h1``, ``he4``,
``c12`` and so on). Mass in isotopes that are not in the network is added to mg24,
so that the mass fractions sum to one. Hydrogen and helium are also recognised under the
column names used for X and Y. The species are only set by the setup routine
if the profile contains columns for h1, he4 and at least one of the metals in the
network. Otherwise a message is printed, and the species are set at the start of
the run as described below.

If burning is switched on for a dump file that does not contain the species, they
are set from the hydrogen fraction and metallicity of each particle, assuming a
solar mix of metals. The same is done for particles injected during the calculation.

Composition and the equation of state
-------------------------------------

The hydrogen fraction and metallicity sent to the equation of state (see
:doc:`composition`) are updated from the species as they burn. The gas plus radiation
plus recombination equation of state (``ieos=20``) assumes that metals contribute half a
particle per unit atomic mass, which is not true for fully ionised carbon and oxygen:
in helium- and carbon-rich layers this gives an error of more than 10 per cent
in the temperature at a given pressure, and a much larger error in the burning rate.
For this equation of state the ``metallicity`` stored on the particles is therefore the value which
reproduces the mean molecular weight of the fully ionised mixture, rather than
the true mass fraction of metals. The true composition is always available
from the species mass fractions.

Electron degeneracy is not included in any of the equations of state that can be
used with radiation, so the temperature is overestimated where the gas is degenerate.

Things to be aware of when burning in stars
-------------------------------------------

- the burning rates are extremely sensitive to temperature, so check the luminosity
  of each burning region in the ``.ev`` file against the stellar evolution model
- burning shells are thin, so need adaptive particle refinement to be resolved
  (see :doc:`/user-guide/apr_guide`)
- the dynamical time in burning shells around a compact core is a few seconds, so that
  a force imbalance of a few per cent after relaxing the star during setup gives
  velocities of order 100 km/s within seconds. Evolve the star with velocity damping
  (``idamp = 2``, with ``tdyn_s`` set to the dynamical time of the shells rather than of
  the whole star) for several dynamical times of the shells before switching the damping off

Unit tests
----------

The unit tests of the network are run with::

   make SETUP=test phantomtest && ./bin/phantomtest nuclear
