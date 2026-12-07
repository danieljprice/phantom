
Running a simulation with stellar wind and dust formation
=========================================================

The wind and dust formation algorithms are described in `Siess et al. (2022)`, and algortihms for the radiation field in `Esseldeurs et al. (2023)`

If you find a bug, please send me an email at lionel.siess@ulb.be


Initial setup
-------------

Note that given the mass loss rate and particle mass, spheres of particles will be periodically injected, meaning that the number of particles in the simulation will keep increasing.

::

   $PHANTOM_DIR/scripts/writemake.sh wind > Makefile
   make; make setup
   ./phantomsetup wind

For an isothermal wind, use SETUP=isowind

::

   $PHANTOM_DIR/scripts/writemake.sh isowind > Makefile
   make; make setup
   ./phantomsetup wind


The first time it is run, ``phantomsetup`` asks for the number of stars, the type of wind, and then the properties of each star.
For each star you first choose a preset, which sets the defaults for the questions that follow (press return to keep a default):

- an AGB star (1.2 Msun, Teff=3000 K, Rstar=1 au, Mdot=1e-7 Msun/yr), the default for the first star;
- a hot star with a trans-sonic wind (1.2 Msun, L=2e4 Lsun, Rstar=2 au, Mdot=1e-5 Msun/yr, no wind velocity);
- a main-sequence star without a wind (1 Msun, L=1 Lsun, Rstar=1 Rsun), the default for companions.

You are then asked for the mass, accretion radius, luminosity, effective temperature and radius and, if the star has a wind,
the wind velocity, temperature, acceleration parameter alpha and the equatorial velocity of the star.
Values with units can be given with their units (e.g. ``1.2 msun``, ``2 au``, ``1e-7 msun/yr``, ``10 km/s``).
For a binary you are asked for the semi-major axis, eccentricity and initial true anomaly (180, i.e. apastron, by default);
a hierarchical system gets default orbits that you edit in the .setup file. Finally you are asked how to set the resolution (see below).

At the end of these instructions, a wind.setup and wind.in file are created. Each file contains specific options that are described below.
Edit them and rerun ``./phantomsetup wind`` to get to the final setting.

Content of the .setup file
--------------------------

::

   # input file for wind setup routine
   # stars are point masses: set two of lum, Teff and Rstar (the third is derived)

   # how many bodies
                 nstars =           1    ! number of bodies to add (0-10)

   # options for body 1
              iprofile1 =           0    ! 0=Sink,1=Unif,2=Poly,3=Dens,4=KEPL,5=MESA,6=Piec
                 Mstar1 =    1.6 msun    ! mass of body 1 (code units or e.g. 1 msun)
                  hacc1 =      2.5 au    ! accretion radius for sink (=0.0 for softened potential)
                   lum1 =   7250 lsun    ! luminosity (e.g. 1e4 lsun, 0=from Teff and Rstar)
                  Teff1 =       0.000    ! effective temperature (K, 0=from lum and Rstar)
                 Rstar1 =    2.517 au    ! stellar radius (e.g. 1 au, 0=from lum and Teff)
                  mdot1 =  3e-06 msun/yr   ! wind mass loss rate (e.g. 1e-7 msun/yr, 0=no wind)
                 vwind1 =   16.5 km/s    ! wind velocity (e.g. 10 km/s, 0=trans-sonic)
                  Rinj1 =           0    ! wind injection radius (e.g. 2 au, 0=Rstar)
                 Twind1 =       1500.    ! wind temperature (K, 0=Teff)
                 alpha1 =       0.000    ! wind acceleration parameter (0=no accel,1=no gravity)
                   veq1 =      0 km/s    ! equatorial rotation velocity (e.g. 10 km/s)
      pulsation_period1 =      0 days    ! pulsation period (e.g. 300 days, 0=none)
      jet_opening_angle1 =       0.000    ! half opening angle of polar jets (deg, 0=none)

   # resolution of the winds
            iresolution =           0    ! particle mass from 0=particle_mass,1=particles_per_shell,2=sonic point (of the first star with a wind)
          particle_mass =  1e-11 msun    ! particle mass (e.g. 1e-10 msun)
     wind_shell_spacing =       1.000    ! desired ratio of shell spacing to particle spacing
           rfill_domain =        0 au    ! outer radius of the background wind set at t=0 (e.g. 10 au, 0=none)

   # equation of state
             wind_gamma =       1.300    ! adiabatic index (initial if Krome chemistry used)

The .setup file contains the properties of each star and of its wind, the orbit if there is a companion, and the resolution.
The stars are set up in the same way, and with the same options, as the point mass stars of ``SETUP=binary`` (``iprofile = 0``); the wind setup adds the presets and the equation of state of the wind.
Each star is a sink particle. Its properties, e.g. its luminosity, are used to calculate the radiation pressure.
Companions are added by increasing ``nstars``. Each extra star gets its own block of options (``Mstar2``, ``hacc2``, ...), and star i is sink particle i.
For ``nstars = 2`` the orbit is given by the generic orbit options (``itype``, ``a``, ``e``, ``i``, ``O``, ``w``, ``f``), where the semi-major axis can be given with units (e.g. ``a = 143 au``).
For ``nstars >= 3`` the stars are placed in a hierarchical system set by the ``hierarchy`` string and the orbit of each level (e.g. ``1_a``, ``12_e``). Star i is the i-th label in the hierarchy string, so the order of the string sets the order of the stars (see :doc:`hierarchicalsystems` for the hierarchical labels).
All orbits start at apastron by default (true anomaly ``f = 180``).
Any of the stars can have a wind (set ``mdot > 0``), and each wind is computed from the 1D wind profile of its own star.
The other wind options of a star, and its luminosity, effective temperature and radius, are only written to the .setup file
when it has a wind, so stars without a wind have the same options as in ``SETUP=binary``.

The wind of each star is set by (for star 1):

- ``mdot1``: the mass loss rate. This is an input and is never changed by the code.
- ``vwind1``: the wind velocity at the injection radius. Set it to zero for a trans-sonic wind, where the code finds the velocity from the 1D wind solution.
  This needs a high wind temperature (coronal wind, > 10,000 K) so that the pressure gradient can overcome the stellar gravity.
  Each star can have either kind of wind.
- ``Twind1``: the wind temperature at the injection radius. Zero means the stellar effective temperature is used.
- ``Rinj1``: the radius at which the wind is injected (e.g. ``2.5 au``). Zero means
  the wind is injected at the stellar radius ``Rstar1``, and the wind is never injected inside the accretion radius.
  A larger value injects the wind above the photosphere; the stellar radius used for the dust temperature and radiation is
  still computed from the luminosity and effective temperature.

The following options of a star with a wind are off unless switched on in the .setup file (technical details can be found in `Siess et al. (2022)`):

- ``pulsation_period1`` (e.g. ``300 days``, 0 = none) and ``piston_velocity1`` (e.g. ``3 km/s``): a pulsating inner boundary.
- ``jet_opening_angle1`` (degrees, 0 = none) and ``jet_edge_velocity1`` (e.g. ``100 km/s``): polar jets, from any star with a wind.
- ``B_r1`` (G, MHD only, always written): the radial magnetic field of the wind at the stellar radius ``Rstar1``.

The magnetic field of the wind is a split monopole (Parker 1958; Weber & Davis 1967), the field of the open field lines of a star dragged out by its wind.
The radial field, :math:`\pm B_r (R_\star/r)^2`, points away from the star in the northern hemisphere and towards it in the southern hemisphere
(about the rotation axis of the star, or the z-axis if it does not rotate), so there is no net magnetic flux.
The rotation of the star winds the field into a Parker spiral,

.. math::

      \frac{B_\phi}{B_r} = \frac{v_\phi - \Omega r \sin\theta}{v_r},

where :math:`\Omega` is the angular velocity at the injection radius. The field depends only on :math:`r` and :math:`\theta`, so it is divergence-free.

The wind is a property of the stars (sink particles), so it needs no compile-time option or .in file option, works with MPI,
and is stored in the dump files.

Note also that

.. math::

      \textrm{lum} = 4\pi\times\textrm{Rstar}^2\times\sigma\times\textrm{Teff}^4

so you provide 2 out of these 3 variables and the third, if set to zero, is computed from the formula above.
If you provide all three, the luminosity and stellar radius are kept, the effective temperature is recomputed,
and a warning is given if it differs from the value you provided.
Stars without a wind only need these if the sink particles radiate (``isink_radiation > 0`` in the .in file).

Choosing the resolution
-----------------------

The particle mass sets the resolution. Particles are injected in spherical shells, and the distance between shells is kept close to the
distance between particles on a shell, so the particles are spaced evenly in all directions. The particle spacing at the injection radius is then

.. math::

      \Delta \approx \left(\frac{m}{\rho}\right)^{1/3}, \qquad \rho = \frac{\dot{M}}{4\pi R^2 v},

where :math:`m` is the particle mass, :math:`\dot{M}` the mass loss rate, :math:`v` the injection velocity and :math:`R` the injection radius.
A smaller particle mass resolves the density profile of the wind better. To change the resolution, e.g. for a convergence study, change the particle mass
by a factor of 8 (or 10), which changes the linear resolution :math:`\Delta` by a factor of 2. The number of particles per shell, :math:`N \approx 4\pi R^2/\Delta^2`,
follows from the particle mass:

.. math::

      N = \left(\frac{\sqrt{4\pi}\, s\, R\, \dot{M}}{m\, v}\right)^{2/3},

where :math:`s` is ``wind_shell_spacing``. Shells are injected every :math:`\Delta t = m N / \dot{M}`.
The only constraint is that the wind must be resolved azimuthally: a warning is given if there are fewer than 12 particles per shell.

The particle mass is set only by ``phantomsetup``, using ``iresolution``. These options are written with the stars
(also in ``SETUP=binary``) when any star has a wind; the particle mass options only when no star is made of gas particles:

- ``iresolution = 0`` (recommended, the default): give the particle mass directly, ``particle_mass`` (e.g. ``1e-10 msun``). All stars with winds share this one particle mass.
- ``iresolution = 1``: give the number of particles per shell of the wind of the first star with a wind, ``particles_per_shell``, and the particle mass is computed from the formula above.
- ``iresolution = 2``: give the number of particle spacings between the injection radius and the sonic point, ``nzones_sonic_point``. This ensures the acceleration zone of a trans-sonic wind is resolved. It solves the 1D wind equations, and is only available for a trans-sonic (``vwind = 0``), non-isothermal wind.

``phantomsetup`` prints the particle mass and, for each star with a wind, the number of particles per shell, so you can check the resolution before running.
The number of particles per shell is stored on each star (sink particle) and is not changed during the run.
Since it must be an integer, the actual shell spacing differs slightly from ``wind_shell_spacing``; it is printed at the start of the run.
``wind_shell_spacing``, the ratio of the distance between two consecutive shells to the distance between two particles on a shell, should be kept close to unity.
``rfill_domain`` fills the domain up to this radius with the 1D wind solution when each wind starts, which can limit the effect of the initial conditions.
``phantomsetup`` integrates the 1D wind solution out to this radius and stores the number of shells needed on each star.
For example, for the star above, decreasing the particle mass by successive factors of 8:

================= ======================= ====================== =======================
particle mass     particles per shell     time between shells    particles per 1000 yr
================= ======================= ====================== =======================
1.9e-9 Msun       252                     0.16 yr                1.6e6
2.4e-10 Msun      1008                    0.08 yr                1.3e7
3.0e-11 Msun      4032                    0.04 yr                1.0e8
3.8e-12 Msun      16128                   0.02 yr                8.0e8
================= ======================= ====================== =======================

Migrating old input files
~~~~~~~~~~~~~~~~~~~~~~~~~

The wind is now a property of each star (sink particle), set in the .setup file, so the wind options in old .in and .setup files
are no longer read. ``phantom`` and ``phantomsetup`` stop with a pointer to this section if they find them.
Calculations started with an older version cannot be continued: set them up again with a new .setup file, using the tables below.

Old .setup files (``primary_mass``, ``secondary_mass``, ..., ``icompanion_star``) are replaced by the options of each star:

=========================================================== ==========================================================================
Old .setup setting                                          New setting
=========================================================== ==========================================================================
``icompanion_star = 0, 1, 2``                               ``nstars = 1, 2, 3`` (a triple uses the hierarchical orbit options)
``primary_mass``, ``primary_racc``                          ``Mstar1``, ``hacc1`` (with units, e.g. ``1.2 msun``, ``0.25 au``)
``primary_lum``, ``primary_Teff``, ``primary_Reff``         ``lum1``, ``Teff1``, ``Rstar1``
``primary_mdot``, ``primary_vwind``, ``primary_wind_temp``  ``mdot1``, ``vwind1``, ``Twind1``
``primary_Rinj``, ``primary_alpha``, ``primary_veq``        ``Rinj1``, ``alpha1``, ``veq1``
``secondary_*``                                             the same options for star 2 (``Mstar2``, ...)
``semi_major_axis``, ``eccentricity``, ``true_anomaly``     ``a``, ``e``, ``f`` (with ``w = 0`` for the same orientation)
``mass_of_particles`` (Msun)                                ``iresolution = 0``, ``particle_mass`` (e.g. ``1e-10 msun``)
=========================================================== ==========================================================================

The wind options in old .in files set the wind of the first star and the resolution:

=========================================================== ==========================================================================
Old .in setting                                             New setting in the .setup file
=========================================================== ==========================================================================
``wind_mass_rate``, ``wind_velocity``, ``wind_temperature`` ``mdot1``, ``vwind1``, ``Twind1``
``wind_inject_radius``                                      ``Rinj1``
``wind_type = 1`` or ``sonic_type = 1``                     ``vwind1 = 0`` (trans-sonic wind)
``wind_type = 2`` (``pulsation_period``, ...)               ``pulsation_period1``, ``piston_velocity1``
``wind_type = 3`` (``jet_opening_angle``, ...)              ``jet_opening_angle1``, ``jet_edge_velocity1`` (for any star)
``B_r``                                                     ``B_r1``, now the field at the stellar radius of a split monopole
``rfill_domain``, ``wind_shell_spacing``                    the same options (``rfill_domain`` with units, e.g. ``10 au``)
``outer_boundary``                                          ``rkill`` in the .in file (centred on the origin rather than on
                                                            the centre of mass of the stars)
``iboundary_spheres``, ``nfill_domain``                     removed: always 5 boundary shells, and the background shells are
                                                            set from ``rfill_domain``
``INJECT_PARTICLES=yes`` in the Makefile                    no longer needed
=========================================================== ==========================================================================

The resolution parameter ``iwind_resolution`` changed its meaning over time. The equivalent settings are:

=========================================================== ==========================================================================
Old setting                                                 New setting
=========================================================== ==========================================================================
``iwind_resolution = q`` (before January 2025)              ``iresolution = 1``, ``particles_per_shell = 40q(q-1)+12``,
                                                            i.e. 252 for q=3, 492 for q=4, 812 for q=5. Shells are now
                                                            Fibonacci spheres instead of icosahedra, so results agree
                                                            statistically but not bit for bit.
``iwind_resolution = N`` (from January 2025)                ``iresolution = 1``, ``particles_per_shell = N``. Runs between
                                                            March 2025 and this change usually used N+1 particles per
                                                            shell and a mass loss rate multiplied by ((N+1)/N)^(3/2);
                                                            the run log shows both (``Mdot [Msun/yr] : ... --> ...``).
                                                            Set both to those values to reproduce such runs exactly.
``iwind_resolution = 0``, ``wind_type = 0``                 ``iresolution = 0`` with the same ``particle_mass``.
``iwind_resolution = 0``, ``wind_type = 1``                 ``iresolution = 2``, ``nzones_sonic_point = 8``, ``vwind1 = 0``.
=========================================================== ==========================================================================

Content of the .in file
-----------------------

Options controlling particle injection
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

::

   # options for injecting/removing particles
                  rkill =         30.    ! deactivate particles outside this radius (<0 is off)

Particles that go beyond ``rkill`` (in code units, i.e. au) are removed, to limit the number of particles.
``phantomsetup`` sets ``rkill = 30`` unless it is already set in the .in file.


Options controlling dust
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

::

   # options controlling dust
          idust_opacity =           2    ! compute dust opacity (0=off,1=on (bowen), 2 (Gail))
              kappa_gas =   2.000E-04    ! constant gas opacity (cm²/g)
          wind_CO_ratio =       2.000    ! wind initial C/O ratio

::

          idust_opacity =           2    ! compute dust opacity (0=off,1=on (bowen), 2 (Gail))

set the type of dust formalism. Nucleation is only available with ``idust_opacity = 2``

::

              kappa_gas =   2.000E-04    ! constant gas opacity (cm²/g)

default gas opacity. Only activated if ``idust_opacity > 0``

::

          wind_CO_ratio =       2.000    ! wind initial C/O ratio

set the C/O ratio of the ejected wind material. For the moment only C-rich chemistry (C/O > 1) is implemented. Option only available with ``idust_opacity = 2``


Options controlling radiation pressure from sink particles
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

::

   # options controling radiation pressure from sink particles
        isink_radiation =           3    ! sink radiation pressure method (0=off,1=alpha,2=dust,3=alpha+dust)
              alpha_rad =       1.000    ! fraction of the gravitational acceleration imparted to the gas
             iget_tdust =           1    ! dust temperature (0:Tdust=Tgas 1:T(r) 2:Flux dilution 3:Lucy 4:MCfost)
        iray_resolution =          -1    ! set the number of rays to 12*4**iray_resolution (deactivated if <0)
              tdust_exp =         0.5    ! exponent of the dust temperature profile

::

        isink_radiation =           3    ! sink radiation pressure method (0=off,1=alpha,2=dust,3=alpha+dust)

set how radiation pressure is accounted for. The star's effective gravity is given by

.. math::

              g_\mathrm{eff} = \frac{Gm}{r^2} \times (1-\alpha_\mathrm{rad}-\Gamma)

alpha is an ad-hoc parameter that allows the launching of the wind in case of a cool wind for example when dust is not accounted for.
Gamma is the Eddington factor that depends on the dust opacity. gamma is therefore <> 0 only when dust is activated (``idust_opacity > 0``)::

              alpha_rad =       1.000    ! fraction of the gravitational acceleration imparted to the gas

parameter entering in the above equation for the effective gravity::

             iget_tdust =           1    ! dust temperature (0:Tdust=Tgas 1:T(r) 2:Flux dilution 3:Lucy 4:MCfost)

defines how the dust temperature is calculated. By default one assumes Tdust = Tgas but other options are available as well.
Options 1-3 use analytical prescriptions, and option 4 uses full 3D RT using the MCfost code (under development!)::

        iray_resolution =          -1    ! set the number of rays to 12*4**iray_resolution (deactivated if <0)

If ``iget_tdust = 1-3``, the dust temperature profile is then given by an analytical prescription.
In these prescriptions (see `Esseldeurs et al. (2023)`), there is directional dependance, where the resolution of this directional dependance is set by iray_resolution.

::

              tdust_exp =         0.5    ! exponent of the dust temperature profile

If ``iget_tdust = 1``, the dust temperature profile is then given by

.. math::

              T_\mathrm{dust}(r) = T_\mathrm{star}*(R_\mathrm{star}/r)^\textrm{tdust_exp}

where T_star and R_star are the stellar (effective) temperature and radius as defined in the .setup file



**Have fun :)**
