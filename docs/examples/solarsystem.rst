Solar system bodies: the Apophis encounter
==========================================

The ``solarsystem`` setup places the Sun and planets at their positions
and velocities from the JPL Horizons ephemeris at a given epoch, and adds
the asteroid Apophis either as a point mass or as a body of SPH particles
or :doc:`dem grains </physics/dem>`, in time for its close approach to
the Earth on 13 April 2029.

Setting up
----------

::

   ~/phantom/scripts/writemake.sh solarsystem > Makefile
   make setup
   ./phantomsetup apophis

``phantomsetup`` retrieves the ephemeris files from the JPL server. The
ephemeris for each body is cached as ``<name>_<epoch>.txt``, so changing
the epoch downloads it again. The options in ``apophis.setup`` are::

   epoch = 2029-04-10           ! YYYY-MM-DD HH:MM:SS.fff, blank = today
   np_apophis = 10000           ! 0=no Apophis, 1=point mass, n=particles
   apophis_only = F             ! only add Apophis (no Sun or planets)
   asteroids = F                ! distant minor bodies as dust particles
   add_mars_moons = F           ! Phobos and Deimos as point masses

   # apophis
   rperi_apophis = 0 km         ! pericentre distance from the Earth (0=ephemeris)
   rho_apophis = 2.700          ! bulk density in g/cm^3
   apophis_spin_period = auto   ! from the ephemeris, 0=no spin, e.g. 10 hr
   apophis_spin_long = 250.     ! ecliptic longitude of the spin axis (deg)
   apophis_spin_lat = -75.      ! ecliptic latitude of the spin axis (deg)
   apophis_shape_file = sphere  ! sphere, or a .obj shape model
   use_dem = F                  ! dem grains instead of SPH particles
   relax = T                    ! relax Apophis into equilibrium

Options that do not apply are left out of the file: for example
``rperi_apophis`` without planets, or the shape and relaxation options
when Apophis is a point mass.

The encounter
-------------

The setup prints the encounter with the Earth: the pericentre distance,
eccentricity, initial separation and relative velocity, and the fluid
Roche limit. ``rperi_apophis`` (e.g. ``6 earthr``) changes the pericentre
distance by changing only the impact parameter, keeping the speed relative
to the Earth (and hence v_inf), to make the encounter closer or wider than
the real one.

The radius of Apophis comes from the ephemeris (0.17 km); its mass follows
from ``rho_apophis`` and the volume.

Spin
----

With ``apophis_spin_period = auto`` the period is the rotation period in
the ephemeris (30.56 hr). The spin axis is given by its ecliptic longitude
and latitude, as spin poles are reported in the literature; the defaults
are the angular momentum of the tumbling rotation of Apophis (Pravec et al.
2014). The setup prints the spin rate as a fraction of the spin limit of a
fluid body, and the angles between the spin axis and the normals to the
orbit about the Sun and about the Earth (Apophis rotates retrograde, at
167 degrees to its heliocentric orbit). A point-mass Apophis is given the
spin angular momentum of a uniform sphere.

Apophis made of particles
-------------------------

With ``np_apophis > 1`` the point mass is replaced by a body of particles
with the same position, velocity and spin, set up by ``set_asteroid``:

- SPH particles (``use_dem = F``): a uniform-density body with the
  Tillotson equation of state (``ieos = 23``), whose reference density
  ``rho_0`` is set to the density of the body, so it starts neither in
  tension nor compressed;
- dem grains (``use_dem = T``): a rubble pile, see :doc:`/physics/dem`.

The shape is a sphere, or a closed ``.obj`` mesh (e.g. a radar shape
model) scaled to the volume-equivalent radius. The code looks for the
mesh in the current directory, then in ``~/phantom/data/shape_models``.
With ``relax = T``, particles in a sphere enclosing the shape are relaxed
(dem grains in the rotating frame if the body spins) and then cut to the
shape.

Moons of Mars
-------------

``add_mars_moons = T`` adds Phobos and Deimos as point masses, at their
heliocentric positions and velocities from the ephemeris. The sink-sink
timestep resolves the orbit of each bound pair, so the moons keep their
orbits about Mars while Mars orbits the Sun.

Related utilities
-----------------

- ``MODFILE=moddump_shape.f90`` crops a body (e.g. a relaxed rubble
  pile) to a shape and sets its bulk density.
- ``MODFILE=moddump_addflyby.f90`` sends a perturber past a body; if the
  dump has no sink particles, the particles themselves are the primary.
- ``ANALYSIS=analysis_rubblepile.f90`` writes ``rubblepile.ev`` with the
  semi-axes, axis ratios, bulk density, packing fraction, spin period and
  axis, and bound mass fraction of the body in each dump.
