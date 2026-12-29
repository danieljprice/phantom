Discrete element method (dem)
=============================

Phantom can model granular material as rigid spherical grains that
interact through contact forces, using the soft-sphere discrete element
method of Schwartz, Richardson & Michel (2012). Grains are a separate
particle type (``idem``) that feels self-gravity, sink particles and
external forces like any other particle, so rubble piles can orbit,
spin and be torn apart in the same calculation as SPH bodies and point
masses.

Grains
------

Each grain is a sphere whose radius is set by its smoothing length,
:math:`R = \tfrac{1}{2} R_{\rm kern} h`, so that two grains are in
contact when :math:`|r_{ij}| < R_i + R_j`, which the neighbour search
always finds. All grains have the same mass, ``massoftype(idem)``, and
carry a spin angular momentum, so they rotate under tangential forces.
Grains have no density, and are skipped by the density calculation;
gas and grains can be mixed in the same calculation.

Contact forces
--------------

Two overlapping grains feel

- a normal spring and dashpot, with stiffness ``kn_cgs`` and damping set
  by the normal coefficient of restitution ``epsilon_n_dem``;
- a tangential spring with a Coulomb limit ``mu_s`` (the static friction
  coefficient), with damping from ``epsilon_t_dem``;
- rolling and twisting resistance, ``mu_r`` and ``mu_t``, with the grain
  shape parameter ``beta_dem`` (Zhang et al. 2017);
- cohesion, ``cohesion_pa``, from granular bridges between grains.

These options are in the dem section of the ``.in`` file. Friction keeps
a history of each contact, so it currently needs ``MPI=no``;
frictionless grains work with MPI. The contact history is not written to
dumps, so it restarts from zero.

Choosing the stiffness
----------------------

The spring stiffness ``kn_cgs`` sets the contact timestep,
:math:`\Delta t \propto \sqrt{m/k_n}`, and how far grains overlap under
load. A real rock would make the timestep far too small, so the
stiffness is a numerical choice: it should be stiff enough that grains
overlap by at most about 1 per cent of their radius under the loads in
the problem (self-gravity, spin, impacts), and no stiffer. When setting up
a rubble pile, ``kn_cgs`` is raised if needed so that grains overlap by
less than about 1 per cent under the central pressure of the body,
:math:`(2\pi/3) G \rho^2 R^2`; the largest overlap is reported, with a
warning above 1 per cent. Raise ``kn_cgs`` further for fast impacts.

Typical values for regolith and boulder-sized grains are a static
friction coefficient ``mu_s`` of 0.5 to 0.9 (friction angles of 27 to
42 degrees), coefficients of restitution of 0.2 to 0.5, and cohesion
from 0 to a few hundred Pa.

Setting up rubble piles
-----------------------

A rubble pile is a uniform-density body in ``set_star`` with the option
``dem = T``, in any of the shapes of ``set_shape`` (sphere, cylinder,
ellipsoid, box or a ``.obj`` mesh). ``set_asteroid`` is a short interface
to ``set_star`` with defaults suited to an asteroid.
Without relaxation, grains fill the shape on a close-packed lattice,
just touching (a packing fraction of 0.74). With relaxation, grains
are placed at random in a sphere enclosing the shape, relaxed under
self-gravity and contacts by the same asynchronous shifting used to
relax stars (with friction and cohesion off, and in the rotating frame
if the body spins), then cropped to the shape, giving a random packing
fraction of about 0.6. The grain mass is set so the body has the
requested mass or bulk density.

The same body is set up instead as SPH particles with ``dem = F``
(for example with the Tillotson equation of state), from the same shape,
radius, mass and number of particles and with the same spin and
placement, so the two methods can be compared directly. See
:doc:`/examples/solarsystem`.
