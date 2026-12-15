.. _input_file:

Inputs
======

The T3D input file
------------------

The T3D input file is parsed with `toml <https://github.com/ToruNiina/toml11>`_. Input file names should be suffixed with ``.in``, such as ``example.in``. Such an input file can be run via

.. code-block:: bash

  t3d example.in

Example input files can be found in the :ref:`quickstart` pages, and in the ``tests/regression`` `directory <https://bitbucket.org/gyrokinetics/t3d/src/main/tests/regression/>`_ in the T3D repository.

A typical input file will be of the form

.. code-block:: toml

  [grid]
  N_radial = 9
  ...

  [time]
  ...

  ...

All parameters belong to particular groups, e.g. ``[grid]`` or ``[time]``, etc. 

In the following we describe each possible input parameter in each group. In practice, many of these parameters can be left unspecified so that default values are used.

grid
++++

The ``[grid]`` group controls the radial grid used for the calculation, as well as the choice of radial coordinate.

.. list-table::
   :widths: 20 20 50 10
   :width: 100
   :header-rows: 1

   * - Group
     - Variable
     - Description
     - Default
   * - ``[grid]``
     - ``N_radial``
     - The number of radial grid points where profiles (e.g. density, temperature) will be evolved.
     - 10
   * - ``[grid]``
     - ``flux_label``
     - Choice of radial coordinate (rho). Can be either 'torflux' (rho = sqrt(toroidal_flux/toroidal_flux_LCFS)) or 'rminor' (rho = r/a, the normalized minor radius).
     - 'torflux'
   * - ``[grid]``
     - ``rho_edge``
     - Largest value of normalized rho on the grid; must be in (0, 1].
     - 0.8
   * - ``[grid]``
     - ``rho_inner``
     - Smallest value of rho on the grid (currently not available as an input).
     - :math:`\texttt{rho_edge}/(2\,\texttt{N_radial}-1)`

time
++++

The ``[time]`` group contains parameters pertaining to the timestepping and Newton iteration.

.. list-table::
   :widths: 20 20 50 10
   :width: 100
   :header-rows: 1

   * - Group
     - Variable
     - Description
     - Default
   * - ``[time]``
     - ``dtau``
     - The initial timestep size.
     - 0.5
   * - ``[time]``
     - ``t_max``
     - End time. Use this or ``N_steps`` to control the length of the simulation.
     - 1000
   * - ``[time]``
     - ``N_steps``
     - Number of timesteps. Use this or ``t_max`` to control the length of the simulation.
     - 1000
   * - ``[time]``
     - ``alpha``
     - Implicitness parameter (1.0 -> fully implicit, 0.0 -> fully explicit)
     - 1.0
   * - ``[time]``
     - ``max_newton_iter``
     - Maximum number of Newton iterations 
     - 4
   * - ``[time]``
     - ``newton_threshold``
     - Stop Newton iteration when rms_err < ``newton_threshold`` and advance to next timestep
     - 0.02
   * - ``[time]``
     - ``newton_tolerance``
     - Allow advance to next timestep if rms_err < ``newton_tolerance`` after ``max_newton_iter``, even if rms_err > ``newton_threshold``
     - 0.1
   * - ``[time]``
     - ``dtau_adjust``
     - Adjustment factor when decreasing timestep, so that dtau_new = dtau_old/``dtau_adjust``
     - 2.0
   * - ``[time]``
     - ``dtau_increase_threshold``
     - Increase timestep by factor of 2 if rms_err < ``dtau_increase_threshold``
     - ``newton_threshold``/4
   * - ``[time]``
     - ``dtau_max``
     - The maximum allowable timestep size.
     - 10.0
   * - ``[time]``
     - ``use_SI``
     - Interpret ``dtau``, ``dtau_max``, and ``t_max`` as seconds. The timestep factor and RMS thresholds remain dimensionless.
     - False
   * - ``[time]``
     - ``max_timestep_retries``
     - Maximum retries at one physical time after transport solves are rejected; exceeding this limit terminates the run with an error.
     - 20
   * - ``[time]``
     - ``rms_converged``
     - Optional early-stop threshold for the RMS relative semidiscrete density/pressure rates, in inverse normalized time. Use 0 to disable early stopping.
     - 1e-16

Only accepted timesteps enter the implicit BDF2 history. A small Newton
correction alone does not imply steady transport: at the beginning of an
attempt, T3D checks the spatial balance (source minus flux divergence)
divided by the corresponding density or pressure at each evolved cell.
The resulting RMS has units of inverse normalized time, independent of the
BDF2 history. The solver also computes the RMS normalized time-discrete
defect at the evaluated iterate, which need not be small merely because
the Newton correction is small. The existing Newton thresholds still
control acceptance. Density and pressure must remain positive and finite for all
species, including those reconstructed from quasineutrality. Set ``t_max = 0``
or ``N_steps = 0`` to write the initial profiles without a transport step.

A single ``[model]`` uses the same label as ``[[model]]`` for diagnostics
and lookups. To run with no modeled radial flux, explicitly use a top-level
``model = []``; omission still selects the default GX model.

The NetCDF and ADIOS2 histories expose the time-discrete defect as
``t_implicit_rms``, separately from the Newton correction and the semidiscrete
steady rate. This diagnostic does not change the Newton acceptance tolerance.
``t_arrival_order`` records the order used to advance to an accepted profile.
An imposed edge or Sudo density feedback jump invalidates the preceding
derivative and restarts the next step at first order; ``t_arrival_order = 0``
marks a snapshot with no such derivative. The per-frame ``t_G_fac`` accompanies
the equilibrium identity so diagnostics can use the metric for their own
record rather than the initial equilibrium. Sudo density feedback is applied
at initialization and accepted step boundaries, not during transport
residual evaluation.

The output field ``t_diagnostics_valid`` (in the time group for NetCDF/ADIOS2)
indicates whether flux and source diagnostics correspond to the profiles in
that row. For a terminal row whose diagnostics need refreshing, a run using
only immediate local flux models (ReLU, Chang–Hinton, RR, or no flux model)
and no external source model recalculates them without advancing time or
applying density feedback. T3D does not launch external jobs or refresh
lagged closures solely to write diagnostics. If such a refresh would be
needed, the final profiles are still written, ``t_diagnostics_valid`` is
0, and the corresponding standardized flux/source outputs are NaN. In
the NPY file, the serialized ``species`` objects may retain backend state;
check the validity flag before using their diagnostics.

model
+++++

The ``[[model]]`` group controls the models used to compute fluxes (e.g. turbulence models, neoclassical models, etc). Note that the double square bracket denotes an array in toml, so that multiple ``[[model]]`` blocks can be used. Fluxes from different models will be summed (e.g. Q_tot = Q_turb + Q_neo).

.. list-table::
   :widths: 20 20 50 10
   :width: 100
   :header-rows: 1

   * - Group
     - Variable
     - Description
     - Default
   * - ``[model]``
     - ``model``
     - Name of the flux model. See :ref:`flux_models` for options.
     - "GX"

For model-specific settings, see :ref:`flux_models`.

SFINCS neoclassical fluxes
~~~~~~~~~~~~~~~~~~~~~~~~~~

T3D calls SFINCS v3 at radial flux midpoints for the current profiles.
Implicit steps also need the response to independent gradient perturbations.
The ambipolar electric field and fluxes can change even at fixed equilibrium.

**T3D input.** Set ``SFINCS_PATH`` to the directory containing the ``sfincs``
executable, or specify that directory with ``sfincs_path`` in ``[[model]]``.
The environment variable takes precedence. The following input fragment
uses the W7-X equilibrium and template distributed with T3D-lyh.

.. code-block:: toml

   [grid]
   flux_label = "torflux"

   [geometry]
   geo_option = "vmec"
   geo_file = "tests/data/wout_w7x.nc"

   [rescale]
   enabled = false

   [[model]]
   model = "SFINCS"
   sfincs_template = "tests/regression/sfincs_template.namelist"
   sfincs_current_rtol = 1e-3
   sfincs_current_atol = 1e-14

- Supply a VMEC-format ``wout`` file with the physical size and field of the
  device. For ``geo_option = "desc"``, start from a VMEC-format ``.nc`` file
  and keep ``desc_use_vmec_format = true`` for equilibrium updates.
- Use :math:`\rho = \sqrt{s}`, where :math:`s` is toroidal flux normalized
  to the last closed flux surface. T3D passes ``rN_wish = rho``, densities in
  :math:`10^{20}\,\mathrm{m}^{-3}`, temperatures in keV and derivatives
  with respect to :math:`\rho`. SFINCS handles the conversion to :math:`s`.
- Set ``mpis_per_sfincs`` and ``cpus_per_sfincs`` to the MPI ranks per job
  and threads per rank (both default to 1). ``cpus_total`` limits concurrent
  jobs. With a custom ``run_command``, include the rank count in the launcher
  and preserve the solver's standard output and error streams.

**SFINCS namelist.** T3D selects geometry scheme 5, radial coordinate 3 for
both position and gradients, and the Brent ambipolar solve (option 2).
Use ``RHSMode = 1``, ``solveSystem = .true.`` and ``includePhi1 = .false.``.
T3D sets ``Delta`` from the reference mass and uses ``alpha = 1`` and
``nu_n = 0.00833``.

- The supplied template sets ``Er_search_tolerance_f = 1e-12`` and
  ``NEr_ambipolarSolve = 32`` in ``&general``. Custom templates retain their
  own search settings. Choose ``Er_min < Er_max``, a positive residual tolerance
  and an iteration limit of at least 4.
- For a nonzero initial guess, set ``dPhiHatdrN`` in ``&physicsParameters``
  to :math:`-\hat a E_r` in SFINCS units. With this normalization, use the
  numerical values of ``Aminor_p`` in metres and the field in kV/m.
  SFINCS solves for the final field at each surface.

**Output checks.** Each job writes ``input.namelist``, ``output.out`` and
``sfincsOutput.h5`` under ``sfincs_outputs`` (default ``sfincs/``).

- T3D requires a successful Brent search and a PETSc linear solver
  convergence message for each trial field. A completed solve with a
  single, exactly zero initial residual can skip KSP. Keep the output produced by
  ``-ksp_converged_reason`` in the job log.
- T3D checks completion status, coordinates, species, profiles, gradients,
  normalization and a finite ``Er``. In some v3 builds the ``dPhiHatd*``
  datasets retain the initial guess.
- T3D reads the last column of ``particleFlux_vm_rN`` and ``heatFlux_vm_rN``
  for all species before applying the transport normalization.

For each ambipolar base or perturbed calculation, let :math:`\widehat\Gamma_a` be
the raw dimensionless radial particle flux of species :math:`a` with
signed charge number :math:`Z_a`. T3D requires

.. math::

   \left|\sum_a Z_a\widehat\Gamma_a\right|
   \leq \min\!\left(f_{\rm tol},\,
   A + R\max_a |Z_a\widehat\Gamma_a|\right).

Here :math:`f_{\rm tol}` is ``Er_search_tolerance_f`` (the v3 default is
``1e-10`` if omitted). In ``[[model]]``, :math:`A` is ``sfincs_current_atol``
(default ``1e-14``) and :math:`R` is ``sfincs_current_rtol`` (default
``1e-3``). Both must be finite and nonnegative. A failed check stops
collection before any SFINCS flux or derivative is added. Inspect
``output.out`` and the raw HDF5 fluxes for the affected surface.

**Optional convergence checks.** Add the following keys to the same
``[[model]]`` table to enable automated checks within one T3D evolution.
Only ``sfincs_convergence`` differs from its default here.

.. code-block:: toml

   sfincs_convergence = true
   sfincs_check_interval = 10
   sfincs_max_refinements = 2
   sfincs_refinement_factor = 1.25
   sfincs_flux_rtol = 0.02
   sfincs_particle_atol = 1e-12
   sfincs_heat_atol = 1e-12
   sfincs_er_rtol = 0.02
   sfincs_er_atol = 1e-3

Keep the same equilibrium file throughout the run and disable
``evolve_equilibrium``. Set a positive ``rms_converged`` in ``[time]``.
Allow enough ``N_steps`` and ``t_max`` for an extra accepted step.

1. At startup, test the base solution and required gradient perturbations
   on every surface. Increase each of
   ``Ntheta``, ``Nzeta``, ``Nxi`` and ``Nx`` separately by the refinement
   factor (greater than one), rounding up and making angular sizes odd.
   Tighten ``solverTolerance`` and ``Er_search_tolerance_f`` separately
   by a factor of ten. Finally apply all six changes together.
   First compare kinetic fluxes at the working electric field, skipping
   the search tolerance. These prescribed-field diagnostics may carry
   radial current and are never used as transport fluxes. Then repeat
   with the ambipolar solve enabled, including the search tolerance.
2. Every ``sfincs_check_interval`` accepted steps, test the combined
   changes on one surface, cycling through the grid. Large changes in
   :math:`n/T^2`, gradients or electric field trigger checks on that
   face and its neighbors. A nondecreasing Newton correction, a failed
   lagged residual check or a timestep retry triggers checks on all faces.
3. At a candidate steady state, repeat the full check on all surfaces.
   If the transport residual still passes, advance one accepted step,
   repeat the full base-flux checks on the new profiles, recompute
   sources including boundary feedback and retest the steady
   residual. Continue evolving if it fails. Reaching a time or step limit
   without a verified steady state raises an error.

Each comparison requires :math:`|x-y| \le A + R\max(|x|,|y|)` for the
working and refined results. Apply the flux relative tolerance to each
species' raw dimensionless particle and heat fluxes with their respective
absolute tolerances. Also compare the ambipolar flux increments from the
same gradient perturbation using twice the absolute tolerance, since two
fluxes enter each difference. For ``Er``, use the field tolerances in the example
above (absolute tolerance in kV/m). Opposite signs also fail if either
magnitude exceeds ``sfincs_er_atol``. If a comparison fails, promote the
jointly refined settings for that surface's base and perturbed cases
and recheck. A surface may be promoted up to ``sfincs_max_refinements``
times per run. Zero permits checks only. Failure at the highest allowed
level raises an error. A large field shift or a resolved sign reversal
between meshes triggers a sampled current scan on the jointly refined
mesh. Multiple candidate intervals or an unresolved scan stop the run.
Finite scans cannot establish uniqueness of the ambipolar root or
convergence of the T3D radial mesh and time step.

Inspect ``evaluations.jsonl`` in the SFINCS run directory for comparisons
(``check``), scanned fields and charge fluxes (``current_scan``), cache hits (``cache_hit``) and flux evaluations (``flux``).
For this mode, require a successful T3D exit and a final frame with
``t_steady_certified = 1`` and ``t_diagnostics_valid = 1`` before passing
the profiles to the next calculation. The latter flag alone means only
that the recorded diagnostics correspond to those profiles.

**Optional reuse.** The following independent ``[[model]]`` switches
default to ``false``.

- ``sfincs_warm_start`` seeds ``dPhiHatdrN`` from the
  last evaluated base field in the previous accepted step at that face.
  Perturbations use the current base field. Brent still checks the endpoints.
  This does not restart the kinetic solution or guarantee the same root.
- ``sfincs_cache`` requires identical equilibrium, executable and namelist
  contents within a single run. Retain the original job logs and HDF5 files.
- ``sfincs_reuse_jacobian`` permits lagged local flux derivatives within
  one timestep attempt for one subsequent Newton iteration when changes
  are small. T3D updates base fluxes and checks the candidate's
  implicit residual before accepting a step with reused derivatives.
  A failed check forces fresh derivatives. Explicit steps
  (``[time].alpha = 0``) skip SFINCS gradient perturbations automatically.

For coupled GX runs, disable GX's ``build_ReLU`` when using SFINCS
convergence checks or derivative reuse. Extra residual evaluations must
not train or advance a stateful surrogate.

species
+++++++

The ``[[species]]`` group controls the plasma species in the calculation. Note that the double square bracket denotes an array in toml, so that multiple ``[[species]]`` blocks can be used, one for each species.

.. list-table::
   :widths: 20 20 50 10
   :width: 100
   :header-rows: 1

   * - Group
     - Variable
     - Description
     - Default
   * - ``[species]``
     - ``type``
     - Name of the plasma species. Can be arbitrary, but "electron", "hydrogen", "deuterium", "tritium", "boron", "carbon" have default values for charge, mass, etc.
     - "deuterium"
   * - ``[species]``
     - ``mass``
     - Mass of species in units of proton mass. If ``type`` is one of the standard species listed above there is a smart default, otherwise this parameter must be specified.
     - Smart default or None
   * - ``[species]``
     - ``Z``
     - Charge of species in units of electron charge. If ``type`` is one of the standard species listed above there is a smart default, otherwise this parameter must be specified.
     - Smart default or None
   * - ``[species]``
     - ``adiabatic``
     - Treat species as adiabatic in turbulence and/or neoclassical calculations.
     - False
   * - ``[species]``
     - ``adiabatic``
     - Treat species as adiabatic in turbulence and/or neoclassical calculations.
     - False
   * - ``[species]``
     - ``use_as_reference``
     - Use species as reference species for normalizations in some flux models. Should be specified ``True`` for only one species.
     - First ion species listed
   * - ``[species]``
     - ``bulk``
     - Use species as bulk species. Should be specified ``True`` for only one ion species. Should not be used for electrons. 
     - First ion species listed
   * - ``[species]``
     - ``tag``
     - Short name for species, to be used in diagnostic output, e.g. "e" for ``type="electron"``. If ``type`` is one of the standard species listed above there is a smart default.
     - Smart default or ``type``
   * - ``[species]``
     - ``density``
     - Table controlling density initialization and evolution. See ``species.density`` parameters below.
     - {}
   * - ``[species.density]``
     - ``evolve``
     - Evolve the density in time.
     - True
   * - ``[species.density]``
     - ``init_to``
     - Initialize the density equal to some fraction of the density of another species, but allow profiles evolve independently after initialization. This can be either a string corresponding to a species, e.g. ``init_to = "electron"``, or a string containing a multiplicative fraction times the species, e.g. ``init_to = "0.5 * electron"``.
     - 
   * - ``[species.density]``
     - ``equal_to``
     - Initialize and maintain (as profiles evolve) the density equal to some fraction of the density of another species. This can be either a string corresponding to a species, e.g. ``equal_to = "electron"``, or a string containing a multiplicative fraction times the species, e.g. ``equal_to = "0.5 * electron"``.
     - 
   * - ``[species.density]``
     - ``shape``
     - Shape of initial density profile. Options are ``'parabolic'``, ``'exponential'``, ``'custom'``.
     - 'parabolic'
   * - ``[species.density]``
     - ``core``
     - For ``shape = 'parabolic'``, specifies density at :math:`\rho = 0`, in :math:`10^{20}` :math:`m^{-3}`.
     - 4
   * - ``[species.density]``
     - ``volavg``
     - For ``shape = 'parabolic'``, specifies volume-average density, in :math:`10^{20}` :math:`m^{-3}`.
     - 
   * - ``[species.density]``
     - ``lineavg``
     - For ``shape = 'parabolic'``, specifies line-average density, in :math:`10^{20}` :math:`m^{-3}`.
     - 
   * - ``[species.density]``
     - ``edge``
     - For ``shape = 'parabolic'``, specifies density at :math:`\rho = \rho_{edge}`, in :math:`10^{20}` :math:`m^{-3}`.
     - 0.5
   * - ``[species.density]``
     - ``sep``
     - For ``shape = 'parabolic'``, specifies density at :math:`\rho = 1`, in :math:`10^{20}` :math:`m^{-3}`.
     - 
   * - ``[species.density]``
     - ``alpha``
     - For ``shape = 'parabolic'``, density profile is proportional to ``(1 - (rho/rho_edge)**alpha1)**alpha``.
     - 1
   * - ``[species.density]``
     - ``alpha1``
     - For ``shape = 'parabolic'``, density profile is proportional to ``(1 - (rho/rho_edge)**alpha1)**alpha``.
     - 2
   * - ``[species.density]``
     - ``coefs``
     - For ``shape = 'exponential'``, density profile is given by ``coefs[0]*np.exp(-coefs[1]*x**2 - coefs[2]*x**4 - coefs[3]*x**6``, with ``x`` = :math:`\rho`.
     - [0, 0, 0, 0]
   * - ``[species.density]``
     - ``import``
     - Import initial density profile from external file.
     - False
   * - ``[species.density]``
     - ``key``
     - Key (string) corresponding to density for import.
     - 
   * - ``[species.density]``
     - ``func``
     - For ``shape = 'custom'``, string literal containing python function with signature ``def init(rho):``, which will be used to initialize the density profile.
     - 
   * - ``[species]``
     - ``temperature``
     - Table controlling temperature initialization and evolution. See ``species.temperature`` parameters below.
     - {}
   * - ``[species.temperature]``
     - ``evolve``
     - Evolve the temperature in time.
     - True
   * - ``[species.temperature]``
     - ``init_to``
     - Initialize the temperature equal to some fraction of the temperature of another species, but allow profiles evolve independently after initialization. This can be either a string corresponding to a species, e.g. ``init_to = "electron"``, or a string containing a multiplicative fraction times the species, e.g. ``init_to = "0.5 * electron"``.
     - 
   * - ``[species.temperature]``
     - ``equal_to``
     - Initialize and maintain (as profiles evolve) the temperature equal to some fraction of the temperature of another species. This can be either a string corresponding to a species, e.g. ``equal_to = "electron"``, or a string containing a multiplicative fraction times the species, e.g. ``equal_to = "0.5 * electron"``.
     - 
   * - ``[species.temperature]``
     - ``shape``
     - Shape of initial temperature profile. Options are ``'parabolic'``, ``'exponential'``, ``'custom'``.
     - 'parabolic'
   * - ``[species.temperature]``
     - ``core``
     - For ``shape = 'parabolic'``, specifies temperature at :math:`\rho = 0`, in keV
     - 4
   * - ``[species.temperature]``
     - ``volavg``
     - For ``shape = 'parabolic'``, specifies volume-average temperature, in keV
     - 
   * - ``[species.temperature]``
     - ``lineavg``
     - For ``shape = 'parabolic'``, specifies line-average temperature, in keV
     - 
   * - ``[species.temperature]``
     - ``edge``
     - For ``shape = 'parabolic'``, specifies temperature at :math:`\rho = \rho_{edge}`, in keV
     - 0.5
   * - ``[species.temperature]``
     - ``sep``
     - For ``shape = 'parabolic'``, specifies temperature at :math:`\rho = 1`, in keV
     - 
   * - ``[species.temperature]``
     - ``alpha``
     - For ``shape = 'parabolic'``, temperature profile is proportional to ``(1 - (rho/rho_edge)**alpha1)**alpha``.
     - 1
   * - ``[species.temperature]``
     - ``alpha1``
     - For ``shape = 'parabolic'``, temperature profile is proportional to ``(1 - (rho/rho_edge)**alpha1)**alpha``.
     - 2
   * - ``[species.temperature]``
     - ``coefs``
     - For ``shape = 'exponential'``, temperature profile is given by ``coefs[0]*np.exp(-coefs[1]*x**2 - coefs[2]*x**4 - coefs[3]*x**6``, with ``x`` = :math:`\rho`.
     - [0, 0, 0, 0]
   * - ``[species.temperature]``
     - ``import``
     - Import initial temperature profile from external file.
     - False
   * - ``[species.temperature]``
     - ``key``
     - Key (string) corresponding to temperature for import.
     - 
   * - ``[species.temperature]``
     - ``func``
     - For ``shape = 'custom'``, string literal containing python function with signature ``def init(rho):``, which will be used to initialize the temperature profile.
     - 
   * - ``[species]``
     - ``aux_particle_source``
     - Table controlling the auxiliary particle source. See ``species.aux_particle_source`` parameters below.
     - {}
   * - ``[species.aux_particle_source]``
     - ``shape``
     - Shape of aux particle source. Options are ``'gaussian'``.
     - 'gaussian'
   * - ``[species.aux_particle_source]``
     - ``height``
     - For ``shape='gaussian'``, peak value of Gaussian aux particle source profile, in :math:`10^{20}` :math:`m^{-3} s^{-1}`
     - 0
   * - ``[species.aux_particle_source]``
     - ``integrated``
     - For ``shape='gaussian'``, desired volume-integrated aux particle source, in :math:`10^{20}` :math:`s^{-1}`
     - 
   * - ``[species.aux_particle_source]``
     - ``width``
     - For ``shape='gaussian'``, width of Gaussian aux particle source profile
     - 0.1
   * - ``[species.aux_particle_source]``
     - ``center``
     - For ``shape='gaussian'``, Gaussian aux particle source profile is centered at :math:`\rho =` ``center``.
     - 0
   * - ``[species]``
     - ``aux_power_source``
     - Table controlling the auxiliary power source. See ``species.aux_power_source`` parameters below.
     - {}
   * - ``[species.aux_power_source]``
     - ``shape``
     - Shape of aux power source. Options are ``'gaussian'``.
     - 'gaussian'
   * - ``[species.aux_power_source]``
     - ``height``
     - For ``shape='gaussian'``, peak value of Gaussian aux power source profile, in MW/ :math:`m^{3}`
     - 0
   * - ``[species.aux_power_source]``
     - ``integrated``
     - For ``shape='gaussian'``, desired volume-integrated aux power source, in MW
     - 
   * - ``[species.aux_power_source]``
     - ``width``
     - For ``shape='gaussian'``, width of Gaussian aux power source profile
     - 0.1
   * - ``[species.aux_power_source]``
     - ``center``
     - For ``shape='gaussian'``, Gaussian aux power source profile is centered at :math:`\rho =` ``center``.
     - 0
   
Gaussian auxiliary particle and power profiles are averaged over evolved transport shells.
``height`` is the peak of the continuous Gaussian before averaging and
``width`` is its standard deviation in the radial grid coordinate.
If supplied, ``integrated`` (including zero) takes precedence over
``height`` and specifies the source deposited within the evolved domain,
from the magnetic axis to the last flux midpoint. The fixed
``rho_edge`` node is not an evolved shell. For a center outside that
interval T3D warns and renormalizes the part of the Gaussian inside the domain,
unless its radial Gaussian fraction is at most :math:`\sqrt{\epsilon_\mathrm{float64}}`
(approximately :math:`1.5\times10^{-8}`), which is rejected as a negligible tail.
A Gaussian narrower than one radial shell is deposited conservatively when
``integrated`` is prescribed, but its radial shape cannot be resolved.

One independent root density is eliminated by quasineutrality unless the
``density.equal_to`` relationships already impose it identically; for example,
:math:`n_H=n_e` in a pure hydrogen plasma leaves the electron density free.
Use ``qneut_species = true`` on one unlinked species with nonzero
independent charge to select it explicitly. Otherwise T3D tries eligible
impurity and ion roots, then the electron root. Inputs that make positive
neutral densities impossible are rejected. Density and temperature links
are evaluated in dependency order regardless of species-table order.
An ``init_to`` link applies only to the initial profile; it cannot also set
``equal_to`` for the same field, and a separately imposed charge constraint
takes precedence when solving for a dependent species. Link factors must
be finite and positive. Cycles and unknown species are errors.


geometry
++++++++

The ``[geometry]`` group controls the (tokamak or stellarator) geometry used in the calculation.

.. list-table::
   :widths: 20 20 50 10
   :width: 100
   :header-rows: 1

   * - Group
     - Variable
     - Description
     - Default
   * - ``[geometry]``
     - ``geo_option``
     - Geometry option. Choose ``'basic'``, ``'vmec'``, ``'desc'``, ``'miller'`` or ``'geqdsk'``.
     - ``'basic'``
   * - ``[geometry]``
     - ``geo_file``
     - Equilibrium file. VMEC reads a ``wout`` NetCDF file. DESC accepts a native equilibrium or a VMEC-format ``.nc`` file.
     -
   * - ``[geometry]``
     - ``import``
     - Read geometry from the file in ``[import]`` for ``geo_option = 'miller'``.
     - ``false``

Geometry requirements depend on the selected option.

- Both ``'vmec'`` and ``'desc'`` require ``flux_label = 'torflux'`` in ``[grid]``.
- ``geo_option = 'geqdsk'`` requires a consistent ``rminor`` grid and one GX or GS2-QL geometry provider.
- ``geo_option = 'miller'`` requires ``flux_label = 'rminor'`` and ``import = true``.
- For DESC, ``desc_device`` selects the JAX backend. Choices are ``auto`` (default), ``cpu`` and ``gpu``.
- DESC pressure feedback at fixed transport shell volumes can be enabled with
  ``evolve_equilibrium = true`` (legacy alias: ``update_equilibrium``).
  The trigger is the maximum of the old/new and new/old pressure ratios.
  An update must be converged and keep the reference minor radius and shell
  volumes unchanged within numerical tolerance. Moving-volume transport
  and compression work are not implemented. For couplings that need VMEC
  wout output, set ``desc_use_vmec_format = true`` for the updated
  equilibria. This setting does not convert an initial DESC ``.h5`` file.

BEAMS3D source model
++++++++++++++++++++

Select ``source = "BEAMS3D"`` in ``[[source]]`` and set ``beams3d_template``
to a BEAMS3D namelist for full collisional neutral-beam tracking (not
``-depo``). A real VMEC-format equilibrium file and ``xbeams3d`` are required.
Optional fields are ``beams3d_path`` (alternatively ``BEAMS3D_PATH``),
``beams3d_outputs``, ``run_command``, ``run_options``, ``particle_source``
(default false), and ``power_source`` (default true). BEAMS3D accepts
SI density, eV temperature and VMEC normalized toroidal flux in the namelist;
T3D reads radial-bin profiles on ``sqrt(s)`` and sums beam-line contributions.
Ion heating is assigned to the bulk ion; the single supported particle source
channel is for bulk-ion isotope injection. The bulk-ion temperature is used
where BEAMS3D accepts one ion-temperature profile. Do not use this interface
to infer species-resolved ion heating or fast-ion populations. The executed
VMEC file must already carry the desired dimensional size and field;
BEAMS3D cannot be coupled to a T3D-only ``[rescale]`` size or field override.

By default BEAMS3D derivatives are lagged in the transport Jacobian.
``implicit = true`` computes separate finite-difference runs with respect to
the independent density and pressure unknowns. Its derivative is only useful
if marker noise is small at the selected ``relative_step`` (default 0.001);
a deterministic/matched-marker BEAMS3D setup is recommended for that option.
Each run has a distinct working directory. The full-transport HDF5 outputs
are required; a launcher exit error or missing source profiles is fatal.

rescale
+++++++

The boolean ``enabled`` controls the entire ``[rescale]`` group.
It defaults to ``false``. Omit the group or use the following setting
to keep the dimensions and field of the input VMEC or DESC equilibrium.

.. code-block:: toml

   [rescale]
   enabled = false

With rescaling disabled, T3D warns about and ignores other entries in this group,
including the size and field inputs for ``geo_option = "basic"``.
The analytic geometry then uses its default major radius of 4 m and
field of 1 T, with the aspect ratio from ``[geometry]`` (default 4).

**Migrating existing inputs.** Add ``enabled = true`` to reproduce an
earlier calculation that specified a radius, field or multiplier through
``[rescale]``. Setting ``L_mult = 1`` leaves the selected reference length
unchanged. Other length overrides and all field settings remain active
when the group is enabled.

.. list-table::
   :widths: 22 63 15
   :width: 100
   :header-rows: 1

   * - Variable
     - Meaning
     - Default
   * - ``enabled``
     - Set to ``true`` to apply the settings below.
     - ``false``
   * - ``L_def``
     - For VMEC, choose ``'minor'`` or ``'major'`` to supply a reference radius.
       Otherwise use the equilibrium dimensions.
     - Unset
   * - ``a_minor``
     - Reference minor radius in metres.
     - 0
   * - ``R_major``
     - Reference major radius in metres.
     - 0
   * - ``L_mult``
     - Dimensionless multiplier applied to the selected reference length.
     - 1
   * - ``B_def``
     - For VMEC, choose ``'LCFS'``, ``'vmecB0'`` or ``'volavgB'`` to specify a
       target field. Otherwise use the equilibrium field.
     - Unset
   * - ``Ba``
     - For ``'LCFS'``, the reference field in T. VMEC gives
       :math:`B_a = |\Phi_{\rm edge}|/(\pi a^2)`. A zero input retains this value.
     - 0
   * - ``vmecB0``
     - For ``'vmecB0'``, the target magnitude of the VMEC ``b0`` field in T.
     - 0
   * - ``volavgB``
     - For ``'volavgB'``, the target volume-averaged field strength in T.
     - 0
   * - ``B_mult``
     - Dimensionless multiplier applied after selecting the reference field.
     - 1

The geometry determines which inputs take effect.

- **VMEC** preserves the aspect ratio. Supply a positive radius when selecting
  ``'minor'`` or ``'major'`` and a positive field for ``'vmecB0'`` or ``'volavgB'``.
- **DESC and GEQDSK** use nonzero ``a_minor`` and ``Ba`` directly as reference
  values, independently of ``L_def`` and ``B_def``. Otherwise the equilibrium
  supplies the references.
- **Basic** uses the specified radius and ``[geometry].AspectRatio`` to derive
  the other radius. Supply ``Ba`` for the field or select ``'vmecB0'`` or
  ``'volavgB'`` to use the corresponding input as the analytic field.
- **Miller** takes its geometry from the imported data.

Rescaling changes quantities inside T3D and leaves the equilibrium file
unchanged. SFINCS and BEAMS3D read that file directly and reject a
T3D-only change of physical size or field strength.

       
physics
+++++++

The ``[physics]`` group controls various physics knobs for the calculation.

.. list-table::
   :widths: 20 20 50 10
   :width: 100
   :header-rows: 1

   * - Group
     - Variable
     - Description
     - Default
   * - ``[physics]``
     - ``collisions``
     - Include collisional equilibration between species.
     - True
   * - ``[physics]``
     - ``alpha_heating``
     - Add deposited alpha heating to the transport equations. D–T birth power and fusion gain diagnostics are independent of this switch.
     - True
   * - ``[physics]``
     - ``alpha_efficiency``
     - Fraction of alpha birth power deposited in the modeled plasma (0 to 1). Does not change fusion birth power.
     - 1.0
   * - ``[physics]``
     - ``f_tritium``
     - For D–T birth and heating: if no tritium species is present, assumes a fraction ``f_tritium`` of the deuterium ions are tritium.
     - 0.5
   * - ``[physics]``
     - ``radiation``
     - Include radiation of impurity species if they are present. Includes line, bremsstrahlung, recombination.
     - False
   * - ``[physics]``
     - ``bremsstrahlung``
     - Include standalone bremsstrahlung based on :math:`Z_{eff}`. Ignored if ``radiation = true``, which selects impurity cooling instead.
     - False
   * - ``[physics]``
     - ``Zeff``
     - Specify Zeff as a constant or as a table (table specification follows e.g. density table specification in ``[species]``)
     - False
   * - ``[physics]``
     - ``turbulent_exchange``
     - Include turbulent exchange terms in pressure equation. 
     - False

import
++++++

The ``[import]`` group controls data that is imported from external files of various formats:

 - ``type = 'trinity'`` allows importing from an existing T3D .npy, .bp, or .nc output file
 - ``type = 'columns'`` allows importing from a text file with data in columns
 - ``type = 'transp'`` allows importing from a TRANSP-style u-file
 - ``type = 'jetto'`` reads JETTO NetCDF; select a timeslice with ``jetto_time``

A T3D restart uses the saved source reference factors to recover dimensional
particle and power densities before applying the new run's normalization.
For a source on a different grid of the same radial coordinate, T3D remaps
the existing shell averages by radial overlap, excluding the fixed outer
node. This preserves the integral in the radial coordinate over the overlap,
not necessarily the volume-integrated source if the geometry or domain
changes. Select a frame with available source diagnostics.

For prescribed transport throughputs, use the same ``[import]`` section with
species-level ``particle_flux`` and ``heat_flux`` bindings and the
:ref:`Import flux model <import_flux_model>`. Fluxes use the face grid and
physical whole-surface rates, not the auxiliary-source cell averages.

.. list-table::
   :widths: 20 20 50 10
   :width: 100
   :header-rows: 1

   * - Group
     - Variable
     - Description
     - Default
   * - ``[import]``
     - ``type``
     - Type of import. Options are: ``'columns'``, ``'trinity'``, ``'transp'``
     - 
   * - ``[import]``
     - ``file``
     - File to import
     - ''
   * - ``[import]``
     - ``frame``
     - For ``type = 'trinity'``, frame index to import data from. 
     - -1
   * - ``[import]``
     - ``columns``
     - For ``type = 'columns'``, list of keys (strings) corresponding to columns in file. E.g. ``columns = ['rho', 'n_e', 'T_e']``
     - []
   * - ``[import]``
     - ``divide_by``
     - For ``type = 'columns'``, list of factors to divide columns by to get expected units (:math:`\rho` should be normalized to range from 0 to 1, :math:`10^{20} m^{-3}` for density, keV for temperature, MW/ :math:`m^3` for power, etc.)
     - []
   * - ``[import]``
     - ``transp_time``
     - For ``type = 'transp'``, timeslice to import data from. 
     - 0.0

log
+++

The ``[log]`` group controls the output format. T3D will output a python pickle file which can be used for plotting but is also used as a restart file. T3D output data can also be written in NetCDF4 or ADIOS2 format.

.. list-table::
   :widths: 20 20 50 10
   :width: 100
   :header-rows: 1

   * - Group
     - Variable
     - Description
     - Default
   * - ``[log]``
     - ``output_netcdf``
     - Write T3D output in NetCDF4 format
     - False
   * - ``[log]``
     - ``output_adios2``
     - Write T3D output in ADIOS2 format
     - True
   * - ``[log]``
     - ``n_write``
     - Write every N accepted time steps, plus the final snapshot
     - 1
   * - ``[log]``
     - ``f_save``
     - Output stem. Pickle, NetCDF and ADIOS2 use separate ``.log.npy``, ``.nc`` and ``.bp`` paths. The pickle and NetCDF checkpoints replace their predecessors only after a successful write.
     - Input filename without its extension
