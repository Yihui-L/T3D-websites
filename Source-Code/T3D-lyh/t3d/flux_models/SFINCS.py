import numpy as np
from copy import deepcopy
import f90nml
from datetime import datetime
import os
import hashlib
import json
from t3d.flux_models._sfincs_accuracy import Accuracy, root_intervals
from pathlib import Path
import shutil
from t3d.FluxModels import FluxModel
from t3d.Logbook import logbook
from t3d.flux_models._external import (
    available_cpus, cancel_jobs, command_prefix, require_outputs, run_workspace,
    start_job, trial_tag, wait_checked, worker_count,
)


def _digest(path):
    h = hashlib.sha256()
    with open(path, 'rb') as stream:
        for block in iter(lambda: stream.read(1024*1024), b''):
            h.update(block)
    return h.hexdigest()


def _option(pars, name):
    flag = pars.get(name, False)
    if type(flag) is not bool:
        raise ValueError(f"{name} must be boolean")
    return flag


class SFINCS_FluxModel(FluxModel):

    def __init__(self, pars, grid, time):

        # call base class constructor
        super().__init__(pars, grid, time)

        # environment variable containing path to sfincs.x executable
        SFINCS_PATH = self.SFINCS_PATH = os.path.abspath(
            os.environ.get("SFINCS_PATH") or pars.get('sfincs_path', ""))

        out_dir = self.out_dir = run_workspace(pars.get('sfincs_outputs', 'sfincs/'))
        self.logfile = pars.get('sfincs_logfile', 'sfincs.log')
        sfincs_template = pars.get('sfincs_template', 'tests/regression/sfincs_template.namelist')
        self.overwrite = pars.get('overwrite', False)
        self.label = pars.get('label', 'SFINCS')  # label for diagnostics
        # These tolerances apply to the raw, dimensionless charge flux.
        self.current_rtol = float(pars.get("sfincs_current_rtol", 1.e-3))
        self.current_atol = float(pars.get("sfincs_current_atol", 1.e-14))
        if not all(np.isfinite(x) and x >= 0 for x in (self.current_rtol, self.current_atol)):
            raise ValueError("SFINCS current tolerances must be finite and nonnegative")

        # SFINCS uses sqrt(2T/m) as v normalization but we modify its behavior
        # to allow simulations with GX
        self.vt_sqrt_2 = False

        # use a non-default run command (e.g. "srun ...")
        # The launcher is followed by the SFINCS executable and PETSc options.
        self.run_command = pars.get('run_command', None)
        self.cpus_per_sfincs = pars.get('cpus_per_sfincs', 1)
        self.mpis_per_sfincs = pars.get('mpis_per_sfincs', 1)
        if (type(self.cpus_per_sfincs) is not int or self.cpus_per_sfincs <= 0
                or type(self.mpis_per_sfincs) is not int or self.mpis_per_sfincs <= 0):
            raise ValueError("SFINCS ranks and threads per rank must be positive integers")
        # total number of allocated cpus
        self.cpus_total = pars.get('cpus_total', available_cpus())
        self.workers = worker_count(self.cpus_total, self.cpus_per_sfincs * self.mpis_per_sfincs)
        self.sfincs_index = 0

        found_path = os.path.exists(out_dir)
        if not found_path:
            os.mkdir(out_dir)

        # Create logger
        self.log = logbook()
        self.log.set_handlers(term_stream=False,
                              file_stream=True,
                              file_handler=os.path.join(self.out_dir, self.logfile))
        self.info = self.log.info  # Short-cut command
        self.errr = self.log.errr  # Short-cut command

        # Check file path
        self.info("  Looking for SFINCS files")
        self.info(f"    Expecting SFINCS template: {sfincs_template}")
        self.info(f"    Expecting SFINCS executable: {SFINCS_PATH+'/sfincs'}")
        self.info(f"    SFINCS-Trinity output path: {out_dir}")

        found_sfincs = os.path.exists(SFINCS_PATH+"/sfincs")
        if not found_sfincs:
            self.errr("sfincs executable not found! Make sure the SFINCS_PATH environment variable is set.")
            raise RuntimeError('SFINCS not found')

        self.info("")

        self.read_sfincs_input(sfincs_template)
        self.accuracy = Accuracy(pars)
        self.certify_steady = self.accuracy.enabled
        self.warm_start = _option(pars, 'sfincs_warm_start')
        self.reuse_jacobian = _option(pars, 'sfincs_reuse_jacobian')
        self.cache_enabled = _option(pars, 'sfincs_cache')
        self._mode = 'normal'
        self._settings = [self.accuracy.initial(self.namelist) if self.certify_steady else {}
                          for _ in self.rho]
        self._levels = [0] * self.N_fluxtubes
        self._last_check = None
        self._seed = self._geometry = self._slopes = None
        self._verified = {}
        self._last_newton = None
        self._cache = {}
        self.reused_derivatives = False
        if self.certify_steady and time.rms_converged <= 0:
            raise ValueError("sfincs_convergence requires a positive time.rms_converged")

        system = os.environ.get('GK_SYSTEM', 'local')

        # set up node files for PBS systems like Polaris
        if system == "polaris":  # or other PBS systems eventually
            nodefile = os.environ.get("PBS_NODEFILE")
            if nodefile is None:
                raise RuntimeError("PBS_NODEFILE is required for the Polaris SFINCS launcher")
            # One host file per node; each case occupies a disjoint CPU slot.
            self.cores_per_case = self.mpis_per_sfincs * self.cpus_per_sfincs
            self.cases_per_node = worker_count(32, self.cores_per_case)
            with open(nodefile) as hosts:
                hostnames = list(dict.fromkeys(line.strip() for line in hosts if line.strip()))
            if not hostnames:
                raise RuntimeError("PBS_NODEFILE contains no allocated nodes")
            self.workers = min(self.workers, len(hostnames)*self.cases_per_node)
            for i, host in enumerate(hostnames):
                with open(os.path.join(self.out_dir, f'local_hostfile.{i+1:02}'), 'w') as file:
                    print(host, file=file)

        self.first = True
        self.processes = []

    def __del__(self):
        ''' Use destructor to close the log file '''
        if hasattr(self, "log"):
            self.log.finalize()

    def logfile_info(self) -> str:
        ''' Return string of log file location '''
        return self.log.file_handler.name

    # run SFINCS calculations and pass fluxes and flux jacobian to SpeciesDict species
    def compute_fluxes(self, species, geo, norms):
        # in the following, A_sjk indicates A[s, j, k] where
        # s is species index
        # j is rho index
        # k is perturb index

        self.outs_jk = []
        self.dkap_jk = []
        self.sfincs_index = 0
        rho_j = self.rho

        if geo.geo_option == 'desc' and not str(geo.geo_file).lower().endswith('.nc'):
            raise ValueError("SFINCS requires a VMEC-format wout .nc file even for the initial DESC equilibrium")
        if geo.geo_option not in ('vmec', 'desc') or self.grid.flux_label != 'torflux':
            raise ValueError("SFINCS requires VMEC-format wout and the toroidal-flux radius")
        # Geometry scheme 5 uses the dimensions and field in the copied wout.
        native = getattr(geo, "a_minor_" + geo.geo_option, None)
        if ((native is not None and not np.isclose(geo.a_minor, native, atol=0., rtol=1.e-12))
                or not np.isclose(getattr(geo, "B_scale", 1.), 1., atol=0., rtol=1.e-12)):
            raise ValueError("SFINCS requires the physical size and field in wout. Disable T3D geometry rescaling.")
        if not np.all((0 < np.asarray(rho_j)) & (np.asarray(rho_j) <= 1)):
            raise ValueError("SFINCS faces require 0 < rN <= 1")
        self._check_template()
        # DESC may reconstruct a slightly different radius at its own spectral
        # resolution. SFINCS reads Aminor_p directly from the VMEC export.
        if geo.geo_option == "desc":
            from netCDF4 import Dataset
            with Dataset(geo.geo_file) as wout:
                self._wout_radius = float(wout["Aminor_p"][()])
            if not np.isfinite(self._wout_radius) or self._wout_radius <= 0:
                raise ValueError("Invalid Aminor_p in the DESC export for SFINCS")
        if getattr(self, 'certify_steady', False) and getattr(geo, 'evolve_equilibrium', False):
            raise ValueError("SFINCS steady certification requires a fixed equilibrium")
        self._submitted = {}
        geometry = self.namelist["geometryparameters"]
        geometry.update(geometryscheme=5, inputradialcoordinate=3,
                        inputradialcoordinateforgradients=3, vmecradialoption=0)

        # SFINCS normalizes mass, but its Zs is always signed charge in e.
        self.namelist["speciesparameters"]["zs"] = species.get_charges(normalize=False).tolist()
        self.namelist["speciesparameters"]["mhats"] = species.get_masses(normalize=True).tolist()
        self.namelist['general']['ambipolarsolve'] = True
        self.namelist['general']['ambipolarsolveoption'] = 2

        # set normalization parameters so that SFINCS reference parameters match T3D ones... but not R_bar!
        # n_bar = 10^20 m^-3
        # T_bar = 1 keV
        # B_bar = 1 T
        # m_bar = m_ref

        # for R_bar, geometryOption = 5 requires R_bar = 1 m, which is different from the T3D reference length, a_meters
        # this means we need to multiply T3D reference rho_star by a_meters
        self.namelist['physicsparameters']['Delta'] = norms.rho_star*np.sqrt(2/norms.vtfac)*norms.a_meters
        self.namelist['physicsparameters']['alpha'] = 1.0
        self.namelist['physicsparameters']['nu_n'] = 8.33e-3

        kn, kt, _, _ = species.get_grads_on_flux_grid(pert_n=None, pert_T=None)
        if hasattr(self, 'accuracy'):
            self._begin_evaluation(species, geo, kn, kt)
        self.outs_jk.append(self.run_sfincs(rho_j, kn, kt, species, geo, 0))
        if (not getattr(self, '_base_only', False) and not getattr(self, 'reused_derivatives', False)
                and not getattr(self, 'warm_start', False)):
            self._submit_probes(species, geo)

    def _submit_probes(self, species, geo):
        self._directions = ([('n', name) for name in species.n_evolve_keys] +
                            [('T', name) for name in species.T_evolve_keys])
        for j, (kind, name) in enumerate(self._directions, 1):
            kn, kt, _, dkap = species.get_grads_on_flux_grid(**{'pert_' + kind: name})
            self.dkap_jk.append(dkap)
            self.outs_jk.append(self.run_sfincs(self.rho, kn, kt, species, geo, j))

    def set_evaluation(self, mode):
        self._mode = mode

    def on_step_accepted(self):
        # A rejected Newton trial must never overwrite the accepted seed.
        self._seed = self._latest_er.copy()
        self._slopes = None

    def _begin_evaluation(self, species, geo, kn, kt):
        self._job_inputs = {}
        self._job_keys = {}
        self._base_only = self._mode in ('diagnostic', 'terminal') or self.time.alpha == 0
        self.reused_derivatives = False
        self._checks = {}
        self._tag = tag = trial_tag(self.time)
        serial = 0
        while (Path(self.out_dir) / (self._tag + '-j0')).exists():
            serial += 1
            self._tag = f"{tag}-eval{serial}"
        if not (self.certify_steady or self.warm_start or self.reuse_jacobian or self.cache_enabled):
            return
        # Key on the actual equilibrium, not just a filename reused by a driver.
        if self.cache_enabled:
            self._executable = _digest(os.path.join(self.SFINCS_PATH, 'sfincs'))
        geometry = _digest(os.fspath(geo.geo_file).strip())
        if geometry != self._geometry:
            if self._geometry is not None and self.certify_steady:
                raise RuntimeError("SFINCS steady certification requires fixed geometry during a transport run")
            self._geometry = geometry
            self._seed = self._slopes = None
        if not (self.certify_steady or self.reuse_jacobian):
            return
        ns, ts, _ = species.get_profiles_on_flux_grid(normalize=False, a_minor=geo.a_minor)
        self._state = np.stack([ns, ts, kn, kt])
        step = self.time.step_idx
        if self.certify_steady:
            if self._mode in ('final', 'terminal') or not self._verified:
                self._checks = dict.fromkeys(range(self.N_fluxtubes), 'full')
            elif (not self.time.iter_idx and self._mode != 'diagnostic'
                  and step % self.accuracy.interval == 0 and step != self._last_check):
                face = (step // self.accuracy.interval - 1) % self.N_fluxtubes
                self._checks[face] = 'periodic'
            if self._mode != 'diagnostic':
                for i, previous in self._verified.items():
                    # Fixed mixture: n/T**2 is a collisionality proxy, not nu_* itself.
                    n0, t0, *grad = previous
                    ratio = (ns[:, i] / n0) * (t0 / ts[:, i])**2
                    if (np.any((ratio < .5) | (ratio > 2)) or
                            not np.allclose(self._state[2:, :, i], grad, rtol=.5, atol=.5)):
                        self._check_neighbors(i, 'state')
        # A stalled correction invalidates the slopes and calls for a
        # joint check everywhere. A trial residual is not a Newton iterate.
        stalled = False
        if self._mode in ('normal', 'fresh'):
            attempt = (step, self.time.retry_generation)
            if self.time.iter_idx > 0:
                if self._last_newton is not None and self._last_newton[0] == attempt:
                    stalled = self.time.rms >= self._last_newton[1]
                self._last_newton = (attempt, self.time.rms)
            else:
                self._last_newton = None
            if self.certify_steady and (stalled or self._mode == 'fresh' or
                                       (not self.time.iter_idx and self.time.retry_generation)):
                for face in range(self.N_fluxtubes):
                    self._checks.setdefault(face, 'newton')
        # Only reuse within a single attempt, near the point of linearization.
        if (self.reuse_jacobian and self._mode == 'normal' and self.time.iter_idx > 0
                and not stalled and not self._checks and not self._base_only and self._slopes is not None
                and self._attempt == (step, self.time.retry_generation, self.time.iter_idx-1)
                and np.allclose(self._state[:2], self._linearization[:2], rtol=.05, atol=0)
                and np.allclose(self._state[2:], self._linearization[2:], rtol=.05, atol=.05)):
            self.reused_derivatives = True

    def _check_neighbors(self, i, reason):
        for face in range(max(i-1, 0), min(i+2, self.N_fluxtubes)):
            self._checks.setdefault(face, reason)

    def _record(self, **values):
        with open(os.path.join(self.out_dir, "evaluations.jsonl"), "a") as stream:
            stream.write(json.dumps(dict(trial=self._tag, mode=self._mode, **values), allow_nan=False) + "\n")

    def _read_batch(self, paths, species, geo):
        require_outputs(paths, self.label)
        return [self._read_face(p, i, species, geo) for i, p in enumerate(paths)]

    def collect_results(self, species, geo, norms):
        self.wait()
        raw = [self._read_batch(paths, species, geo) for paths in self.outs_jk]
        er = np.array([r[2] for r in raw[0]])
        if self.certify_steady and self._seed is not None and self._mode != 'diagnostic':
            for i in np.flatnonzero(~np.isclose(er, self._seed, rtol=.5, atol=self.accuracy.er_atol)):
                self._check_neighbors(int(i), 'field')
        # Always refresh the stencil for an audit or a large electric-field change.
        if self.reused_derivatives and (self._checks or not np.allclose(
                er, self._slope_er, rtol=.1, atol=self.accuracy.er_atol)):
            self.reused_derivatives = False
        if not self._base_only and not self.reused_derivatives and len(self.outs_jk) == 1:
            # In warm-start mode perturb the current, validated base solution.
            self._probe_seed = er
            self._submit_probes(species, geo)
            self.wait()
            raw.extend(self._read_batch(paths, species, geo) for paths in self.outs_jk[1:])

        if self.certify_steady:
            for i, reason in self._checks.items():
                self._verify_face(i, raw, reason, species, geo)
                self._verified[i] = self._state[:, :, i].copy()
            if self._checks and self.time.iter_idx == 0 and self._mode != "terminal":
                self._last_check = self.time.step_idx

        self._latest_er = np.array([r[2] for r in raw[0]])
        results = [self._normalize(group, species, geo, norms) for group in raw]
        p0, q0 = results[0]
        if not self._base_only and not self.reused_derivatives:
            self._slopes = [((p-p0)/dk, (q-q0)/dk) for (p, q), dk in zip(results[1:], self.dkap_jk)]
            if self.reuse_jacobian:
                self._attempt = (self.time.step_idx, self.time.retry_generation, self.time.iter_idx)
                self._linearization = self._state.copy()
                self._slope_er = self._latest_er.copy()
        # Commit only after all faces and every selected perturbation passed.
        species.add_flux(p0, q0, None, label=self.label)
        if not self._base_only:
            for (kind, name), (dp, dq) in zip(self._directions, self._slopes):
                add = species.add_dflux_dkn if kind == 'n' else species.add_dflux_dkT
                add(name, dp, dq, None)
        self._record(event='flux', Er=self._latest_er.tolist(), reused=self.reused_derivatives,
                     base_only=self._base_only, jobs=self.sfincs_index,
                     outputs=[[os.path.relpath(p, self.out_dir) for p in paths] for paths in self.outs_jk])

    def _verify_face(self, i, raw, reason, species, geo):
        """Promote a face only as a unit, never combine levels in a derivative."""
        full = reason == 'full'
        while True:
            settings = self._settings[i]
            variants = self.accuracy.variants(settings, full=full)
            passed = True
            if full:
                # Isolate kinetic discretization error from displacement of
                # the ambipolar root. No root search tolerance at fixed Er.
                fixed = [(axis, res) for axis, res in variants if axis != 'er_search_tolerance_f']
                passed, _ = self._compare_stencil(i, raw, reason, species, geo, fixed, fixed_er=True)
            roots_ok, joint = self._compare_stencil(i, raw, reason, species, geo, variants)
            if passed and roots_ok:
                return
            if self._levels[i] >= self.accuracy.max_refinements:
                raise RuntimeError(f"SFINCS resolution failed at rho={self.rho[i]:.8g} ({reason}); "
                                   "inspect evaluations.jsonl and check electric-field branches")
            self._settings[i] = self.accuracy.refined(settings)
            self._levels[i] += 1
            for j, (job, result) in enumerate(joint):
                raw[j][i] = result
                self.outs_jk[j][i] = job

    def _compare_stencil(self, i, raw, reason, species, geo, variants, fixed_er=False):
        requests = []
        for axis, finer in variants:
            for j, paths in enumerate(self.outs_jk):
                spec = deepcopy(self._job_inputs[paths[i]])
                spec['general']['ambipolarsolve'] = not fixed_er
                if fixed_er or self.warm_start:
                    self._set_field(spec, geo, raw[j][i][2])
                path = Path(self.out_dir, self._tag + '-checks', f'rho{i:02}',
                            f'level{self._levels[i]}', 'fixed' if fixed_er else 'root', axis, f'j{j}')
                path.mkdir(parents=True)
                requests.append((axis, j, self._schedule(path, spec, geo, finer)))
        self.wait()
        passed, joint = True, []
        suspect = {}
        if not fixed_er and self._seed is not None and not np.isclose(
                raw[0][i][2], self._seed[i], rtol=.5, atol=self.accuracy.er_atol):
            suspect[0] = [self._seed[i]]
        for axis, j, job in requests:
            result = self._read_face(job, i, species, geo)
            test = self.accuracy.compare(raw[j][i], result)
            if not fixed_er and (test['er_sign_change'] or not np.isclose(
                    result[2], raw[j][i][2], rtol=.5, atol=self.accuracy.er_atol)):
                suspect.setdefault(j, []).append(result[2])
            if not j:
                reference_base = result
            elif not fixed_er:
                # Same step in gradient space on both meshes. Compare the
                # numerator before dividing, including both flux noise floors.
                response = self.accuracy.compare_response(raw[0][i], raw[j][i], reference_base, result)
                test['response'] = response
                test['passed'] &= response['passed']
            self._record(event='check', face=i, rho=float(self.rho[i]), reason=reason,
                         probe=j, axis=axis, level=self._levels[i], settings=self._settings[i],
                         fixed_Er=fixed_er, working_Er=raw[j][i][2], reference_Er=result[2], **test)
            passed &= test['passed']
            if axis == 'joint':
                joint.append((job, result))
        for j, fields in suspect.items():
            job, result = joint[j]
            self._scan_current(i, j, job, [*fields, raw[j][i][2], result[2]], species, geo)
        return passed, joint

    def _scan_current(self, i, j, joint, fields, species, geo):
        """Diagnose a suspected root change on the jointly refined mesh."""
        spec = self._job_inputs[joint]
        general = spec["general"]
        lo = min(*fields, general.get("er_min", -100.))
        hi = max(*fields, general.get("er_max", 100.))
        # Include the actual solutions as well as samples between them.
        sample = np.unique(np.r_[np.linspace(lo, hi, 9), fields,
                                 np.linspace(min(fields), max(fields), 5)])
        settings = self.accuracy.refined(self._settings[i])
        jobs = []
        for k, field in enumerate(sample):
            request = deepcopy(spec)
            request["general"]["ambipolarsolve"] = False
            self._set_field(request, geo, field)
            folder = Path(joint).parent / f"scan{k:02}"
            folder.mkdir()
            jobs.append(self._schedule(folder, request, geo, settings))
        self.wait()
        charges = np.asarray(spec["speciesparameters"]["zs"])
        current = [float(charges @ self._read_face(job, i, species, geo)[0]) for job in jobs]
        intervals = root_intervals(sample, current, settings['er_search_tolerance_f'])
        self._record(event="current_scan", face=i, rho=float(self.rho[i]), probe=j,
                     level=self._levels[i]+1, Er=sample.tolist(), current=current, intervals=intervals)
        if len(intervals) != 1 or not np.any(np.abs(current) > settings['er_search_tolerance_f']):
            raise RuntimeError(f"Ambiguous SFINCS electric-field branch at rho={self.rho[i]:.8g}, "
                               f"probe={j}. Inspect current_scan in evaluations.jsonl")

    def wait(self):
        try:
            while self.processes:
                self._finish_first()
        except BaseException:
            self.cancel_pending()
            raise

    def _finish_first(self):
        wait_checked(self.processes[0], self.label)
        self.processes.pop(0)

    def cancel_pending(self):
        jobs, self.processes = self.processes, []
        cancel_jobs(jobs)

    def run_sfincs(self, rho, kns, kts, species, geo, pert_id):
        trial = getattr(self, '_tag', trial_tag(self.time))

        # get profile values on flux grid
        # these are 2d arrays, e.g. ns = ns[species_idx, rho_idx]
        ns, Ts, nu_ss = species.get_profiles_on_flux_grid(normalize=False, a_minor=geo.a_minor)

        run_dir = os.path.join(self.out_dir, f"{trial}-j{pert_id}")
        os.mkdir(run_dir)

        flux_files = []

        flux_dirs = [run_dir + f"/rho{n:02}" for n in np.arange(self.N_fluxtubes)]
        for r_id, flux_dir in enumerate(flux_dirs):
            os.mkdir(flux_dir)

            sfincs_namelist = deepcopy(self.namelist)
            sfincs_namelist["speciesparameters"]["nhats"] = (ns[:, r_id]).tolist()
            sfincs_namelist["speciesparameters"]["thats"] = (Ts[:, r_id]).tolist()
            sfincs_namelist["speciesparameters"]["dnhatdrns"] = (-ns[:, r_id]*kns[:, r_id]).tolist()
            sfincs_namelist["speciesparameters"]["dthatdrns"] = (-Ts[:, r_id]*kts[:, r_id]).tolist()
            sfincs_namelist["geometryparameters"]["rn_wish"] = rho[r_id]

            geo_file_path = os.path.abspath(os.fspath(geo.geo_file).strip())
            geo_filename = os.path.basename(geo_file_path)
            sfincs_namelist["geometryparameters"]["equilibriumfile"] = geo_filename

            if getattr(self, 'warm_start', False):
                seed = self._probe_seed if pert_id else self._seed
                if seed is not None:
                    self._set_field(sfincs_namelist, geo, seed[r_id])
            settings = self._settings[r_id] if hasattr(self, '_settings') else {}
            flux_files.append(SFINCS_FluxModel._schedule(self, Path(flux_dir), sfincs_namelist, geo, settings))
        return flux_files

    def _set_field(self, spec, geo, er):
        a_hat = self._wout_radius if geo.geo_option == "desc" else geo.a_minor
        spec['physicsparameters']['dphihatdrn'] = float(-a_hat * er)

    def _schedule(self, folder, spec, geo, settings):
        for key, value in settings.items():
            group = 'general' if key == 'er_search_tolerance_f' else 'resolutionparameters'
            spec[group][key] = value
        eq = spec['geometryparameters']['equilibriumfile']
        if getattr(self, '_geometry', None):
            # Link to a private snapshot, never to the user's mutable wout.
            snapshot = Path(self.out_dir) / ('wout-' + self._geometry + '.nc')
            if not snapshot.exists():
                shutil.copyfile(os.fspath(geo.geo_file).strip(), snapshot)
                if _digest(snapshot) != self._geometry:
                    raise RuntimeError("SFINCS equilibrium changed while being copied")
            try:
                os.link(snapshot, folder / eq)
            except OSError:
                shutil.copyfile(snapshot, folder / eq)
        else:
            shutil.copyfile(os.fspath(geo.geo_file).strip(), folder / eq)
        self.write_sfincs_input(str(folder / 'input.namelist'), spec)
        cached = None
        if getattr(self, 'cache_enabled', False):
            # Exact, run-local cache. This includes the field seed, bounds, tolerances,
            # stencil inputs, normalization, physics, wout and executable contents.
            key = (self._geometry, self._executable, _digest(folder / 'input.namelist'))
            cached = self._cache.get(key)
        if cached is None:
            job = self.submit_sfincs_job(str(folder))
        else:
            # Carry original evidence, then revalidate before using the raw result.
            for name in ('sfincsOutput.h5', 'output.out'):
                shutil.copyfile(Path(cached).with_name(name), folder / name)
            job = str(folder / 'sfincsOutput.h5')
            self._record(event='cache_hit', source=os.path.relpath(cached, self.out_dir),
                         target=os.path.relpath(job, self.out_dir))
        if hasattr(self, '_submitted'):
            self._submitted[job] = spec['speciesparameters']
            self._job_inputs[job] = spec
            if self.cache_enabled:
                self._job_keys[job] = key
        return job

    def submit_sfincs_job(self, flux_dir):
        # Wait before reusing a resource slot. With FIFO submission each slot
        # has completed before the next case assigned to it can be started.
        if len(self.processes) >= self.workers:
            self._finish_first()
        flux_file = os.path.join(flux_dir, "sfincsOutput.h5")
        sfincs_app = os.path.join(self.SFINCS_PATH, "sfincs")
        system = os.environ.get('GK_SYSTEM', 'local')
        ranks = str(self.mpis_per_sfincs)
        threads = str(self.cpus_per_sfincs)
        env = dict(os.environ, OMP_NUM_THREADS=threads)

        if self.run_command is not None:
            cmd = [*command_prefix(self.run_command), sfincs_app]
        elif system == 'perlmutter':
            cmd = ["srun", "-u", "-t", "0:30:00", "-N", "1", "--exact",
                   "--ntasks", ranks, "--cpus-per-task", threads, sfincs_app]
        elif system == 'stellar':
            cmd = ["srun", "-t", "4:00:00", "--exact", "--ntasks", ranks,
                   "-c", threads, sfincs_app]
        elif system == 'polaris':
            node, slot = divmod(self.sfincs_index % self.workers, self.cases_per_node)
            first = 32 + slot*self.cores_per_case
            cpu_lists = [','.join(str(cpu) for cpu in range(first + i*self.cpus_per_sfincs,
                                                          first + (i+1)*self.cpus_per_sfincs))
                         for i in range(self.mpis_per_sfincs)]
            hostfile = os.path.join(self.out_dir, f"local_hostfile.{node+1:02}")
            cmd = ["mpiexec", "-n", ranks, "--ppn", ranks, "--cpu-bind",
                   "list:" + ':'.join(cpu_lists), "--env", f"OMP_NUM_THREADS={threads}",
                   "--hostfile", hostfile, sfincs_app, "-ksp_view", "-mat_mumps_cntl_1", "1e-3"]
        elif system == 'summit':
            cmd = ["jsrun", "-n", "1", "-a", ranks, "-c",
                   str(self.mpis_per_sfincs*self.cpus_per_sfincs), "-g", "0",
                   f"-EOMP_NUM_THREADS={threads}", sfincs_app, "-ksp_view", "-mat_mumps_cntl_1", "1e-3"]
        else:
            cmd = ["mpirun", "-np", ranks, sfincs_app, "-ksp_max_it", "500"]

        # A failed KSP can bypass SFINCS' diagnostics monitor entirely.
        cmd.append("-ksp_converged_reason")
        self.info(f"> {cmd}")
        self.print_time()
        log_path = os.path.join(flux_dir, "output.out")
        self.processes.append(start_job(cmd, log_path, cwd=flux_dir, env=env))
        self.sfincs_index += 1
        return flux_file

    def _check_template(self):
        g, p = self.namelist["general"], self.namelist["physicsparameters"]
        if p.get("includephi1", False) or g.get("rhsmode", 1) != 1 or not g.get("solvesystem", True):
            raise ValueError("T3D uses SFINCS ambipolarSolve with RHSMode=1, solveSystem=T, includePhi1=F")
        if g.get("outputfilename", "sfincsOutput.h5") != "sfincsOutput.h5":
            raise ValueError("T3D requires outputFilename='sfincsOutput.h5'")
        lo, hi = g.get("er_min", -100.), g.get("er_max", 100.)
        ftol = g.get("er_search_tolerance_f", 1.e-10)
        ne = g.get("ner_ambipolarsolve", 20)
        if (not np.isfinite([lo, hi, ftol]).all() or lo >= hi or ftol <= 0.
                or not isinstance(ne, int) or ne < 4):
            raise ValueError("Invalid SFINCS Brent bounds, tolerance or NEr_ambipolarSolve")
        if any(p.get(k, 0.) != 0. for k in ("er", "dphihatdpsin", "dphihatdpsihat", "dphihatdrhat")):
            raise ValueError("For gradient coordinate 3 specify only dPhiHatdrN = -aHat * Er as initial guess")
        if not np.isfinite(p.get("dphihatdrn", 0.)):
            raise ValueError("Nonfinite dPhiHatdrN")

    @staticmethod
    def _check_solver_log(path, fixed=False):
        # Check each trial independently. For zero drive the residual can
        # vanish at initialization, so PETSc legitimately does no KSP work.
        trials = []
        brent = False
        with Path(path).with_name("output.out").open(errors="replace") as log:
            for line in log:
                if any(s in line for s in ("Linear solve did not converge", "KSP_DIVERGED",
                                           "(KSP) did not converge", "PETSC ERROR", "DIVERGED_LINEAR_SOLVE")):
                    raise RuntimeError(f"SFINCS linear solve failed in {path}: {line.strip()}")
                if ("Entering main solver loop." if fixed else "Solving with Er =") in line:
                    trials.append(dict(ksp=0, residuals=[], done=False))
                if trials:
                    trial = trials[-1]
                    trial["ksp"] += line.count("Linear solve converged due to CONVERGED_")
                    if "Residual function norm:" in line:
                        token = line.split("Residual function norm:", 1)[1].split()[0]
                        trial["residuals"].append(float(token.replace("D", "E")))
                    if "Done with the main solve." in line:
                        trial["done"] = True
                brent |= "Brent algorithm successful" in line
        valid = sum(t["ksp"] == 1 or (t["ksp"] == 0 and t["done"] and t["residuals"] == [0.])
                    for t in trials)
        complete = len(trials) == 1 if fixed else brent and len(trials) >= 3
        if not complete or valid != len(trials):
            raise RuntimeError(f"Missing SFINCS Brent/KSP confirmation ({valid}/{len(trials)}) in {path}")

    def _check_result(self, path, f, rho, geo, particle):
        request = getattr(self, "_job_inputs", {}).get(path, self.namelist)
        fixed = not request["general"].get("ambipolarsolve", True)
        self._check_solver_log(path, fixed=fixed)

        def match(key, expected):
            value = np.asarray(f[key][()])
            if value.shape != np.shape(expected) or not np.allclose(value, expected, rtol=1.e-10, atol=1.e-14):
                raise ValueError(f"Unexpected SFINCS {key} in {path}")

        match("rN", rho)
        match("psiN", rho**2)
        match("aHat", self._wout_radius if getattr(geo, "geo_option", None) == "desc" else geo.a_minor)
        match("inputRadialCoordinate", 3)
        match("inputRadialCoordinateForGradients", 3)
        match("geometryScheme", 5)
        match("RHSMode", 1)
        match("includePhi1", f["integerToRepresentFalse"][()])
        for key in ("Delta", "alpha", "nu_n"):
            match(key, self.namelist["physicsparameters"][key])
        expected = self._submitted[path]
        for key in ("Zs", "mHats", "nHats", "THats", "dnHatdrN", "dTHatdrN"):
            match(key, expected[key.lower() + ("s" if key.startswith("d") else "")])
        er = np.asarray(f["Er"][()])
        if er.size != 1 or not np.isfinite(er.item()):
            raise ValueError(f"Invalid SFINCS Er in {path}")
        # Some v3 builds leave dPhiHatd* at the initial guess. Test the
        # actual returned charge flux independently of potential metadata.
        flux = np.asarray(expected["zs"]) * particle
        residual, scale = abs(np.sum(flux)), np.max(np.abs(flux))
        ftol = request["general"].get("er_search_tolerance_f", 1.e-10)
        if getattr(self, 'certify_steady', False):
            for grid in ('Ntheta', 'Nzeta', 'Nxi', 'Nx', 'solverTolerance'):
                match(grid, request['resolutionparameters'][grid.lower()])
        if fixed:
            # A fixed-field reference generally has nonzero radial current.
            match("Er", -request["physicsparameters"]["dphihatdrn"] / float(f["aHat"][()]))
            return
        limit = min(ftol, self.current_atol + self.current_rtol * scale)
        if not np.isfinite(residual) or residual > limit:
            raise RuntimeError(f"SFINCS ambipolarity failed in {path}: Er={er.item():.9g}, "
                               f"|sum Z Gamma|={residual:.4g}, max|Z Gamma|={scale:.4g}, "
                               f"limit={limit:.4g}. Check the root and Er_search_tolerance_f.")

    def _read_face(self, out, r_id, species, geo):
        import h5py
        er = None
        with h5py.File(out, 'r') as f:
            def scalar(key):
                value = np.asarray(f[key][...])
                if value.size != 1:
                    raise ValueError(f"Malformed SFINCS status {key}: {out}")
                return value.item()

            true = scalar("integerToRepresentTrue") if "integerToRepresentTrue" in f else 1
            if "finished" not in f or scalar("finished") != true:
                raise RuntimeError(f"SFINCS output is not marked finished: {out}")
            if "didNonlinearCalculationConverge" in f and scalar("didNonlinearCalculationConverge") != true:
                raise RuntimeError(f"SFINCS nonlinear solve did not converge: {out}")
            if "includePhi1" in f:
                include_phi1 = scalar("includePhi1") == true
            else:
                # Older files may omit the configuration metadata.
                include_phi1 = self.namelist["physicsparameters"].get("includephi1", False)
            suffix = "vd" if include_phi1 else "vm"

            def final_flux(kind):
                data = f[f"{kind}Flux_{suffix}_rN"]
                if data.ndim != 2 or data.shape[0] != species.N_species or data.shape[1] == 0:
                    raise ValueError(f"Malformed SFINCS {kind} flux array: {out}")
                if "NIterations" in f and scalar("NIterations") != data.shape[1]:
                    raise ValueError(f"Incomplete SFINCS {kind} flux history: {out}")
                y = data[:, -1]
                if not np.all(np.isfinite(y)):
                    raise ValueError(f"Nonfinite SFINCS {kind} flux: {out}")
                return y

            particle = final_flux("particle")
            heat = final_flux("heat")
            if self.namelist.get("general", {}).get("ambipolarsolve", False):
                self._check_result(out, f, self.rho[r_id], geo, particle)
                er = float(np.asarray(f['Er'][()]).item())
        if getattr(self, 'cache_enabled', False):
            self._cache[self._job_keys[out]] = out
        return particle, heat, er

    def read_sfincs_fluxes(self, outs_j, species, geo, norms):
        if len(outs_j) != self.N_fluxtubes:
            raise ValueError("SFINCS requires one output per transport face")
        return self._normalize(self._read_batch(outs_j, species, geo), species, geo, norms)

    def _normalize(self, group, species, geo, norms):
        pflux = np.stack([face[0] for face in group], axis=1).astype(float)
        qflux = np.stack([face[1] for face in group], axis=1).astype(float)
        # SFINCS rN particle/energy units are nbar*vbar/Rbar and
        # nbar*vbar^3*mbar/Rbar. Invert the same discrete face factors as
        # Species.Fn_plus and Species.Fp_plus, respectively.
        n, p = species.ref_species.n(), species.ref_species.p()
        particle_factor = (p**1.5/n**.5).toFluxProfile().profile
        energy_factor = p.toFluxProfile().profile**2.5/n.toFluxProfile().profile**1.5
        radial_scale = geo.Btor**2 / geo.grho.profile * norms.rho_star**-2 * norms.a_meters
        speed_ratio = np.sqrt(2/norms.vtfac)
        pflux *= speed_ratio * radial_scale / particle_factor
        qflux *= 2 * speed_ratio * radial_scale / energy_factor

        self.info(f'\n  {self.label}: qflux = {qflux}\n')
        self.info(f'\n  {self.label}: pflux = {pflux}\n')
        return pflux, qflux

    def write_sfincs_input(self, fout, namelist):
        # Reset lower bounds for all arrays written by T3D. An indexed input
        # template can otherwise keep its start_index after replacement.
        start_index = namelist["speciesparameters"].start_index
        for key in ("zs", "mhats", "nhats", "thats", "dnhatdrns", "dthatdrns"):
            start_index.pop(key, None)
        f90nml.write(namelist, fout)
        self.info(f'  wrote input: {fout}')

    def read_sfincs_input(self, fin):
        # Fortran reads groups sequentially without rewinding. Missing
        # groups must be inserted at their own position, never appended.
        original = f90nml.read(fin)
        self.namelist = f90nml.Namelist()
        for name in ('general', 'geometryparameters', 'speciesparameters',
                     'physicsparameters', 'resolutionparameters',
                     'othernumericalparameters', 'preconditioneroptions',
                     'export_f', 'adjointoptions'):
            self.namelist[name] = original.pop(name, f90nml.Namelist())
        self.namelist.update(original)
        self.filename = fin

    def print_time(self):

        dt = datetime.now()
        self.info(f'  time: {dt}')
        # ts = datetime.timestamp(dt)
        # print('  time', ts)
