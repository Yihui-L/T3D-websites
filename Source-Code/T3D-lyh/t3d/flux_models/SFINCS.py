import numpy as np
from copy import deepcopy
import f90nml
from datetime import datetime
import os
from pathlib import Path
import shutil
from t3d.FluxModels import FluxModel
from t3d.Logbook import logbook
from t3d.flux_models._external import (
    available_cpus, cancel_jobs, command_prefix, require_outputs, run_workspace,
    start_job, trial_tag, wait_checked, worker_count,
)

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
        # full command line will be cmd = f"{self.run_command} {gx_app} {f_in}"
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

        # base profiles case
        pert_id = 0
        # get gradient values on flux grid
        # these are 2d arrays, e.g. kn_sj = kap_n[s, j]
        kn0_sj, kT0_sj, kp0_sj, dkap = species.get_grads_on_flux_grid(pert_n=None, pert_T=None)
        self.dkap_jk.append(dkap)  # this is a dummy entry, unused
        outs_j = self.run_sfincs(rho_j, kn0_sj, kT0_sj, species, geo, pert_id)
        self.outs_jk.append(outs_j)

        # perturbed density cases
        # for each evolved density species, need to perturb density
        for stype in species.n_evolve_keys:
            pert_id = pert_id + 1
            kn_sj, kT_sj, kp_sj, dkap = species.get_grads_on_flux_grid(pert_n=stype, pert_T=None)
            self.dkap_jk.append(dkap)
            outs_j = self.run_sfincs(rho_j, kn_sj, kT_sj, species, geo, pert_id)
            self.outs_jk.append(outs_j)

        # perturbed temperature cases
        # for each evolved temperature species, need to perturb temperature
        for stype in species.T_evolve_keys:
            pert_id = pert_id + 1
            kn_sj, kT_sj, kp_sj, dkap = species.get_grads_on_flux_grid(pert_n=None, pert_T=stype)
            self.dkap_jk.append(dkap)
            outs_j = self.run_sfincs(rho_j, kn_sj, kT_sj, species, geo, pert_id)
            self.outs_jk.append(outs_j)

    def collect_results(self, species, geo, norms):
        # collect parallel runs
        self.wait()

        for outputs in self.outs_jk:
            require_outputs(outputs, self.label)

        # read SFINCS output data and pass results to species
        # base
        pert_id = 0
        # Validate the base and all probes before modifying any transport array.
        results = [self.read_sfincs_fluxes(paths, species, geo, norms) for paths in self.outs_jk]
        pflux0_sj, qflux0_sj = results[pert_id]
        species.add_flux(pflux0_sj, qflux0_sj, None, label=self.label)

        pert_id = pert_id + 1

        # perturbed density cases
        for stype in species.n_evolve_keys:
            dkn_j = self.dkap_jk[pert_id]
            pflux_sj, qflux_sj = results[pert_id]
            dpflux_dkn_sj = (pflux_sj - pflux0_sj) / dkn_j
            dqflux_dkn_sj = (qflux_sj - qflux0_sj) / dkn_j
            species.add_dflux_dkn(stype, dpflux_dkn_sj, dqflux_dkn_sj, None)
            pert_id = pert_id + 1

        # perturbed temperature cases
        for stype in species.T_evolve_keys:
            dkT_j = self.dkap_jk[pert_id]
            pflux_sj, qflux_sj = results[pert_id]
            dpflux_dkT_sj = (pflux_sj - pflux0_sj) / dkT_j
            dqflux_dkT_sj = (qflux_sj - qflux0_sj) / dkT_j
            species.add_dflux_dkT(stype, dpflux_dkT_sj, dqflux_dkT_sj, None)
            pert_id = pert_id + 1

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
        trial = trial_tag(self.time)

        # get profile values on flux grid
        # these are 2d arrays, e.g. ns = ns[species_idx, rho_idx]
        ns, Ts, nu_ss = species.get_profiles_on_flux_grid(normalize=False, a_minor=geo.a_minor)

        run_dir = os.path.join(self.out_dir, f"{trial}-j{pert_id}")
        os.mkdir(run_dir)

        flux_files = []

        flux_dirs = [run_dir + f"/rho{n:02}" for n in np.arange(self.N_fluxtubes)]
        for r_id, flux_dir in enumerate(flux_dirs):
            os.mkdir(flux_dir)
            input_file = flux_dir + "/input.namelist"

            sfincs_namelist = deepcopy(self.namelist)
            sfincs_namelist["speciesparameters"]["nhats"] = (ns[:, r_id]).tolist()
            sfincs_namelist["speciesparameters"]["thats"] = (Ts[:, r_id]).tolist()
            sfincs_namelist["speciesparameters"]["dnhatdrns"] = (-ns[:, r_id]*kns[:, r_id]).tolist()
            sfincs_namelist["speciesparameters"]["dthatdrns"] = (-Ts[:, r_id]*kts[:, r_id]).tolist()
            sfincs_namelist["geometryparameters"]["rn_wish"] = rho[r_id]

            geo_file_path = os.path.abspath(os.fspath(geo.geo_file).strip())
            geo_filename = os.path.basename(geo_file_path)
            shutil.copyfile(geo_file_path, os.path.join(flux_dir, geo_filename))
            sfincs_namelist["geometryparameters"]["equilibriumfile"] = geo_filename

            self.write_sfincs_input(input_file,sfincs_namelist)
            flux_files.append(self.submit_sfincs_job(flux_dir))
            if hasattr(self, "_submitted"):
                self._submitted[flux_files[-1]] = sfincs_namelist["speciesparameters"]
        return flux_files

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
    def _check_solver_log(path):
        # One KSP solve per trial field in v3 linear ambipolar mode. Do not
        # treat SNES's intentional single nonlinear step as KSP divergence.
        trials = successes = 0
        brent = False
        with Path(path).with_name("output.out").open(errors="replace") as log:
            for line in log:
                if any(s in line for s in ("Linear solve did not converge", "KSP_DIVERGED",
                                           "(KSP) did not converge", "PETSC ERROR", "DIVERGED_LINEAR_SOLVE")):
                    raise RuntimeError(f"SFINCS linear solve failed in {path}: {line.strip()}")
                trials += line.count("Solving with Er =")
                successes += line.count("Linear solve converged due to CONVERGED_")
                brent |= "Brent algorithm successful" in line
        if not brent or trials < 3 or trials != successes:
            raise RuntimeError(f"Missing SFINCS Brent/KSP confirmation ({successes}/{trials}) in {path}")

    def _check_result(self, path, f, rho, geo, particle):
        self._check_solver_log(path)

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
        # This build only refreshes Er after the search. dPhiHatd* may
        # still contain the initial guess. Test the actual returned flux.
        flux = np.asarray(expected["zs"]) * particle
        residual, scale = abs(np.sum(flux)), np.max(np.abs(flux))
        ftol = self.namelist["general"].get("er_search_tolerance_f", 1.e-10)
        limit = min(ftol, self.current_atol + self.current_rtol * scale)
        if not np.isfinite(residual) or residual > limit:
            raise RuntimeError(f"SFINCS ambipolarity failed in {path}: Er={er.item():.9g}, "
                               f"|sum Z Gamma|={residual:.4g}, max|Z Gamma|={scale:.4g}, "
                               f"limit={limit:.4g}. Check the root and Er_search_tolerance_f.")

    def read_sfincs_fluxes(self, outs_j, species, geo, norms):
        import h5py

        if len(outs_j) != self.N_fluxtubes:
            raise ValueError("SFINCS requires one output per transport face")
        pflux = np.zeros((species.N_species, self.N_fluxtubes))
        qflux = np.zeros_like(pflux)

        for r_id, out in enumerate(outs_j):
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

                pflux[:, r_id] = final_flux("particle")
                qflux[:, r_id] = final_flux("heat")
                if self.namelist.get("general", {}).get("ambipolarsolve", False):
                    self._check_result(out, f, self.rho[r_id], geo, pflux[:, r_id])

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
