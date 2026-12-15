"""Resolution checks for one SFINCS v3 transport face, independent of job execution."""

import math
import sys

import numpy as np


# SFINCS v3 globalVariables.F90 defaults and validateInput.F90 lower bounds.
_GRIDS = {"ntheta": (15, 5), "nzeta": (15, 1), "nxi": (16, 1), "nx": (5, 1)}
_ANGLES = ("ntheta", "nzeta")
_TOLS = ("solvertolerance", "er_search_tolerance_f")
_INT_MAX = 2**31 - 1


def _integer(name, value, minimum):
    if type(value) is not int or not minimum <= value <= _INT_MAX:
        raise ValueError(f"{name} must be an integer in [{minimum}, {_INT_MAX}]")
    return value


def _number(name, value):
    if type(value) not in (float, int) or not 0 <= value <= sys.float_info.max:
        raise ValueError(f"{name} must be finite and nonnegative")
    return float(value)


class Accuracy:
    """A check compares a working resolution to independent, finer reference solves.

    The caller promotes the working resolution at most max_refinements times.
    Flux tolerances refer to raw *_vm_rN values, before T3D normalization.
    Electric field tolerances refer to the SFINCS Er output (kV/m here).
    """

    def __init__(self, pars):
        self.enabled = pars.get("sfincs_convergence", False)
        if type(self.enabled) is not bool:
            raise ValueError("sfincs_convergence must be a boolean")
        self.interval = _integer("sfincs_check_interval", pars.get("sfincs_check_interval", 10), 1)
        self.max_refinements = _integer("sfincs_max_refinements", pars.get("sfincs_max_refinements", 2), 0)
        self.factor = _number("sfincs_refinement_factor", pars.get("sfincs_refinement_factor", 1.25))
        if self.factor <= 1:
            raise ValueError("sfincs_refinement_factor must exceed 1")
        self.flux_rtol = _number("sfincs_flux_rtol", pars.get("sfincs_flux_rtol", 0.02))
        self.particle_atol = _number("sfincs_particle_atol", pars.get("sfincs_particle_atol", 1.e-12))
        self.heat_atol = _number("sfincs_heat_atol", pars.get("sfincs_heat_atol", 1.e-12))
        self.er_rtol = _number("sfincs_er_rtol", pars.get("sfincs_er_rtol", 0.02))
        self.er_atol = _number("sfincs_er_atol", pars.get("sfincs_er_atol", 1.e-3))

    def initial(self, namelist):
        """Read effective grid sizes without changing the user's namelist."""
        res = namelist.get("resolutionparameters", {})
        general = namelist.get("general", {})
        odd = res.get("forceoddnthetaandnzeta", True)
        if type(odd) is not bool:
            raise ValueError("forceOddNthetaAndNzeta must be a boolean")
        settings = {}
        for name, (default, minimum) in _GRIDS.items():
            n = _integer(name, res.get(name, default), minimum)
            # Match the rounding in v3 createGrids.F90 before comparing meshes.
            settings[name] = (n | 1) if odd and name in _ANGLES else n
        for name, group, default in ((_TOLS[0], res, 1.e-6), (_TOLS[1], general, 1.e-10)):
            value = _number(name, group.get(name, default))
            if value == 0:
                raise ValueError(f"{name} must be positive")
            settings[name] = value
        return settings

    def refined(self, settings):
        """Jointly refine all coordinates and tighten the two tolerances by a decade."""
        finer = {}
        for name in _GRIDS:
            target = self.factor * settings[name]
            if not 0 < target <= _INT_MAX:
                raise ValueError(f"Refined {name} exceeds SFINCS integer range")
            n = math.ceil(target)
            finer[name] = (n | 1) if name in _ANGLES else n
        for name in _TOLS:
            finer[name] = settings[name] / 10.
            if not 0 < finer[name] < settings[name]:
                raise ValueError(f"Cannot tighten {name} further")
        return finer

    def variants(self, settings, full):
        """An isolated check always starts from the same unmodified baseline."""
        joint = self.refined(settings)
        checks = []
        if full:
            for name, value in joint.items():
                checks.append((name, {**settings, name: value}))
        checks.append(("joint", joint))
        return checks

    def compare_response(self, base, probe, finer_base, finer_probe):
        """For the same gradient increment the derivative has a common denominator."""
        def difference(x, y):
            return tuple(np.subtract(x[i], y[i]) for i in range(2)) + (0.,)

        report = self.compare(difference(probe, base), difference(finer_probe, finer_base), difference=True)
        return {k: report[k] for k in ("particle", "heat", "passed")}

    def compare(self, a, b, *, difference=False):
        """Compare each species separately and veto resolved electric-field sign flips."""
        report = {}
        size = np.size(a[0])
        for i, (name, atol, rtol) in enumerate((
            ("particle", self.particle_atol, self.flux_rtol),
            ("heat", self.heat_atol, self.flux_rtol),
            ("er", self.er_atol, self.er_rtol),
        )):
            x, y = np.asarray(a[i], dtype=float), np.asarray(b[i], dtype=float)
            expected = () if name == "er" else (size,)
            if not size or x.shape != expected or y.shape != expected:
                raise ValueError(f"Invalid SFINCS {name} shapes {x.shape}, {y.shape}, expected {expected}")
            with np.errstate(invalid="ignore", over="ignore"):
                error = np.abs(x - y)
                limit = (2 if difference else 1)*atol + rtol * np.maximum(np.abs(x), np.abs(y))
            if not np.isfinite(error).all() or not np.isfinite(limit).all():
                raise ValueError(f"Nonfinite SFINCS comparison for {name}")
            passed = bool(np.all(error <= limit))
            if name == "er":
                # Ignore opposite signs only if both samples are inside the
                # near-zero noise band. The mixed tolerance still applies.
                flip = bool((x < 0 < y or y < 0 < x) and max(abs(x), abs(y)) > atol)
                report["er_sign_change"] = flip
                passed = passed and not flip
            report[name] = {"abs_error": error.tolist(), "limit": limit.tolist(), "passed": passed}
        report["passed"] = all(report[k]["passed"] for k in ("particle", "heat", "er"))
        return report


def root_intervals(fields, currents, tolerance):
    """Count sampled near-zero regions and resolved sign changes exactly once.

    The result is diagnostic only. A finite scan cannot rule out missed roots.
    """
    x, j = np.asarray(fields), np.asarray(currents)
    if (x.ndim != 1 or j.shape != x.shape or x.size < 2 or
            not np.isfinite([x, j]).all() or np.any(np.diff(x) <= 0)):
        raise ValueError("Invalid electric field scan")
    intervals = []
    zero = np.abs(j) <= tolerance
    for i in range(x.size):
        if zero[i]:
            if i and zero[i-1]:
                intervals[-1][1] = float(x[i])
            else:
                intervals.append([float(x[i]), float(x[i])])
        elif i and not zero[i-1] and np.signbit(j[i]) != np.signbit(j[i-1]):
            intervals.append([float(x[i-1]), float(x[i])])
    return intervals
