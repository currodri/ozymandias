"""Gravity of chosen masses, through pytreegrav."""

import numpy as np
import unyt

# Softening radius, in cell sizes, at which pytreegrav's spline has the potential of a
# uniform cube at its centre: 2.8 / h = 2.38008 / dx.
CUBE = 2.8 / 2.3800774


def _library():
    try:
        import pytreegrav
    except ImportError:
        raise ImportError("gravity needs pytreegrav: pip install 'ozymandias-ramses[gravity]'") from None
    return pytreegrav


class Source:
    """Masses whose pull can be used in expressions as ``accel("name")``."""

    def __init__(self, ds, table, mass, softening=None, theta=0.5, method="tree"):
        if ds.meta.ndim != 3:
            raise ValueError("gravity needs a 3D output")
        if method not in ("tree", "direct"):
            raise ValueError("method is 'tree' or 'direct'")
        if not 0 < theta <= 1.5:
            raise ValueError("theta must be between 0 and 1.5")
        _library()
        self.ds, self.theta, self.method = ds, float(theta), method
        if hasattr(table, "eval"):
            self.center = np.asarray(table.frame.center, float)
            self.mass = np.array(table.eval(mass, "code_mass"), float)
            x = np.stack([table._coordinate(a) for a in "xyz"], axis=1)
        else:
            x = np.atleast_2d(ds.length(table))
            if x.ndim != 2 or x.shape[1] != 3 or len(x) == 0:
                raise ValueError("positions need 3 columns and at least one row")
            self.center = np.asarray(ds.center, float)
            if hasattr(mass, "units"):
                mass = ds.quantity(mass.to_value("g"), "g").to_value("code_mass")
            self.mass = np.broadcast_to(np.asarray(mass, float), len(x)).copy()
        if self.mass.ndim != 1 or not np.all(self.mass >= 0):
            raise ValueError("source masses must be non-negative numbers")
        if softening is None:
            if not hasattr(table, "is_mesh"):
                raise ValueError('give the softening of these particles, such as softening=(20, "pc")')
            h = CUBE * table.raw("dx")
        elif isinstance(softening, str) and hasattr(table, "eval"):
            h = np.array(table.eval(softening, "code_length"), float)
        else:
            h = ds.length(softening)
        self.h = np.broadcast_to(h, self.mass.shape).astype(float)
        self.x = self._relative(x)
        self._tree = None
        # pytreegrav skips a source exactly at the target. A cell does feel its own
        # mass, so its targets are displaced by an amount that changes nothing else.
        self._shift = 1e-6 * self.h.min() if hasattr(table, "is_mesh") and len(self.h) else 0.0

    def _relative(self, x):
        """Positions about the source's centre, at the nearest periodic copy."""
        d = np.asarray(x, float) - self.center
        for a, (width, wraps) in enumerate(zip(self.ds.meta.width, self.ds.meta.periodic, strict=True)):
            if wraps:
                d[:, a] -= width * np.round(d[:, a] / width)
        return d

    def pull(self, kind, x, threads=None):
        """Acceleration or potential at positions ``x``, in code units."""
        import numba

        from ..parallel import num_threads

        lib = _library()
        x = self._relative(x) + self._shift
        if len(self.mass) == 0 or len(x) == 0:
            return np.zeros((len(x), 3) if kind == "accel" else len(x))
        si = unyt.physical_constants.G.to_value("m**3/kg/s**2")
        g = self.ds.quantity(si, "m**3/kg/s**2").to_value("code_length**3/code_mass/code_time**2")
        function = lib.AccelTarget if kind == "accel" else lib.PotentialTarget
        method = "tree" if self.method == "tree" else "bruteforce"
        before = numba.get_num_threads()
        numba.set_num_threads(min(num_threads(threads), numba.config.NUMBA_NUM_THREADS))
        try:
            if method == "tree" and self._tree is None:
                self._tree = lib.ConstructTree(self.x, self.mass, self.h)
            return function(x, self.x, self.mass, None, self.h, G=float(g), theta=self.theta, tree=self._tree,
                            parallel=True, method=method)  # fmt: skip
        finally:
            numba.set_num_threads(before)
