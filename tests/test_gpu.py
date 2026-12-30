"""GPU ray-tracing against the float64 CPU result.

``single`` runs the routine that NVIDIA GPUs use, compiled for the CPU, so its logic is
tested everywhere. ``metal`` and ``cuda`` need the hardware.
"""

import numpy as np
import pytest
from numba import njit
from synthetic import Spec, write_ramses

import ozymandias as oz
from ozymandias import gpu
from ozymandias.gpu import march

FIELDS = ["density", "pressure"]


@pytest.fixture(autouse=True)
def cache(tmp_path_factory, monkeypatch):
    monkeypatch.setenv("OZY_CACHE_DIR", str(tmp_path_factory.getbasetemp() / "cache"))


_pixel = njit(march.pixel)


@njit
def _image(n, mode, power, samples, nq, finest, size, roots, child, values, back, a, b, c, d, e, image):
    path, tau = np.empty(march.DEEPEST, np.int32), np.empty(march.CHANNELS, np.float32)
    for r in range(n):
        _pixel(r, mode, power, samples, nq, finest, size, roots, child, values, back,
               a, b, c, d, e, path, tau, image)  # fmt: skip


class Single:
    upload = staticmethod(lambda info, roots, child: (int(info[0]), info[1:], roots, child))
    values = staticmethod(lambda array: array)

    @staticmethod
    def run(tree, table, back, rays, mode, power, samples, nq):
        n = len(rays[0]) // samples
        image = np.empty((n, 2 * nq if mode == march.LIGHT else nq), np.float32)
        _image(n, mode, bool(power), samples, nq, *tree, table, back, *rays, image)
        return image


@pytest.fixture(params=["single", "metal", "cuda"])
def backend(request, monkeypatch):
    if request.param == "single":
        choose = gpu.choose
        monkeypatch.setattr(gpu, "choose", lambda b, *a: Single if b == "single" else choose(b, *a))
    else:
        module, problem = gpu._load(request.param)
        if module is None:
            pytest.skip(problem.splitlines()[0][:80])
    return request.param


def around(level, x):
    return np.all(np.abs(x - 0.7) < 2.0 / 2**level, axis=1)


@pytest.fixture(scope="module", params=["periodic", "walls", "deep"])
def ds(request, tmp_path_factory):
    spec = dict(
        periodic=Spec(fields=FIELDS, boxlen=0.7, levelmax=5),
        walls=Spec(fields=FIELDS, levelmax=5, boundary=True, units=(3e24, 1e-30, 3e17)),
        # Tiny cells far from the origin: positions relative to the box would lose digits.
        deep=Spec(fields=FIELDS, levelmin=2, levelmax=18, refine=around),
    )[request.param]
    return oz.load(write_ramses(tmp_path_factory.mktemp("sim"), spec)[0])


def cameras(ds):
    w = float(ds.meta.width[0])
    return {
        "tilted": oz.Parallel(los=[1, 2, 3], width=1.2 * w, resolution=60),
        "along the grid": oz.Parallel(los="x", width=w, resolution=64, samples=2),
        "slab": oz.Parallel(los=[1, 1, 0], width=w, resolution=40, depth=0.3 * w),
        "perspective": oz.Perspective(np.array([0.5, 0.4, 1.6]) * w, [0, 0.1, -1], fov=50, resolution=50),
        "sky": oz.Healpix(16, position=np.array([0.7, 0.7, 0.7]) * w, near=0.01 * w, far=0.6 * w, samples=2),
        "tiny view": oz.Parallel(los=[1, 2, 3], width=1e-4 * w, resolution=30),
    }


@pytest.mark.parametrize("name", ["tilted", "along the grid", "slab", "perspective", "sky", "tiny view"])
def test_same_as_cpu(ds, backend, name):
    camera = cameras(ds)[name]
    cells = ds.cells(frame=ds.frame(np.array([0.7, 0.7, 0.7]) * ds.meta.width))
    for kw in (dict(), dict(weight="pressure"), dict(operation="max"), dict(per_solid_angle=True)):
        fields = ["density", "level", "pressure / density"]
        want = cells.trace(camera, fields, **kw)
        got = cells.trace(camera, fields, backend=backend, **kw)
        for f in fields:
            a, b = got.data[f], want.data[f]
            top = np.nanmax(np.abs(b))
            # A ray along a face or edge may see the cells on either side.
            wrong = ~np.isclose(a, b, rtol=2e-5, atol=2e-6 * top, equal_nan=True)
            assert wrong.mean() < (0.02 if name == "tilted" or name == "tiny view" else 0.01), (kw, f)
            assert np.nansum(a) == pytest.approx(np.nansum(b), rel=1e-3)
    path = cells.trace(camera, "level / level", backend=backend).data["level / level"]
    want = cells.trace(camera, "level / level").data["level / level"]
    np.testing.assert_allclose(path, want, rtol=5e-6, atol=5e-6 * want.max())


def test_light(ds, backend):
    w = float(ds.meta.width[0])
    cells = ds.cells()
    camera = oz.Parallel(los=[1, 2, 3], width=1.1 * w, resolution=40, samples=2)
    for strength in (0.0, 1e-7, 0.3, 40.0, 1e6):
        kappa = [f"{strength} * level / unit('code_length')", "0 / dx"]
        back = [ds.quantity(5.0, "code_density*code_length"), ds.quantity(1.0, "code_pressure*code_length")]
        want = cells.radiate(camera, ["density", "pressure"], kappa, background=back)
        got = cells.radiate(camera, ["density", "pressure"], kappa, background=back, backend=backend)
        for f in ("density", "pressure"):
            np.testing.assert_allclose(got.data[f], want.data[f], rtol=2e-3, atol=2e-4 * want.data[f].max())
            assert np.median(np.abs(got.data[f] / want.data[f] - 1)) < 3e-6
            np.testing.assert_allclose(got.optical_depth[f], want.optical_depth[f], rtol=1e-3)


def test_batches_join_seamlessly(ds, backend, monkeypatch):
    from ozymandias.rays import trace

    cells, camera = ds.cells(), oz.Healpix(8, samples=2)
    whole = cells.trace(camera, "density", backend=backend).data["density"]
    small = trace._on_gpu
    monkeypatch.setattr(trace, "_on_gpu", lambda *a: small(*a, batch=1000))
    np.testing.assert_array_equal(cells.trace(camera, "density", backend=backend).data["density"], whole)


def test_choice_of_backend(ds, monkeypatch):
    cells, camera = ds.cells(), oz.Parallel(resolution=4)
    with pytest.raises(ValueError, match="backend"):
        cells.trace(camera, "density", backend="tpu")
    monkeypatch.setattr(gpu, "_load", lambda name: (None, "not here"))
    with pytest.raises(RuntimeError, match="metal: not here"):
        cells.trace(camera, "density", backend="gpu")
    monkeypatch.setattr(gpu, "WORTHWHILE", -(10**9))
    want = cells.trace(camera, "density").data["density"]
    np.testing.assert_array_equal(cells.trace(camera, "density", backend="auto").data["density"], want)
    monkeypatch.setenv("OZY_BACKEND", "metal")
    with pytest.raises(RuntimeError):
        cells.trace(camera, "density")
    assert gpu.choose("auto", 10**9, 1, fits=False) is None
    with pytest.raises(ValueError, match="deep"):
        gpu.choose("gpu", 10**9, 1, fits=False)


def test_auto_waits_for_enough_rays(monkeypatch):
    monkeypatch.setattr(gpu, "_load", lambda name: (Single, None))
    assert gpu.choose("auto", 30_000, 1000, fits=True) is Single
    assert gpu.choose("auto", 30_000, 10**6, fits=True) is None
    assert gpu.choose("gpu", 10, 10**6, fits=True) is Single
    monkeypatch.delenv("OZY_BACKEND", raising=False)
    assert gpu.choose(None, 10**9, 1, fits=True) is None
