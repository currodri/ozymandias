"""Optional GPU backends for ray-tracing: Apple (MLX) and NVIDIA (numba-cuda).

GPUs work in float32. To keep that accurate at any depth of the mesh, a ray is followed
by the integer position of its cell plus its position inside that cell. Rays start in
float64 on the CPU.
"""

import os
from functools import cache

NAMES = ("cpu", "auto", "gpu", "metal", "cuda")
# "auto" uses a GPU from this many rays, plus one for every 20 cells, whose values are sent.
# Measured on an M4 Max against its 14 CPU cores.
WORTHWHILE = 20000


@cache
def _others():
    """Backends of other packages, from the entry point ``ozymandias.backends``."""
    from importlib.metadata import entry_points

    return {p.name: p for p in entry_points(group="ozymandias.backends") if p.name not in NAMES}


@cache
def _load(name):
    """The backend module, or the reason why it cannot be used."""
    try:
        if name == "metal":
            from . import metal as module
        elif name == "cuda":
            from . import cuda as module
        else:
            module = _others()[name].load()
        module.check()
    except Exception as error:  # drivers raise their own error types
        return None, f"{type(error).__name__}: {error}"
    return module, None


def choose(backend, rays, cells, fits):
    """Module to use, or None for the CPU. ``fits`` tells whether the mesh suits a GPU."""
    backend = backend or os.environ.get("OZY_BACKEND") or "cpu"
    if backend not in NAMES and backend not in _others():
        raise ValueError(f"backend is one of {', '.join([*NAMES, *_others()])}, not {backend!r}")
    if backend == "cpu" or (backend == "auto" and (rays < WORTHWHILE + cells // 20 or not fits)):
        return None
    if not fits:
        raise ValueError("this mesh is too deep for a GPU; use backend='cpu'")
    problems = []
    for name in ("metal", "cuda", *_others()) if backend in ("auto", "gpu") else (backend,):
        module, problem = _load(name)
        if module:
            return module
        problems.append(f"{name}: {problem}")
    if backend == "auto":
        return None
    raise RuntimeError(
        "no usable GPU. Install 'ozymandias-ramses[metal]' or 'ozymandias-ramses[cuda]'. "
        + "; ".join(problems)
    )
