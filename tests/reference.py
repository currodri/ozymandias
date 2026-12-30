"""A deliberately plain RAMSES reader that walks every record of every file.

It shares no code with the package, so agreement between them is meaningful.
"""

import re
from pathlib import Path

import numpy as np
from scipy.io import FortranFile


def files(path, kind):
    found = [p for p in Path(path).rglob(f"{kind}_*.out*") if re.search(r"\.out\d+$", p.name)]
    return sorted(found, key=lambda p: int(p.name.rsplit("out", 1)[1]))


def _real(f, n):
    data = f.read_record("u1")
    return np.frombuffer(data.tobytes(), {4: "<f4", 8: "<f8"}[len(data) // n])


def read(path, kinds=("hydro",)):
    """All leaf cells: dict with level, centre in coarse units, owner and values."""
    out = {"level": [], "x": [], "cpu": []} | {k: [] for k in kinds}
    for cpu, amr in enumerate(files(path, "amr")):
        a = FortranFile(amr)
        others = [FortranFile(files(path, k)[cpu]) for k in kinds]
        ncpu, ndim = a.read_ints()[0], a.read_ints()[0]
        a.read_ints()
        nlev = a.read_ints()[0]
        a.read_ints()
        nb = a.read_ints()[0]
        for _ in range(1 + 1 + 11 + 2):
            a.read_record("u1")
        count = a.read_ints().reshape(nlev, ncpu)
        a.read_ints()
        if nb:
            a.read_ints(), a.read_ints()
            count = np.hstack([count, a.read_ints().reshape(nlev, nb)])
        for _ in range(3 + 3):
            a.read_record("u1")
        for o, k in zip(others, kinds, strict=True):
            for _ in range(4 if k == "grav" else 6):
                o.read_record("u1")
        t = 2**ndim
        for il in range(nlev):
            for dom in range(ncpu + nb):
                n = count[il, dom]
                heads = [(o.read_ints()[0], o.read_ints()[0]) for o in others]
                assert all(h == (il + 1, n) for h in heads)
                if n == 0:
                    continue
                for _ in range(3):
                    a.read_ints()
                xg = np.stack([_real(a, n) for _ in range(ndim)], 1).astype(float)
                for _ in range(1 + 2 * ndim):
                    a.read_ints()
                son = np.stack([a.read_ints() for _ in range(t)])
                for _ in range(2 * t):
                    a.read_ints()
                values = []
                for o, k in zip(others, kinds, strict=True):
                    nvar = _nvar(path, k, cpu)
                    values.append(np.stack([[_real(o, n) for _ in range(nvar)] for _ in range(t)]))
                if dom != cpu:
                    continue
                for c in range(t):
                    leaf = son[c] == 0
                    offset = (np.array([(c >> d) & 1 for d in range(ndim)]) - 0.5) * 0.5 ** (il + 1)
                    out["x"].append(xg[leaf] + offset)
                    out["level"].append(np.full(leaf.sum(), il + 1))
                    out["cpu"].append(np.full(leaf.sum(), cpu))
                    for k, v in zip(kinds, values, strict=True):
                        out[k].append(v[c][:, leaf])
        for o in others:  # everything must have been consumed
            assert o._fp.read(1) == b""
    return {k: np.concatenate(v, axis=-1 if k in kinds else 0) for k, v in out.items()}


_cache = {}


def _nvar(path, kind, cpu):
    """Count variables by walking records until the next level header."""
    key = (str(path), kind)
    if key not in _cache:
        for file in files(path, kind):
            f = FortranFile(file)
            for _ in range(4 if kind == "grav" else 6):
                head = f.read_record("u1")
            ndim = int(re.search(r"ndim\s*=\s*(\d+)", _info(path))[1])
            try:
                while True:
                    f.read_ints()
                    n = f.read_ints()[0]
                    if n:
                        break
            except Exception:
                continue
            records = 0
            try:
                size = None
                while True:
                    head = f.read_record("u1")
                    size = size or len(head)
                    if len(head) != size or size == 4:
                        break
                    records += 1
            except Exception:
                pass
            if records and records % 2**ndim == 0:
                _cache[key] = records // 2**ndim
                break
        else:
            raise RuntimeError(f"cannot count variables in {path}")
    return _cache[key]


def _info(path):
    return next(Path(path).glob("info_[0-9]*.txt")).read_text()
