"""Write small RAMSES and mini-ramses outputs with known content.

The files follow the record order of ``backup_amr``, ``backup_hydro``,
``backup_poisson`` and ``backup_part``. Octs that a CPU stores for its
neighbours, and boundary octs, carry the value ``POISON`` so that a reader
which picks the wrong block is caught.
"""

import struct
from dataclasses import dataclass, field

import numpy as np

from ..io.ramses import hilbert

POISON = -999.0


def value(k, x, level):
    """Known value of variable ``k`` at cell centres ``x``."""
    weights = np.array([1.0, 10.0, 100.0])[: x.shape[1]]
    return (k + 1) * 1000 + x @ weights + 0.01 * level


def quad(n):
    """IEEE binary128 bytes of a non-negative integer."""
    if n == 0:
        return bytes(16)
    e = n.bit_length() - 1
    mantissa = (n << 112 >> e) & ((1 << 112) - 1)
    return (((e + 16383) << 112) | mantissa).to_bytes(16, "little")


@dataclass
class Spec:
    ndim: int = 3
    ncpu: int = 3
    levelmin: int = 2
    levelmax: int = 4
    nlevelmax: int | None = None  # deepest level the code allows
    boxlen: float = 1.0
    real: str = "f8"
    hydro: str | None = None  # precision of hydro, if different
    quadhilbert: bool = False
    boundary: bool = False
    descriptor: str = "v1"  # v1, legacy or none
    nvar_error: int = 0  # wrong count in the hydro header
    npart: int = 50
    longint: bool = False
    family: bool = True
    grouped: bool = False
    units: tuple = (1.0, 1.0, 1.0)
    fields: list = field(default_factory=lambda: ["density", "velocity_x", "pressure"])
    refine: object = None  # (level, x) -> which cells to split
    values: object = None  # (name, x) -> values at points, instead of the numbers of ``value``
    particles: object = None  # rng -> x, velocity, mass and birth_time of stars, instead of random ones
    time: float = 0.5
    gamma: float = 1.4

    def wants(self, level, x):
        if level < self.levelmin:
            return np.ones(len(x), bool)
        if level >= self.levelmax:
            return np.zeros(len(x), bool)
        if self.refine:
            return self.refine(level, x)
        return np.sum((x - 0.3 * self.boxlen) ** 2, 1) < (0.45 * self.boxlen / 2 ** (level - 1)) ** 2


class Tree:
    def __init__(self, spec):
        self.spec = s = spec
        t = 2**s.ndim
        self.corner = np.stack([(np.arange(t) >> d) & 1 for d in range(s.ndim)], 1)
        octs = np.zeros((1, s.ndim), np.int64)
        self.levels = []  # (oct index, cell index, cell centre, refined)
        for level in range(1, s.levelmax + 1):
            cells = 2 * octs[:, None] + self.corner
            x = (cells + 0.5) * s.boxlen / 2**level
            refined = s.wants(level, x.reshape(-1, s.ndim)).reshape(len(octs), t)
            self.levels.append((octs, cells, x, refined))
            octs = cells[refined]
        nmax = s.nlevelmax or s.levelmax
        self.nmax = nmax
        bits = hilbert.key_bits(1, nmax)
        self.keys = []
        for il, (octs, *_) in enumerate(self.levels):
            width = 1 << (nmax + 1 - il)  # father cell in units of the finest key grid
            self.keys.append(hilbert.hilbert_keys(octs * width + width // 2, bits))
        everything = np.sort(np.concatenate(self.keys))
        cuts = [everything[len(everything) * i // s.ncpu] for i in range(1, s.ncpu)]
        self.bounds = [0, *cuts, 1 << (s.ndim * (nmax + 1))]
        if not s.quadhilbert:
            self.bounds = [int(float(b)) for b in self.bounds]
            self.keys = [np.array([int(float(k)) for k in ks], object) for ks in self.keys]
        self.known = {}
        self.cpu = [np.searchsorted(np.array(self.bounds, object), k, "right") - 1 for k in self.keys]

    def values(self, name):
        """A field of ``spec.values`` on all levels. Split cells hold averages of their parts, as in RAMSES:
        by volume for densities, pressures and gravity, by mass for the rest."""
        if name in self.known:
            return self.known[name]
        s, out, below = self.spec, [None] * len(self.levels), None
        by_mass = name.startswith("velocity") and "density" in s.fields
        mass = self.values("density") if by_mass else None
        for il in range(len(self.levels) - 1, -1, -1):
            _, _, x, refined = self.levels[il]
            v = np.array(s.values(name, x.reshape(-1, s.ndim)), float).reshape(refined.shape)
            if below is not None and refined.any():
                w = mass[il + 1] if by_mass else np.ones_like(below)
                v[refined] = (below * w).sum(1) / w.sum(1)
            out[il] = below = v
        self.known[name] = out
        return out

    def leaves(self, lmax=None):
        """(level, cell index, centre) of all leaves in lexicographic order."""
        lmax = lmax or self.spec.levelmax
        level, ijk, x = [], [], []
        for il, (_, cells, centre, refined) in enumerate(self.levels[:lmax]):
            leaf = np.ones_like(refined) if il + 1 == lmax else ~refined
            level.append(np.full(leaf.sum(), il + 1))
            ijk.append(cells[leaf])
            x.append(centre[leaf])
        return np.concatenate(level), np.concatenate(ijk), np.concatenate(x)


def _rec(f, *arrays):
    data = b"".join(a if isinstance(a, bytes) else np.asarray(a).tobytes() for a in arrays)
    mark = struct.pack("<i", len(data))
    f.write(mark + data + mark)


def write_ramses(folder, spec, number=1):
    """Write the output and return the tree it was made from."""
    s, tree = spec, Tree(spec)
    out = folder / f"output_{number:05d}"
    out.mkdir(parents=True)
    rng = np.random.default_rng(1)
    i4 = lambda v: np.asarray(v, "<i4")  # noqa: E731
    dp = lambda v: np.asarray(v, "<" + s.real)  # noqa: E731
    hp = "<" + (s.hydro or s.real)
    t, nmax = 2**s.ndim, tree.nmax
    nb = 2 if s.boundary else 0
    shift = 1 if s.boundary else 0
    ncoarse = [3 if s.boundary else 1] * s.ndim + [1] * (3 - s.ndim)
    nvar = len(s.fields)
    particles = _particles(s, tree, rng)
    for cpu in range(s.ncpu):
        # Which octs each block of this file lists: own, others' (some), boundary.
        blocks = []
        for il in range(nmax):
            row = []
            for dom in range(s.ncpu + nb):
                if il >= len(tree.levels) or dom >= s.ncpu:
                    n = 2 if dom >= s.ncpu and il < 2 else 0
                    row.append(("boundary", n))
                    continue
                mine = np.flatnonzero(tree.cpu[il] == dom)
                if dom != cpu and il > 0:
                    mine = mine[rng.random(len(mine)) < 0.4]
                row.append((dom, mine))
            blocks.append(row)
        count = np.array([[r[1] if r[0] == "boundary" else len(r[1]) for r in row] for row in blocks])
        place = out / f"group_{cpu // 2 + 1:05d}" if s.grouped else out
        place.mkdir(exist_ok=True)
        name = lambda kind: place / f"{kind}_{number:05d}.out{cpu + 1:05d}"  # noqa: B023, E731
        with open(name("amr"), "wb") as f:
            for v in ([s.ncpu], [s.ndim], ncoarse, [nmax], [999], [nb], [int(count.sum())]):
                _rec(f, i4(v))
            _rec(f, dp([s.boxlen]))
            _rec(f, i4([2, 1, 1]))
            for n in (2, 2, 1, nmax, nmax):
                _rec(f, dp(np.zeros(n)))
            _rec(f, i4([0, 0]))
            for n in (3, 7, 5, 1):
                _rec(f, dp(np.zeros(n)))
            _rec(f, i4(np.zeros(s.ncpu * nmax)))
            _rec(f, i4(np.zeros(s.ncpu * nmax)))
            _rec(f, i4(count[:, : s.ncpu]))
            _rec(f, i4(np.zeros(10 * nmax)))
            if nb:
                _rec(f, i4(np.zeros(nb * nmax)))
                _rec(f, i4(np.zeros(nb * nmax)))
                _rec(f, i4(count[:, s.ncpu :]))
            _rec(f, i4(np.zeros(5)))
            _rec(f, b"hilbert".ljust(128))
            if s.quadhilbert:
                _rec(f, b"".join(quad(b) for b in tree.bounds))
            else:
                _rec(f, np.array(tree.bounds, "<f8"))
            for _ in range(3):
                _rec(f, i4(np.zeros(np.prod(ncoarse))))
            for il, row in enumerate(blocks):
                for dom, item in row:
                    if dom == "boundary":
                        if not item:
                            continue
                        n, xg, son = item, np.full((item, s.ndim), 0.25), np.zeros((t, item))
                    else:
                        n = len(item)
                        if not n:
                            continue
                        octs, _, _, refined = tree.levels[il]
                        xg = (octs[item] + 0.5) / 2**il + shift
                        son = refined[item].T * 7
                    for _ in range(3):
                        _rec(f, i4(np.zeros(n)))
                    for d in range(s.ndim):
                        _rec(f, dp(xg[:, d]))
                    for _ in range(1 + 2 * s.ndim):
                        _rec(f, i4(np.zeros(n)))
                    for c in range(t):
                        _rec(f, i4(son[c]))
                    for _ in range(2 * t):
                        _rec(f, i4(np.zeros(n)))

        def cell_file(kind, names, head, first):
            with open(name(kind), "wb") as f:  # noqa: B023
                for h in head:
                    _rec(f, h)
                for il, row in enumerate(blocks):  # noqa: B023
                    for dom, item in row:
                        n = item if dom == "boundary" else len(item)
                        _rec(f, i4([il + 1]))
                        _rec(f, i4([n]))
                        for c in range(t if n else 0):
                            for k, field_name in enumerate(names):
                                v = np.full(n, POISON)
                                if dom == cpu and s.values:  # noqa: B023
                                    v = tree.values(field_name)[il][item, c]
                                elif dom == cpu:  # noqa: B023
                                    v = value(first + k, tree.levels[il][2][item, c], il + 1)
                                _rec(f, v.astype(hp))

        head = [i4([v]) for v in (s.ncpu, nvar + s.nvar_error, s.ndim, nmax, nb)]
        cell_file("hydro", s.fields, [*head, dp([s.gamma])], 0)
        head = [i4([v]) for v in (s.ncpu, s.ndim + 1, nmax, nb)]
        cell_file("grav", ["potential", *(f"gravity_{a}" for a in "xyz"[: s.ndim])], head, 100)
        with open(name("part"), "wb") as f:
            mine = particles["cpu"] == cpu
            for v in ([s.ncpu], [s.ndim], [mine.sum()], [0] * 4, [0]):
                _rec(f, i4(v))
            _rec(f, dp([0]))
            _rec(f, dp([0]))
            _rec(f, i4([0]))
            for d in range(s.ndim):
                _rec(f, dp(particles["x"][mine, d]))
            for d in range(s.ndim):
                _rec(f, dp(particles["velocity"][mine, d]))
            _rec(f, dp(particles["mass"][mine]))
            _rec(f, particles["id"][mine].astype("<i8" if s.longint else "<i4"))
            _rec(f, i4(np.full(mine.sum(), s.levelmin)))
            if s.family:
                _rec(f, np.full(mine.sum(), 2, "i1"))
                _rec(f, np.full(mine.sum(), 0, "i1"))
            _rec(f, dp(particles["birth_time"][mine]))
    _text(out, s, tree, number)
    tree.particles = particles
    return out, tree


def _particles(s, tree, rng):
    if s.particles:
        out = s.particles(rng)
    else:
        x = rng.random((s.npart, s.ndim)) * s.boxlen
        ids = np.arange(1, s.npart + 1)
        out = {"x": x, "velocity": 2 * x, "mass": 0.5 * ids, "birth_time": np.full(s.npart, 0.1)}
    x = out["x"]
    cpu = np.zeros(len(x), int)
    for il in range(s.levelmax):
        size = s.boxlen / 2**il
        index = {tuple(o): c for o, c in zip(tree.levels[il][0], tree.cpu[il], strict=True)}
        for i, o in enumerate((x // size).astype(int)):
            cpu[i] = index.get(tuple(o), cpu[i])
    return out | {"id": np.arange(1, len(x) + 1), "cpu": cpu}


def _text(out, s, tree, number):
    keys = ["ncpu", "ndim", "levelmin", "levelmax", "ngridmax", "nstep_coarse"]
    vals = [s.ncpu, s.ndim, s.levelmin, s.levelmax, 999, 1]
    lines = [f"{k:<12}={v:>11}" for k, v in zip(keys, vals, strict=True)] + [""]
    reals = dict(boxlen=s.boxlen, time=s.time, aexp=1, H0=1, omega_m=1, omega_l=0, omega_k=0, omega_b=0)
    reals |= dict(zip(["unit_l", "unit_d", "unit_t"], s.units, strict=True))
    lines += [f"{k:<12}={v:23.15E}" for k, v in reals.items()]
    lines += ["", f"ordering type={'hilbert':<80}", "   DOMAIN   ind_min   ind_max"]
    (out / f"info_{number:05d}.txt").write_text("\n".join(lines) + "\n")
    if s.descriptor == "v1":
        body = "# version:  1\n# ivar, variable_name, variable_type\n"
        body += "".join(f"{i + 1:3d}, {n}, d\n" for i, n in enumerate(s.fields))
        (out / "hydro_file_descriptor.txt").write_text(body)
    elif s.descriptor == "legacy":
        body = f"nvar        ={len(s.fields):11d}\n"
        body += "".join(f"variable #{i + 1:2d}: {n}\n" for i, n in enumerate(s.fields))
        (out / "hydro_file_descriptor.txt").write_text(body)
    names = [f"position_{a}" for a in "xyz"[: s.ndim]] + [f"velocity_{a}" for a in "xyz"[: s.ndim]]
    kinds = ["d"] * (2 * s.ndim + 1) + ["i", "i"]
    names += ["mass", "identity", "levelp"]
    short = "pos vel mass iord level"
    if s.family:
        names, kinds = names + ["family", "tag"], kinds + ["b", "b"]
        short += " family tag"
    names, kinds = names + ["birth_time"], kinds + ["d"]
    if s.family:
        body = "# version:  1\n# ivar, variable_name, variable_type\n"
        body += "".join(f"{i + 1:3d}, {n}, {k}\n" for i, (n, k) in enumerate(zip(names, kinds, strict=True)))
        (out / "part_file_descriptor.txt").write_text(body)
    (out / f"header_{number:05d}.txt").write_text(f" Particle fields\n{short} tform \n")


def write_mini(folder, spec, nfile=2, bitmask=True, number=1):
    s, tree = spec, Tree(spec)
    out = folder / f"output_{number:05d}"
    out.mkdir(parents=True)
    t = 2**s.ndim
    used = range(s.levelmin - 1, s.levelmax)
    for file in range(nfile):
        pick = [np.flatnonzero(tree.cpu[il] % nfile == file) for il in used]
        noct = [len(p) for p in pick]
        head = [s.levelmin, s.levelmax, *noct]
        with open(out / f"amr.{file + 1:05d}", "wb") as f:
            f.write(np.array([s.ndim, *head], "<i4").tobytes())
            for il, p in zip(used, pick, strict=True):
                octs, _, _, refined = tree.levels[il]
                flags = refined[p].astype("<i4")
                if bitmask:
                    flags = (flags << np.arange(t)).sum(1, keepdims=True)
                f.write(np.hstack([octs[p], flags]).astype("<i4").tobytes())
        with open(out / f"hydro.{file + 1:05d}", "wb") as f:
            f.write(np.array([s.ndim, len(s.fields), *head], "<i4").tobytes())
            for il, p in zip(used, pick, strict=True):
                x = tree.levels[il][2][p]
                data = [value(k, x.reshape(-1, s.ndim), il + 1).reshape(-1, t) for k in range(len(s.fields))]
                f.write(np.stack(data, 1).astype("<f4").tobytes())
        ids = np.arange(5, dtype="<i8") + 10 * file
        with open(out / f"star.{file + 1:05d}", "wb") as f:
            f.write(np.array([s.ndim, 5], "<i4").tobytes())
            for k in range(2 * s.ndim + 1):
                f.write((ids + 0.1 * k).astype("<f4").tobytes())
            f.write(np.full(5, 3, "<i4").tobytes() + ids.tobytes())
    (out / "star_header.txt").write_text(" Particle fields\npos vel mass level birth_id \n")
    info = dict(nfile=nfile, ncpu=s.ncpu, ndim=s.ndim, levelmin=s.levelmin, levelmax=s.levelmax)
    info |= dict(boxlen=s.boxlen, time=0.5, gamma=1.4, unit_l=1.0, unit_d=1.0, unit_t=1.0)
    (out / "info.txt").write_text("".join(f"{k:<12}= {v}\n" for k, v in info.items()))
    names = "".join(f"variable #{i + 1:2d}: {n}\n" for i, n in enumerate(s.fields))
    (out / "hydro_header.txt").write_text(f"nvar        ={len(s.fields):11d}\n{names}")
    return out, tree
