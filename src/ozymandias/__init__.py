"""Fast, modular analysis of RAMSES simulations."""

from .catalog import Store, open_catalog
from .dataset import Dataset, load
from .rays.cameras import Healpix, Lines, Parallel, Perspective

__version__ = "2.0.0.dev0"
__all__ = [
    "Dataset",
    "Healpix",
    "Lines",
    "Parallel",
    "Perspective",
    "Store",
    "load",
    "open_catalog",
    "__version__",
]
