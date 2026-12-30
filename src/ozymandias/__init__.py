"""Fast, modular analysis of RAMSES simulations."""

from .dataset import Dataset, load
from .rays.cameras import Healpix, Lines, Parallel, Perspective

__version__ = "2.0.0.dev0"
__all__ = ["Dataset", "Healpix", "Lines", "Parallel", "Perspective", "load", "__version__"]
