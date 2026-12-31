"""Fast, modular analysis of RAMSES simulations."""

from . import export
from .catalog import Store, open_catalog
from .dataset import Dataset, load
from .finders import find_halos, link_halos
from .picture import Panel, picture
from .plots import colorbar, label_lines, use_style
from .rays.cameras import Healpix, Lines, Parallel, Perspective

__version__ = "3.0.0"
__all__ = [
    "Dataset",
    "Healpix",
    "Lines",
    "Panel",
    "Parallel",
    "Perspective",
    "Store",
    "colorbar",
    "export",
    "find_halos",
    "label_lines",
    "link_halos",
    "load",
    "open_catalog",
    "picture",
    "use_style",
    "__version__",
]
