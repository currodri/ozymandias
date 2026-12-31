"""Settings of the documentation. Build it with: sphinx-build -W docs docs/_build/html"""

import os
import tempfile
from importlib.metadata import version as installed

project = "Ozymandias"
author = "Curro Rodriguez"
copyright = author  # noqa: A001
release = version = installed("ozymandias-ramses")

extensions = [
    "myst_nb",
    "sphinx.ext.autodoc",
    "sphinx.ext.autosummary",
    "sphinx.ext.intersphinx",
    "sphinx_copybutton",
]
exclude_patterns = ["_build"]
html_theme = "furo"
html_title = "Ozymandias"
myst_enable_extensions = ["colon_fence"]
myst_heading_anchors = 3

# The tutorials run during the build, on sample outputs in a temporary folder, and stop it if they fail.
nb_execution_mode = "force"
nb_execution_raise_on_error = True
nb_execution_timeout = 300
os.environ["OZY_SAMPLES"] = tempfile.mkdtemp(prefix="ozymandias-samples-")

autodoc_member_order = "bysource"
autodoc_typehints = "none"
autosummary_generate = False
intersphinx_mapping = {
    "python": ("https://docs.python.org/3", None),
    "numpy": ("https://numpy.org/doc/stable", None),
    "unyt": ("https://unyt.readthedocs.io/en/stable", None),
}
