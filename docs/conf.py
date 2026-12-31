"""Settings of the documentation. Build it with: sphinx-build -W docs docs/_build/html"""

import inspect
import os
import sys
import tempfile
from importlib.metadata import version as installed
from pathlib import Path

project = "Ozymandias"
author = "Curro Rodriguez"
copyright = author  # noqa: A001
release = installed("ozymandias-ramses")
version = ".".join(release.split(".")[:2])

extensions = [
    "myst_nb",
    "sphinx.ext.autodoc",
    "sphinx.ext.autosummary",
    "sphinx.ext.intersphinx",
    "sphinx.ext.githubpages",
    "sphinx.ext.linkcode",
    "sphinx_copybutton",
    "sphinx_design",
]
exclude_patterns = ["_build"]
html_theme = "pydata_sphinx_theme"
html_title = f"Ozymandias {version}"
html_baseurl = "https://currodri.github.io/ozymandias/"
html_static_path = ["_static", "images"]
html_css_files = ["custom.css"]
html_favicon = "_static/mark-light.svg"
html_copy_source = False
html_show_sourcelink = False
html_context = {
    "github_user": "currodri",
    "github_repo": "ozymandias",
    "github_version": "master",
    "doc_path": "docs",
    "default_mode": "auto",
}
html_theme_options = {
    "logo": {
        "text": "Ozymandias",
        "alt_text": "Ozymandias, first page",
        "image_light": "_static/mark-light.svg",
        "image_dark": "_static/mark-dark.svg",
    },
    "github_url": "https://github.com/currodri/ozymandias",
    "navbar_align": "left",
    "header_links_before_dropdown": 7,
    "navbar_persistent": ["search-button"],
    "secondary_sidebar_items": ["page-toc", "edit-this-page"],
    "use_edit_page_button": True,
    "show_toc_level": 2,
    "show_prev_next": True,
    "pygments_light_style": "github-light",
    "pygments_dark_style": "github-dark",
    "footer_start": ["copyright"],
    "footer_center": [],
    "footer_end": ["theme-version"],
}
html_sidebars = {"index": [], "install": [], "gallery": [], "migration": []}
myst_enable_extensions = ["colon_fence", "attrs_inline"]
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


def linkcode_resolve(domain, info):
    """Link from the API to the lines on GitHub, or no link if they cannot be found."""
    try:
        thing = sys.modules[info["module"]]
        for part in info["fullname"].split("."):
            thing = getattr(thing, part)
        thing = inspect.unwrap(thing.fget if isinstance(thing, property) else thing)
        path = Path(inspect.getsourcefile(thing)).resolve().relative_to(Path(__file__).resolve().parents[1])
        line = inspect.getsourcelines(thing)[1]
    except (KeyError, AttributeError, TypeError, ValueError, OSError):
        return None
    commit = os.environ.get("GITHUB_SHA", "master")
    return f"https://github.com/currodri/ozymandias/blob/{commit}/{path.as_posix()}#L{line}"
