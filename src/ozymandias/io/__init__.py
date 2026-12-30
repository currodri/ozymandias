"""Snapshot formats. Importing this package registers the built-in ones."""

from .miniramses import reader as _mini  # noqa: F401
from .ramses import reader as _ramses  # noqa: F401
