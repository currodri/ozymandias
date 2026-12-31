"""The writer of small outputs lives in the package, where ``ozy sample`` uses it too."""

from ozymandias.samples.writer import Spec, Tree, quad, value, write_mini, write_ramses

__all__ = ["Spec", "Tree", "quad", "value", "write_mini", "write_ramses"]
