"""3D pictures of the cells on the GPU, in a window or straight to files."""

from .look import Look, Path3D, View

__all__ = ["Look", "Path3D", "Scene", "View"]


def __getattr__(name):  # the rest works without a GPU library
    if name != "Scene":
        raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
    try:
        from .scene import Scene
    except ModuleNotFoundError as error:
        if error.name != "wgpu":
            raise
        raise ImportError('the viewer needs wgpu: pip install "ozymandias-ramses[viewer]"') from None
    return Scene
