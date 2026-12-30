"""Picture and movie files from arrays of bytes."""

import struct
import subprocess
import tempfile
import zlib
from pathlib import Path

from ..movies.render import ffmpeg


def write_png(path, pixels):
    """RGB bytes (height, width, 3), first row at the top."""
    height, width, _ = pixels.shape

    def chunk(kind, data):
        return struct.pack(">I", len(data)) + kind + data + struct.pack(">I", zlib.crc32(kind + data))

    rows = b"".join(b"\0" + row.tobytes() for row in pixels)
    head = struct.pack(">IIBBBBB", width, height, 8, 2, 0, 0, 0)
    data = chunk(b"IHDR", head) + chunk(b"IDAT", zlib.compress(rows, 6)) + chunk(b"IEND", b"")
    Path(path).write_bytes(b"\x89PNG\r\n\x1a\n" + data)


def write_movie(path, frames, size, fps):
    """Send frames to ffmpeg as they are made."""
    tool = ffmpeg()
    if tool is None:
        raise RuntimeError("no ffmpeg to write the movie: install it, or 'pip install imageio-ffmpeg'")
    if path.suffix != ".mp4":
        raise ValueError(f"write a .mp4 file, not {path.name!r}")
    path.parent.mkdir(parents=True, exist_ok=True)
    part = path.with_name(path.stem + ".part.mp4")
    command = [tool, "-y", "-loglevel", "error", "-f", "rawvideo", "-pix_fmt", "rgb24"]
    command += ["-s", f"{size[0]}x{size[1]}", "-r", str(fps), "-i", "-", "-c:v", "libx264", "-crf", "17"]
    command += ["-pix_fmt", "yuv420p", "-movflags", "+faststart", str(part)]
    with tempfile.TemporaryFile() as errors:
        process = subprocess.Popen(command, stdin=subprocess.PIPE, stderr=errors)
        try:
            for frame in frames:
                process.stdin.write(frame.tobytes())
            process.stdin.close()
        except BrokenPipeError:
            pass
        except BaseException:
            process.kill()
            process.wait()
            part.unlink(missing_ok=True)
            raise
        if process.wait():
            errors.seek(0)
            part.unlink(missing_ok=True)
            raise RuntimeError(f"ffmpeg failed: {errors.read().decode(errors='replace').strip()[-600:]}")
    part.replace(path)
    return path
