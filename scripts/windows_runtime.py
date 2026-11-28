"""Make this conda interpreter's native libraries discoverable on Windows."""
import os
from pathlib import Path
import sys

_dll_handles = []


def configure_conda_dlls():
    """Configure this process only, before importing NumPy/Scanpy/Matplotlib."""
    prefix = Path(sys.prefix)
    if os.name != "nt" or not (prefix / "conda-meta").is_dir() or _dll_handles:
        return
    folders = [prefix, prefix / "Library" / "mingw-w64" / "bin",
               prefix / "Library" / "usr" / "bin", prefix / "Library" / "bin",
               prefix / "Scripts", prefix / "bin"]
    folders = [str(p) for p in folders if p.is_dir()]
    os.environ["PATH"] = os.pathsep.join(folders + [os.environ.get("PATH", "")])
    if hasattr(os, "add_dll_directory"):
        # Keep handles alive: closing them removes the native-library search paths.
        _dll_handles.extend(os.add_dll_directory(p) for p in folders)
