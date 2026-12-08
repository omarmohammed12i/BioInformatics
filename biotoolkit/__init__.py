"""Repository-local shim for running the src-layout package without installation."""
from pathlib import Path
__path__.append(str(Path(__file__).resolve().parent.parent/"src"/"biotoolkit"))
__version__="0.1.0"
