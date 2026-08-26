"""Root conftest — add src to the Python path."""
import sys
from pathlib import Path

# Allow tests to import apmat_cd4 without installing the package
sys.path.insert(0, str(Path(__file__).parent.parent / "src"))
