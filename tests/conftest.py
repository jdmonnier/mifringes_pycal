import sys
from pathlib import Path

import pytest
from scipy.io import readsav

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "src"))
DUMPS = REPO / "idl_oracle" / "dumps"
FIXTURES = REPO / "tests" / "fixtures"


def load_dump(section):
    """Load idl_oracle/dumps/section_<X>.sav; skip if the oracle has not been run."""
    path = DUMPS / f"section_{section}.sav"
    if not path.exists():
        pytest.skip(f"run: python idl_oracle/run_section.py {section}")
    return {k: (v.decode() if isinstance(v, bytes) else v) for k, v in readsav(path).items()}


def oracle_dir(section):
    """Snapshot of the IDL output directory after `section` (idl_oracle/run_section.py)."""
    path = REPO / "run_outputs" / "shepard" / f"l1_{section}"
    if not path.is_dir():
        pytest.skip(f"run: python idl_oracle/run_section.py {section}")
    return path


def strings(arr):
    return [s.decode() for s in arr]
