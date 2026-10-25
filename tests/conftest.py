import sys
from pathlib import Path

import pytest
from scipy.io import readsav

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "src"))
DUMPS = REPO / "idl_oracle" / "dumps"
FIXTURES = REPO / "tests" / "fixtures"
NIGHTS = ["shepard", "mystic_2022aug21"]   # see idl_oracle/run_section.py NIGHTS


@pytest.fixture(scope="module", params=NIGHTS)
def night(request):
    """Every IDL comparison runs once per oracle night."""
    return request.param


def load_dump(section, night="shepard"):
    """Load idl_oracle/dumps/<night>/section_<X>.sav; skip if the oracle has not been run."""
    path = DUMPS / night / f"section_{section}.sav"
    if not path.exists():
        pytest.skip(f"run: python idl_oracle/run_section.py {section} --night {night}")
    return {k: (v.decode() if isinstance(v, bytes) else v) for k, v in readsav(path).items()}


def oracle_dir(section, night="shepard"):
    """Snapshot of the IDL output directory after `section` (idl_oracle/run_section.py)."""
    path = REPO / "run_outputs" / night / f"l1_{section}"
    if not path.is_dir():
        pytest.skip(f"run: python idl_oracle/run_section.py {section} --night {night}")
    return path


def strings(arr):
    return [s.decode() for s in arr]
