import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
CIF = ROOT / "m2_2024" / "examples" / "cif_files"

import brillouinzone as bzp  # noqa: E402

CIF_FILES = ["CoPdO2.cif", "CoPdO2_Prim_Cell.cif", "Nd2CuO4.cif", "LaNdCuO4.cif", "Si.cif"]


@pytest.fixture(scope="session", params=CIF_FILES)
def crystal(request):
    return bzp.Crystal.from_cif(CIF / request.param)


@pytest.fixture(scope="session")
def pdcoo2():
    return bzp.Crystal.from_cif(CIF / "CoPdO2.cif")


@pytest.fixture(scope="session")
def pdcoo2_tb(pdcoo2):
    """The 2024 PdCoO2 parameters (m2_2024/secondary/conductivity_fractional_space/admr_fracspace_method.py), meV."""
    scale = -789.0
    old = {1: 1.0, 2: -0.044344122151911115, 3: -0.1325595408156171, 7: 0.0020714352142975996,
           4: 0.01, 5: 0.005}
    return bzp.TightBinding.from_shells(pdcoo2.lattice, {s: scale * t / 2 for s, t in old.items()},
                                        onsite=scale * -0.35, name="PdCoO2 2024")


@pytest.fixture(scope="session")
def rng():
    return np.random.default_rng(1234)
