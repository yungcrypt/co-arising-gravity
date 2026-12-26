"""Locked physical constants and v6.0 master parameters."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

WORKSPACE_ROOT = Path(__file__).resolve().parents[2]
MASTER_PARAMS_PATH = WORKSPACE_ROOT / "data" / "master_parameters.json"

ALPHA_INV = 137.035999
Z_DIRAC_HORIZON = 172.0
A0_M_S2 = 1.20e-10
PHI0_OVER_C2 = 2.58e-5
P_WATER = 1.777
Z1_UNIVERSAL = 189.1
X1_UNIVERSAL = 1.380
X_CRIT_LAW4B = 0.690
X_SO_LAW4B = 0.754


def load_master_parameters(path: Path = MASTER_PARAMS_PATH) -> dict[str, Any]:
    """Load the locked v6.0 master parameter registry from JSON."""
    with path.open("r", encoding="utf-8") as f:
        return json.load(f)
