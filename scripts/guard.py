"""Shared safety guards, precision settings, and deterministic JSON helpers for PC-614."""

from __future__ import annotations

import json
import os
import sys
from pathlib import Path
from typing import Any


def enforce_no_optimize() -> None:
    """Refuse python -O / -OO / non-empty PYTHONOPTIMIZE with literal exit code 2."""
    pyopt = os.environ.get("PYTHONOPTIMIZE", "")
    if (not __debug__) or sys.flags.optimize > 0 or pyopt != "":
        sys.stderr.write(
            f"REFUSED: optimization flags forbidden (optimize={sys.flags.optimize}, "
            f"__debug__={__debug__}, PYTHONOPTIMIZE={pyopt!r}).\n"
        )
        raise SystemExit(2)


enforce_no_optimize()

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data"
DPS = 80

# Fundamental physical constants (CODATA 2022, exact SI / recommended values):
# alpha^{-1} = 137.035999177(21), m_e = 0.51099895069(16) MeV
ALPHA_INV_STR = "137.035999177"
M_E_GEV_STR = "0.00051099895069"
M_Z_GEV_STR = "91.1880"  # PDG 2024 world average
ALPHA_INV_MZ_STR = "127.930"  # PDG 2024 alpha_hat^{-1}(M_Z) MS-bar


def configure_flint_mpmath() -> tuple[Any, Any]:
    import flint
    import mpmath

    flint.ctx.dps = DPS
    mpmath.mp.dps = DPS
    return flint, mpmath


def arb_to_interval_dict(x: Any, digits: int = 30) -> dict[str, Any]:
    """Serialize a flint.arb ball with certified midpoint, radius, and decimal bounds."""
    import flint

    if not isinstance(x, flint.arb):
        x = flint.arb(x)
    lo = x.lower()
    hi = x.upper()
    return {
        "mid": f"{float(x.mid()):.17g}",
        "mid_str": x.str(digits, radius=False),
        "rad_str": x.rad().str(10, radius=False),
        "lower_str": lo.str(digits, radius=False),
        "upper_str": hi.str(digits, radius=False),
        "exact_ball": x.str(digits, radius=True),
    }


def write_json(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(payload, indent=2, sort_keys=True, ensure_ascii=True) + "\n"
    path.write_text(text, encoding="utf-8")


def require_true(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)
