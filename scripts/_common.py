"""Shared strict-verification utilities for PC-1616."""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path
from typing import Any

# Refuse Python optimization flags (-O, -OO, PYTHONOPTIMIZE) with literal exit code 2.
if (not __debug__) or os.environ.get("PYTHONOPTIMIZE", "").strip() not in ("", "0"):
    sys.stderr.write(
        "ERROR: optimized Python (-O / -OO / PYTHONOPTIMIZE) is forbidden; "
        "assertions must remain active.\n"
    )
    sys.exit(2)

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import flint  # noqa: E402
import mpmath  # noqa: E402
import sympy  # noqa: E402

# 80 decimal digits (~270 bits) certified Arb precision.
ARB_DPS = 80
flint.ctx.dps = ARB_DPS
mpmath.mp.dps = ARB_DPS + 10

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data"


def arb_str(x: flint.arb, digits: int = 30) -> str:
    """Return a clean decimal string of an Arb ball midpoint (no bracket/radius)."""
    return x.str(digits, radius=False, more=False)


def arb_ball_dict(x: flint.arb, digits: int = 24) -> dict[str, str]:
    """Return certified midpoint and radius upper bound for an Arb ball."""
    return {
        "mid": x.str(digits, radius=False, more=False),
        "rad_upper": f"{float(x.rad()):.3e}",
        "ball": x.str(digits, radius=True, more=True),
    }


def write_json(path: Path, obj: Any) -> None:
    """Write deterministic canonical JSON (sorted keys, trailing newline)."""
    path.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(obj, indent=2, sort_keys=True, ensure_ascii=True) + "\n"
    path.write_text(text, encoding="utf-8")


def require(cond: bool, msg: str) -> None:
    """Runtime invariant check that cannot be compiled away (redundant with -O refusal)."""
    if not cond:
        raise AssertionError(msg)


def versions_dict() -> dict[str, str]:
    return {
        "python": f"{sys.version_info.major}.{sys.version_info.minor}.{sys.version_info.micro}",
        "sympy": sympy.__version__,
        "flint": flint.__version__,
        "mpmath": mpmath.__version__,
        "arb_dps": str(ARB_DPS),
    }
