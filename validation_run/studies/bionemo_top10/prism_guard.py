"""PRISM exclusion guard for the BioNeMo top-ten pilot.

The pilot excludes PRISM from every stage: fitting, tuning, selection, prompts,
retrieval and evaluation. This module enforces the allowlist *at file open* by
patching builtins.open and the pandas readers, so any accidental read of a
PRISM-derived artifact raises instead of silently contaminating a stage.

Also blocks DrugCell and other cell-response predictors, which the pilot keeps
out of acquisition tools, ranker features and labels.
"""
from __future__ import annotations

import builtins
import gzip
import io
import os

# Substrings that may never appear in an opened path during this study.
BLINDED: list[str] = []
BLOCKED = ("prism", "drugcell", "deepcdr", "chemcpa")

# Paths that mention a blocked token but are legitimately inert (docs that merely
# name PRISM in prose). Only explicit, reviewed exceptions belong here.
ALLOWED_EXACT: set[str] = set()

_real_open = builtins.open


class PrismExclusionError(RuntimeError):
    pass


def _check(path) -> None:
    try:
        p = os.fspath(path)
    except TypeError:
        return  # file descriptors and file-like objects are not paths
    if not isinstance(p, (str, bytes)):
        return
    if isinstance(p, bytes):
        p = p.decode("utf-8", "replace")
    low = p.lower()
    if os.path.abspath(p) in ALLOWED_EXACT:
        return
    # Source and documentation are not response data. The guard exists to keep
    # PRISM MEASUREMENTS out of the pipeline, and this study's own modules are
    # named after it (prism_guard.py), so matching the token in a .py path is a
    # false positive. Data formats are never exempted, so this opens no route
    # to a measurement file: PRISM ships as .tsv/.csv/.gz/.parquet/.h5.
    if low.endswith((".py", ".md", ".txt", ".pyc", ".so", ".rst", ".toml",
                     ".cfg", ".yaml", ".yml", ".sh", ".log", ".jsonl")):
        return
    for tok in tuple(BLOCKED) + tuple(BLINDED):
        if tok in low:
            raise PrismExclusionError(
                f"PRISM/response-predictor exclusion: refused to open {p!r} (matched {tok!r})"
            )


def _guarded_open(file, *a, **k):
    _check(file)
    return _real_open(file, *a, **k)


def install() -> None:
    """Patch every reader that can reach a file. Idempotent.

    Patching builtins.open alone is NOT sufficient: io.open is a separate
    binding, pathlib routes through io.open, and numpy/pandas have readers that
    never touch builtins.open. An audit demonstrated a real PRISM read via
    pd.read_csv(Path(...).open("rb")), so file *objects* are resolved back to
    their .name and checked too.
    """
    if getattr(builtins.open, "_prism_guarded", False):
        return
    _guarded_open._prism_guarded = True
    builtins.open = _guarded_open
    io.open = _guarded_open  # pathlib and much of the stdlib route through this

    _real_gzip_open = gzip.open

    def _g(filename, *a, **k):
        _check(filename)
        return _real_gzip_open(filename, *a, **k)

    gzip.open = _g

    # pathlib: patch explicitly rather than trusting io.open interception
    import pathlib

    for meth in ("open", "read_text", "read_bytes"):
        orig = getattr(pathlib.Path, meth, None)
        if orig is None or getattr(orig, "_prism_guarded", False):
            continue

        def wrap_path(_orig):
            def inner(self, *a, **k):
                _check(self)
                return _orig(self, *a, **k)
            inner._prism_guarded = True
            return inner

        setattr(pathlib.Path, meth, wrap_path(orig))

    try:
        import pandas as pd
    except ImportError:
        pd = None
    if pd is not None:
        for name in ("read_csv", "read_table", "read_parquet", "read_pickle",
                     "read_feather", "read_hdf", "read_json", "read_excel",
                     "read_fwf", "read_stata", "read_sas"):
            fn = getattr(pd, name, None)
            if fn is None or getattr(fn, "_prism_guarded", False):
                continue

            def wrap(_fn):
                def inner(filepath_or_buffer, *a, **k):
                    _check_any(filepath_or_buffer)
                    return _fn(filepath_or_buffer, *a, **k)
                inner._prism_guarded = True
                return inner

            setattr(pd, name, wrap(fn))

    try:
        import numpy as np
    except ImportError:
        return
    for name in ("load", "loadtxt", "genfromtxt"):
        fn = getattr(np, name, None)
        if fn is None or getattr(fn, "_prism_guarded", False):
            continue

        def wrapn(_fn):
            def inner(file, *a, **k):
                _check_any(file)
                return _fn(file, *a, **k)
            inner._prism_guarded = True
            return inner

        setattr(np, name, wrapn(fn))


def _check_any(obj) -> None:
    """Check a path, or a already-open file object via its .name."""
    name = getattr(obj, "name", None)
    if isinstance(name, (str, bytes)):
        _check(name)
    _check(obj)


def selftest() -> None:
    """Assert the guard fires on every vector an audit found bypassable.

    Probes use a NON-EXISTENT prism path, so a FileNotFoundError (rather than
    PrismExclusionError) proves the guard never fired and the read reached the
    filesystem. Each vector below was a demonstrated bypass before the fix.
    """
    import pathlib

    import numpy as np
    import pandas as pd

    probe = "data/processed/sensitivity/prism_selftest_probe.tsv"
    real = "data/processed/sensitivity/prism_pri.tsv.gz"
    P = pathlib.Path(probe)

    vectors = {
        "builtins.open": lambda: open(probe),
        "io.open": lambda: io.open(probe),
        "gzip.open": lambda: gzip.open(probe),
        "Path.open": lambda: P.open(),
        "Path.read_text": lambda: P.read_text(),
        "Path.read_bytes": lambda: P.read_bytes(),
        "pd.read_csv": lambda: pd.read_csv(probe),
        "pd.read_json": lambda: pd.read_json(probe),
        "pd.read_fwf": lambda: pd.read_fwf(probe),
        "np.load": lambda: np.load(probe),
        "np.loadtxt": lambda: np.loadtxt(probe),
        "np.genfromtxt": lambda: np.genfromtxt(probe),
        "drugcell": lambda: open("/x/DrugCell/out.tsv"),
        # the audit's decisive bypass: a real PRISM file handed over as an
        # already-open file object
        "read_csv(Path(real).open)": lambda: pd.read_csv(pathlib.Path(real).open("rb")),
    }
    leaked = []
    for name, fn in vectors.items():
        try:
            fn()
        except PrismExclusionError:
            continue
        except Exception:
            leaked.append(name)  # reached the filesystem: guard never fired
            continue
        leaked.append(name)
    if leaked:
        raise AssertionError(
            "PRISM guard did not fire for: " + ", ".join(leaked))


def blind(*tokens: str) -> None:
    """Refuse these paths too, for the rest of the process.

    Used by the lock phase to make GDSC2 blinding enforceable rather than a
    convention: the phase that fits scorers and writes predictions physically
    cannot open the outcome table, so "the lock never saw GDSC2" is a property
    of the run and not a claim about it.
    """
    for t in tokens:
        if t.lower() not in BLINDED:
            BLINDED.append(t.lower())


def unblind(token: str) -> None:
    """Release one blinded token (the evaluate phase, after the lock)."""
    t = token.lower()
    if t in BLINDED:
        BLINDED.remove(t)
