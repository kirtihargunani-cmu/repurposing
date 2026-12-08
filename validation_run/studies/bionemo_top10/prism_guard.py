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
    for tok in BLOCKED:
        if tok in low:
            raise PrismExclusionError(
                f"PRISM/response-predictor exclusion: refused to open {p!r} (matched {tok!r})"
            )


def _guarded_open(file, *a, **k):
    _check(file)
    return _real_open(file, *a, **k)


def install() -> None:
    """Patch open() and the pandas/gzip readers. Idempotent."""
    if getattr(builtins.open, "_prism_guarded", False):
        return
    _guarded_open._prism_guarded = True
    builtins.open = _guarded_open

    _real_gzip_open = gzip.open

    def _g(filename, *a, **k):
        _check(filename)
        return _real_gzip_open(filename, *a, **k)

    gzip.open = _g

    try:
        import pandas as pd
    except ImportError:
        return
    for name in ("read_csv", "read_table", "read_parquet", "read_pickle", "read_feather"):
        fn = getattr(pd, name, None)
        if fn is None or getattr(fn, "_prism_guarded", False):
            continue

        def wrap(_fn):
            def inner(filepath_or_buffer, *a, **k):
                if not isinstance(filepath_or_buffer, (io.IOBase,)):
                    _check(filepath_or_buffer)
                return _fn(filepath_or_buffer, *a, **k)

            inner._prism_guarded = True
            return inner

        setattr(pd, name, wrap(fn))


def selftest() -> None:
    """Assert the guard actually fires. Run before any data stage."""
    import pandas as pd

    for probe in ("data/processed/sensitivity/prism_pri.tsv.gz", "/x/DrugCell/out.tsv"):
        try:
            pd.read_csv(probe)
        except PrismExclusionError:
            continue
        except Exception as exc:  # pragma: no cover
            raise AssertionError(f"guard did not fire for {probe}: got {type(exc).__name__}") from exc
        raise AssertionError(f"guard did not fire for {probe}")
