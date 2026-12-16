"""
intent: Central explicit exclusion list for completely unmapped viral input taxa.
constraints: Excludes only the confirmed taxids below; re-check their mapping status before the next analysis and update this list there.
side-effects: none (pure module-level constant and pure DataFrame filters).
"""

from __future__ import annotations

import pandas as pd

# Completely unmapped in the 219-dataset viral held-out analysis (2026-12-16):
# 12082 (Poliovirus) and 3052310 (Lassa virus). Recheck at next analysis.
EXCLUDED_TAXIDS = frozenset({12082, 3052310})


def excluded_taxids_fingerprint() -> str:
    """
    intent: Return a stable string representation of the explicit exclusion list for cache keys and logs.
    constraints: Uses the current EXCLUDED_TAXIDS constant; sorted for deterministic output.
    side-effects: none (pure).
    """
    return ",".join(str(t) for t in sorted(EXCLUDED_TAXIDS))


def filter_input_taxids(df: pd.DataFrame, taxid_col: str = "taxid") -> pd.DataFrame:
    """
    intent: Drop rows belonging to explicitly excluded input taxa from an input/truth table.
    constraints: df must contain taxid_col (or is returned unchanged); excluded taxids are matched numerically; row order is preserved.
    side-effects: none (pure).
    """
    if df is None or df.empty or taxid_col not in df.columns:
        return df
    values = pd.to_numeric(df[taxid_col], errors="coerce")
    return df.loc[~values.isin(EXCLUDED_TAXIDS)].copy()


def filter_excluded_mstats(df: pd.DataFrame, taxid_col: str = "best_match_taxid") -> pd.DataFrame:
    """
    intent: Drop m-stats/leaf rows attributed to explicitly excluded input taxa.
    constraints: df must contain taxid_col (or is returned unchanged); filters on best_match_taxid, not assembly taxid; row order is preserved.
    side-effects: none (pure).
    """
    if df is None or df.empty or taxid_col not in df.columns:
        return df
    values = pd.to_numeric(df[taxid_col], errors="coerce")
    return df.loc[~values.isin(EXCLUDED_TAXIDS)].copy()


def filter_excluded_clade_results(df: pd.DataFrame, taxid_col: str = "best_taxid_match") -> pd.DataFrame:
    """
    intent: Drop predicted clade rows assigned to explicitly excluded input taxa.
    constraints: df must contain taxid_col (or is returned unchanged); filters on best_taxid_match; row order is preserved.
    side-effects: none (pure).
    """
    if df is None or df.empty or taxid_col not in df.columns:
        return df
    values = pd.to_numeric(df[taxid_col], errors="coerce")
    return df.loc[~values.isin(EXCLUDED_TAXIDS)].copy()
