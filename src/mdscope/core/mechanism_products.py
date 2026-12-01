"""Read canonical mechanism products with explicit public legacy-path fallback."""
from pathlib import Path
import pandas as pd

from ..contracts.outputs import MECHANISM_ANALYSES, MECHANISM_FILE_OWNER


def mechanism_product(repout, filename):
    owner = MECHANISM_FILE_OWNER.get(filename)
    path = Path(repout) / "extensions" / (owner or "mechanisms") / filename
    return path if path.is_file() else Path(repout) / "extensions/sdc4_mechanisms" / filename


def read_mechanism_timeseries(repout, names=None):
    tables = []
    for name in MECHANISM_ANALYSES if names is None else names:
        path = Path(repout) / "extensions" / name / "timeseries.parquet"
        if path.is_file():
            tables.append(pd.read_parquet(path))
    if not tables:
        return pd.read_parquet(Path(repout) / "extensions/sdc4_mechanisms/timeseries.parquet")
    result = tables[0]
    for table in tables[1:]:
        if not result.time_ps.equals(table.time_ps):
            raise ValueError("Independent mechanism products have different sampled time grids")
        result = result.merge(table, on="time_ps", validate="one_to_one")
    return result
