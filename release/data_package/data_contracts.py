"""Pure identity and field transformations used by website CSV preparation."""
from bisect import bisect_right
import hashlib
import json
import math
import re

import pandas as pd

AGE_STARTS = [0, 10, 20, 30, 40, 50, 60, 66, 70, 76, 80]


def age_group(age):
    number = float(age)
    if not math.isfinite(number) or number < 0:
        raise ValueError("Age must be a finite nonnegative number")
    return str(bisect_right(AGE_STARTS, number))


def display_cell_type(lineage, subtype):
    return lineage if subtype in ("", "NA") else subtype


def candidate_key(unit, gene):
    identity = json.dumps([unit, gene], ensure_ascii=False, separators=(",", ":"))
    return "nc_" + hashlib.sha256(identity.encode("utf-8")).hexdigest()[:20]


def plot_tag(unit, gene):
    return re.sub(r"[^A-Za-z0-9]+", "_", unit) + "_" + re.sub(r"[^A-Za-z0-9.-]+", "_", gene)


def join_unique_cells(cells, values):
    for frame in (cells, values):
        if frame.cell_id.isna().any() or frame.cell_id.eq("").any() or frame.cell_id.duplicated().any():
            raise ValueError("Cell IDs must be nonempty and unique")
    result = cells.merge(values, on="cell_id", how="left", sort=False, validate="one_to_one", indicator=True)
    if not result["_merge"].eq("both").all():
        raise ValueError("Some retained cells have no matching source row")
    return result.drop(columns="_merge")
