"""JSON conversion for structured analyses and their provenance."""

from dataclasses import fields, is_dataclass
import json
import math

import numpy as np


def _json_value(value):
    if isinstance(value, np.ndarray):
        return _json_value(value.tolist())
    if isinstance(value, (float, np.floating)):
        return float(value) if math.isfinite(value) else None
    if isinstance(value, (np.integer, np.bool_)):
        return value.item()
    if is_dataclass(value):
        return {f.name: _json_value(getattr(value, f.name)) for f in fields(value)}
    if isinstance(value, dict):
        return {str(key): _json_value(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_json_value(item) for item in value]
    return value


def analysis_json(result):
    """Export one result in memory. Undefined/nonfinite diagnostics become null."""
    return json.dumps(_json_value(result), indent=2, ensure_ascii=False, allow_nan=False)
