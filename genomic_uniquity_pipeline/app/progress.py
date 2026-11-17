"""Parse the pipeline's JSON progress lines. No Qt imports."""
from __future__ import annotations

import json


def parse_progress_line(line: str) -> dict | None:
    """Return a progress event, or None when the line is ordinary log text."""
    text = line.strip()
    if not text.startswith("{"):
        return None
    try:
        event = json.loads(text)
    except json.JSONDecodeError:
        return None
    if not isinstance(event, dict):
        return None
    if "step_frac" not in event or "stage_index" not in event or "stage_total" not in event:
        return None
    return event
