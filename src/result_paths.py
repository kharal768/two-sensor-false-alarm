"""Resolve the output directory for the paper calculations from the launcher or repository."""

import os
from pathlib import Path


def results_directory():
    """Return the configured path, creating it before writing any results."""
    configured = os.environ.get('SENSOR_RESULTS_DIR')
    if configured:
        directory = Path(configured).expanduser().resolve()
    else:
        directory = Path(__file__).resolve().parents[1] / 'results'
    directory.mkdir(parents=True, exist_ok=True)
    return directory
