"""pytest collects every module's _selftest (pyproject.toml). Modules needing slmsuite are skipped where it isn't installed."""
import importlib.util

collect_ignore = [] if importlib.util.find_spec("slmsuite") else [
    "hardware/meadowlark_slmsuite.py", "hardware/slm_masks.py"]
