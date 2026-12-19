"""
The sim-table guide (docs/simulation_guide.md) and reference (docs/sim_table_reference.md)
are where newcomers start, so their code must keep working: run every ```python block of each
doc in order, as one script, with warnings as errors.
"""

import re
import warnings

from onn.paths import REPO

DOCS = [REPO / "docs" / "simulation_guide.md", REPO / "docs" / "sim_table_reference.md"]


def _run_doc(GUIDE):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    blocks = re.findall(r"```python\n(.*?)```", GUIDE.read_text(encoding="utf8"), re.S)
    assert len(blocks) >= 4, "the guide's code blocks were not found"
    ns = {}
    with warnings.catch_warnings():
        warnings.simplefilter("error", UserWarning)   # a sampling warning in the guide is a bug
        for i, block in enumerate(blocks):
            try:
                exec(compile(block, f"{GUIDE.name} block {i}", "exec"), ns)
            except Exception as e:
                raise AssertionError(f"guide code block {i} fails:\n{block}") from e
    plt.close("all")


def test_guide_code_runs():
    for doc in DOCS:
        _run_doc(doc)


if __name__ == "__main__":
    test_guide_code_runs()
    print("guide OK")
