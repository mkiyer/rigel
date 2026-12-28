"""The suite-wide pytest fixtures, the two custom options, and the import path to `scripts/`.

One fixture built on the minimal GTF in `_index_builder`: a session-scoped `TranscriptIndex`
(`mini_index`), which lets a structural test run with no real genomic data.
`--update-golden` is registered here because a pytest option has to be declared in a conftest, and
`tests/test_golden_output.py` reads it. So is `--seed-shift N`, which gives every simulated draw of the suite
another one: a test that states a property passes at any shift, one that states its own draw does not.

`scripts/` is not a package: a script runs with its own directory first on the path and imports its siblings by
name. Both trees a test imports from go first on the suite's path here, once, so a test imports a script module by
name the same way (`import quant_accuracy`). The calibration tests' helpers are on it too, so that a test outside their
directory that uses them runs by itself.
"""

import sys
from pathlib import Path

import numpy as np
import pytest

from _index_builder import MINI_GTF, build_test_index

for _tree in ("scripts/design", "scripts/sim", "tests/calibration"):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / _tree))

# ---------------------------------------------------------------------------
# Global pytest options
# ---------------------------------------------------------------------------


def pytest_addoption(parser):
    parser.addoption(
        "--update-golden",
        action="store_true",
        default=False,
        help="Regenerate golden output files instead of comparing.",
    )
    parser.addoption(
        "--seed-shift",
        type=int,
        default=0,
        help="Draw every seeded numpy generator anew: seed s becomes [s, N]. The tests that compare with the stored "
        "output of one draw fail under it.",
    )


def pytest_configure(config):
    shift, default_rng = config.getoption("--seed-shift"), np.random.default_rng
    if shift:
        np.random.default_rng = lambda seed=None: default_rng(
            [int(seed), shift] if isinstance(seed, (int, np.integer)) else seed
        )


# ---------------------------------------------------------------------------
# Fixtures over the minimal GTF (GENCODE-style, 1-based inclusive coordinates)
# ---------------------------------------------------------------------------
@pytest.fixture(scope="session")
def mini_index(tmp_path_factory):
    """Standard MINI_GTF TranscriptIndex: t0(3-exon), t1(2-exon), t2(neg strand).

    GTF layout (0-based half-open after parse):
      g1 (+): t0 exons (99,200),(299,400),(499,600)
              t1 exons (99,200),(499,600)
      g2 (-): t2 exons (999,1100),(1199,1300)

    Transcript indices: t0=0, t1=1, t2=2
    Gene indices:       g1=0, g2=1
    """
    return build_test_index(tmp_path_factory, MINI_GTF, name="mini_idx")
