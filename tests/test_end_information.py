"""Check the end-pair information bounds by enumerating all visible outcomes."""

import itertools
import math

import numpy as np
import pandas as pd
import pytest

from end_information import _loss_bounds, end_risk, insert_law, main


def _enumerate(n, length, gap, sizes, law):
    # Average over all shuffles of the labels. The oracle sees (insert
    # length, marker) for each read. Positions conditional on those carry
    # no further information on which transcript generated a common start.
    mark = gap / (length + gap - sizes + 1)
    short = np.r_[law, np.zeros_like(law)]
    long = np.r_[law * (1 - mark), law * mark]
    joint = np.zeros((n + 1, len(short) ** n))
    for labels in itertools.product([short, long], repeat=n):
        k = sum(a is long for a in labels)
        prob = np.array([1.0])
        for a in labels:
            prob = np.kron(prob, a)
        joint[k] += prob / (math.comb(n, k) * (n + 1))
    marker = np.zeros((n + 1, n + 1))
    for i, outcome in enumerate(itertools.product(range(len(short)), repeat=n)):
        marker[:, sum(z >= len(sizes) for z in outcome)] += joint[:, i]
    counts = np.arange(n + 1)
    costs = 2 * abs(counts[:, None] - counts)
    return tuple(np.min(costs @ experiment, axis=0).sum() for experiment in (joint, marker))


@pytest.mark.parametrize("gap", [0, 1, 5, 40])
def test_bounds_contain_exact_oracle_error(gap):
    sizes, law = np.array([1, 7, 12]), np.array([0.25, 0.5, 0.25])
    exact, limited = _enumerate(4, 12, gap, sizes, law)
    common = (13 - sizes) / (13 + gap - sizes)
    remain = law @ common
    h = math.fsum(law * np.sqrt(common / remain))
    lower, upper = _loss_bounds(np.arange(5), 1 - remain, 1 - h)
    assert lower <= exact + 1e-13
    assert exact <= upper + 1e-13
    assert upper == pytest.approx(limited, abs=1e-13)


@pytest.mark.parametrize("gap", [0, 1, 10, 100])
def test_constant_inserts_have_exact_mark_only_risk(gap):
    n = 30
    value = end_risk(599, gap, n, insert_law(275, 32, 200, 200))
    p = gap / (gap + 400)
    assert value.mark_probability == p
    assert value.pure_long_no_marks == pytest.approx((1 - p) ** n)
    law = np.array(
        [
            [math.comb(k, m) * p**m * (1 - p) ** (k - m) if k >= m else 0 for m in range(n + 1)]
            for k in (0, 3, 15, 27, 30)
        ]
    )
    actions = np.arange(n + 1)
    risks = (2 / 5) * abs(actions[:, None] - np.array([0, 3, 15, 27, 30])) @ law
    assert value.oracle_lower_l1 == pytest.approx(risks.min(axis=0).sum(), abs=1e-12)
    assert value.marks_only_l1 == pytest.approx(value.oracle_lower_l1, abs=1e-12)


def test_clipped_normal_includes_tail_bins():
    lengths, law = insert_law(240, 32, 200, 380)
    np.testing.assert_array_equal(lengths, np.arange(200, 381))
    assert math.fsum(law) == pytest.approx(1.0, abs=2e-15)
    assert law[0] == pytest.approx(0.5 * math.erfc((240 - 200.5) / (32 * math.sqrt(2))))
    assert law[-1] == pytest.approx(0.5 * math.erfc((379.5 - 240) / (32 * math.sqrt(2))))


@pytest.mark.parametrize("n", [0, -10, 33])
def test_reject_noninteger_doses(n):
    with pytest.raises(ValueError, match="depth"):
        end_risk(599, 2, n, insert_law(240, 32, 200, 380))


def test_reject_truncation_and_bad_masses():
    with pytest.raises(ValueError, match="fit"):
        end_risk(379, 2, 300, insert_law(240, 32, 200, 380))
    with pytest.raises(ValueError, match="probability"):
        end_risk(400, 2, 300, (np.array([240]), np.array([0.9])))
    with pytest.raises(ValueError, match="positive"):
        insert_law(240, 0, 200, 380)


def test_panel_reads_only_design_fields(tmp_path, capsys):
    import io

    panel = tmp_path / "pairs.tsv"
    panel.write_text("group\tlength\tgap\tdepth\ttruth\n001\t1600\t1\t3000\tNA\n")
    args = [
        str(panel),
        "--insert-mean",
        "240",
        "--insert-sd",
        "32",
        "--min-insert",
        "200",
        "--max-insert",
        "380",
    ]
    main(args)
    out = pd.read_table(io.StringIO(capsys.readouterr().out), dtype={"group": str})
    assert list(out.group) == ["001"] and "truth" not in out
    assert 0.0 < out.oracle_lower_l1[0] < out.marks_only_l1[0] < 6000
    panel.write_text(panel.read_text() + "001\t700\t3\t300\tNA\n")
    with pytest.raises(SystemExit):
        main(args)
    assert not capsys.readouterr().out


@pytest.mark.parametrize(
    ("field", "value"),
    [
        ("length", 3_000_000_000),
        ("depth", 10.5),
        ("gap", -1),
        ("depth", True),
        ("length", 0),
    ],
)
def test_invalid_counts(field, value):
    data = {"length": 800, "depth": 10, "gap": 1}
    data[field] = value
    with pytest.raises(ValueError, match=field):
        end_risk(**data, inserts=insert_law(240, 32, 200, 380))


def test_limits_checked_before_allocating_law():
    for low, high in ((1, 1_000_001), (2, 1), (1.1, 5), (1, 2**32)):
        with pytest.raises(ValueError):
            insert_law(10, 1, low, high)


def test_long_panels_use_bounded_marker_slices():
    # Two active marker slices. Independently form the whole joint law
    # with the log-factorial formula and minimize over all five actions.
    from scipy.special import gammaln

    n = 100_000
    k = np.array([0, 1, 5, 9, 10]) * (n // 10)
    m = np.arange(n + 1)
    sizes = np.array([12], dtype=np.uint8)
    risk = end_risk(12, 4, n, (sizes, np.ones(1)))
    assert risk.mark_probability == 0.8 and risk.pure_long_no_marks == 0.0
    loglaw = gammaln(k[:, None] + 1) - gammaln(m + 1) - gammaln(k[:, None] - m + 1)
    loglaw += m * math.log(0.8) + (k[:, None] - m) * math.log(0.2)
    exact = (2 * abs(k[:, None] - k)) @ np.exp(loglaw) / 5
    assert risk.oracle_lower_l1 == risk.marks_only_l1
    assert risk.marks_only_l1 == pytest.approx(exact.min(axis=0).sum(), rel=2e-9)


def test_signed_storage_and_near_certain_mark():
    # Force the number of legal starts past the size of the input dtype.
    sizes = np.array([1, 255], dtype=np.uint8)
    gap = 2**31 - 1
    risk = end_risk(515, gap, 10, (sizes, np.array([0.1, 0.9])))
    q = 0.1 * 515 / (515 + gap) + 0.9 * 261 / (261 + gap)
    assert risk.pure_long_no_marks == pytest.approx(q**10, abs=0, rel=3e-13)
    assert risk.mark_probability == pytest.approx(1 - q, abs=2e-15)
    assert 0.0 < risk.oracle_lower_l1 <= risk.marks_only_l1


def test_panel_rejects_bad_row_before_writing_any_output(tmp_path, capsys):
    panel = tmp_path / "pairs.tsv"
    args = [
        str(panel),
        "--insert-mean",
        "240",
        "--insert-sd",
        "32",
        "--min-insert",
        "200",
        "--max-insert",
        "380",
    ]
    for row in ("B\t380\t1\t39", "B\t380\t1.4\t30", " \t500\t0\t20", "C\t300\t2\t30"):
        panel.write_text("group\tlength\tgap\tdepth\nA\t500\t2\t10\n" + row + "\n")
        with pytest.raises(SystemExit):
            main(args)
        result = capsys.readouterr()
        assert not result.out and "error" in result.err and "Traceback" not in result.err
