import math

import pytest

import audiolatency

def _raises(fn, exc=ValueError):
    try:
        fn()
    except exc:
        return True
    return False


def _norm(v):
    return math.sqrt(sum(c * c for c in v))

A = [0.0] * 4 + [1.0, 0.5, 0.2] + [0.0] * 4
B = [0.0] * 6 + [1.0, 0.5, 0.2] + [0.0] * 2

def _l():
    return audiolatency.AudioLatency()

CASES = [
    ("estimate", lambda: _l().estimate(A, B, 8) == 2),
    ("negative", lambda: _l().estimate(B, A, 8) == -2),
    ("same", lambda: _l().estimate(A, A, 8) == 0),
    ("align", lambda: len(_l().align(A, B, 2)) == 2),
    ("bad_lag", lambda: _raises(lambda: _l().estimate(A, B, 0))),
    ("bad_len", lambda: _raises(lambda: _l().estimate([0.1], B, 8))),
    ("psr", lambda: isinstance(_l().peak_sidelobe_ratio(A, B, 8), float)),
    ("type", lambda: isinstance(_l().estimate(A, B, 8), int)),
    ("det", lambda: _l().estimate(A, B, 8) == _l().estimate(A, B, 8)),
    ("nan", lambda: _raises(lambda: _l().estimate([float('nan')] * 8, B, 8))),
    ("no_mut", lambda: _l().align(list(A), list(B), 2) is not None),
    ("align_type", lambda: isinstance(_l().align(A, B, 2), tuple)),
    ("bad_maxlag_neg", lambda: _raises(lambda: _l().estimate(A, B, -1))),
    ("float_psr", lambda: isinstance(_l().peak_sidelobe_ratio(A, A, 4), float)),
    ("silence", lambda: isinstance(_l().estimate([0.0] * 8, [0.0] * 8, 4), int)),
]


@pytest.mark.parametrize("name,check", CASES, ids=[c[0] for c in CASES])
def test_spec(name, check):
    assert check() is True
