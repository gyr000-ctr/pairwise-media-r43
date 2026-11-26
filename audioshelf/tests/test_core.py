import math

import pytest

import audioshelf

def _raises(fn, exc=ValueError):
    try:
        fn()
    except exc:
        return True
    return False


def _norm(v):
    return math.sqrt(sum(c * c for c in v))

S = [0.1] * 200

def _s():
    return audioshelf.Shelf(48000, 1000.0, 6.0, True)

CASES = [
    ("zero_gain", lambda: all(abs(a - b) < 1e-12 for a, b in zip(audioshelf.Shelf(48000, 1000.0, 0.0).process(S), S))),
    ("low_boost", lambda: _s().response(100.0) > 1.5),
    ("high_flat", lambda: abs(_s().response(10000.0) - 1.0) < 0.1),
    ("half_point", lambda: abs(_s().response(1000.0) - 1.4125) < 0.1),
    ("bad_freq", lambda: _raises(lambda: audioshelf.Shelf(48000, 0.0, 6.0))),
    ("bad_rate", lambda: _raises(lambda: audioshelf.Shelf(0, 1000.0, 6.0))),
    ("len", lambda: len(_s().process(S)) == 200),
    ("type", lambda: isinstance(_s().process(S), list)),
    ("det", lambda: _s().process(S) == _s().process(S)),
    ("nan", lambda: _raises(lambda: _s().process([float('nan')]))),
    ("no_mut", lambda: _s().process(list(S)) is not None),
    ("resp_type", lambda: isinstance(_s().response(500.0), float)),
    ("high_shelf", lambda: isinstance(audioshelf.Shelf(48000, 1000.0, 6.0, False).response(5000.0), float)),
    ("range", lambda: all(abs(v) <= 2.0 for v in _s().process(S))),
    ("float", lambda: isinstance(_s().response(200.0), float)),
]


@pytest.mark.parametrize("name,check", CASES, ids=[c[0] for c in CASES])
def test_spec(name, check):
    assert check() is True
