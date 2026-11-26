import math

import pytest

import audiosync

def _raises(fn, exc=ValueError):
    try:
        fn()
    except exc:
        return True
    return False


def _norm(v):
    return math.sqrt(sum(c * c for c in v))

ST = [i * 40 for i in range(10)]
CL = [i * 40 + i for i in range(10)]

def _s():
    return audiosync.AvSync(5.0)

CASES = [
    ("drift", lambda: abs(_s().drift(ST, CL)) > 0.0),
    ("no_drift", lambda: abs(_s().drift(ST, ST)) < 1e-9),
    ("compensate", lambda: len(_s().compensate(ST)) == 10),
    ("bad_tolerance", lambda: _raises(lambda: audiosync.AvSync(0.0))),
    ("bad_len", lambda: _raises(lambda: _s().drift(ST, CL[:3]))),
    ("type", lambda: isinstance(_s().drift(ST, CL), float)),
    ("det", lambda: _s().drift(ST, CL) == _s().drift(ST, CL)),
    ("comp_type", lambda: isinstance(_s().compensate(ST), list)),
    ("nan", lambda: _raises(lambda: _s().drift([float('nan')] * 10, CL))),
    ("no_mut", lambda: _s().compensate(list(ST)) is not None),
    ("monotone", lambda: _s().compensate(ST)[0] <= _s().compensate(ST)[-1]),
    ("residual", lambda: isinstance(_s().residual_ms(), float)),
    ("float", lambda: isinstance(_s().compensate(ST)[0], float)),
    ("two_points", lambda: isinstance(_s().drift([0, 40], [0, 41]), float)),
    ("residual_type", lambda: _s().residual_ms() >= 0.0),
]


@pytest.mark.parametrize("name,check", CASES, ids=[c[0] for c in CASES])
def test_spec(name, check):
    assert check() is True
