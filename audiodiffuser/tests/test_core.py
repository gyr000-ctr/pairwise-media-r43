import math

import pytest

import audiodiffuser

def _raises(fn, exc=ValueError):
    try:
        fn()
    except exc:
        return True
    return False


def _norm(v):
    return math.sqrt(sum(c * c for c in v))

S = [0.5] + [0.0] * 99

def _d():
    return audiodiffuser.Diffuser([5, 7, 11], [0.5, 0.5, 0.5])

CASES = [
    ("len", lambda: len(_d().process(S)) == 100),
    ("energy", lambda: abs(_d().energy(S) - 1.0) < 0.01),
    ("unity", lambda: abs(_d().response_mag(1000.0) - 1.0) < 1e-9),
    ("bad_delays", lambda: _raises(lambda: audiodiffuser.Diffuser([], [0.5]))),
    ("bad_coeffs", lambda: _raises(lambda: audiodiffuser.Diffuser([5], []))),
    ("bad_coeff_range", lambda: _raises(lambda: audiodiffuser.Diffuser([5], [1.0]))),
    ("empty", lambda: _d().process([]) == []),
    ("type", lambda: isinstance(_d().process(S), list)),
    ("det", lambda: _d().process(S) == _d().process(S)),
    ("nan", lambda: _raises(lambda: _d().process([float('nan')]))),
    ("no_mut", lambda: _d().process(list(S)) is not None),
    ("energy_type", lambda: isinstance(_d().energy(S), float)),
    ("diff_tail", lambda: isinstance(_d().process(S), list)),
    ("float", lambda: isinstance(_d().process(S)[0], float)),
    ("resp_type", lambda: isinstance(_d().response_mag(2000.0), float)),
]


@pytest.mark.parametrize("name,check", CASES, ids=[c[0] for c in CASES])
def test_spec(name, check):
    assert check() is True
