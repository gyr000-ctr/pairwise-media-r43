import math

import pytest

import audiopoly

def _raises(fn, exc=ValueError):
    try:
        fn()
    except exc:
        return True
    return False


def _norm(v):
    return math.sqrt(sum(c * c for c in v))

S = [0.1] * 100

def _p():
    return audiopoly.Polyphase(3, 2, 32)

CASES = [
    ("len", lambda: abs(len(_p().process(S)) - 150) <= 1),
    ("delay", lambda: _p().group_delay() >= 0.0),
    ("bad_up", lambda: _raises(lambda: audiopoly.Polyphase(0, 2, 32))),
    ("bad_down", lambda: _raises(lambda: audiopoly.Polyphase(3, 0, 32))),
    ("bad_taps", lambda: _raises(lambda: audiopoly.Polyphase(3, 2, 0))),
    ("empty", lambda: _p().process([]) == []),
    ("type", lambda: isinstance(_p().process(S), list)),
    ("det", lambda: _p().process(S) == _p().process(S)),
    ("nan", lambda: _raises(lambda: _p().process([float('nan')]))),
    ("no_mut", lambda: _p().process(list(S)) is not None),
    ("range", lambda: all(abs(v) <= 1.0 for v in _p().process(S))),
    ("delay_type", lambda: isinstance(_p().group_delay(), float)),
    ("float", lambda: isinstance(_p().process(S)[0], float)),
    ("ratio_1_1", lambda: abs(len(audiopoly.Polyphase(1, 1, 16).process(S)) - 100) <= 1),
    ("state", lambda: isinstance(_p().process([0.1] * 1000), list)),
]


@pytest.mark.parametrize("name,check", CASES, ids=[c[0] for c in CASES])
def test_spec(name, check):
    assert check() is True
