"""The literature lane's family PWM is width-fair on pre-cut sites of mixed length (EXP096).

`em_finder.discover` skips sites shorter than the width and keys widths by loglik / W, so on mixed-length
literature sites it settles at the 12-bp floor. `discover_framed` frames every site in N and picks the
width by BIC; `known_operators.family_consensus` must use it.
"""
from __future__ import annotations

import random

from predictor.annotate import known_operators
from predictor.motifs import em_finder

_COMP = str.maketrans("ACGT", "TGCA")


def _rc(s: str) -> str:
    return s.translate(_COMP)[::-1]


def _mixed_length_sites(seed: int = 3):
    """A 20-bp palindrome: 12 sites carry only its central 12 bp, 12 carry it whole inside random flanks."""
    rng = random.Random(seed)
    half = "TGATAATGAT"
    core = half + _rc(half)
    assert core == _rc(core) and len(core) == 20

    def mutate(s, k=1):
        s = list(s)
        for _ in range(k):
            s[rng.randrange(len(s))] = rng.choice("ACGT")
        return "".join(s)

    short = [mutate(core[4:16]) for _ in range(12)]
    full = ["".join(rng.choice("ACGT") for _ in range(rng.randint(0, 4))) + mutate(core)
            + "".join(rng.choice("ACGT") for _ in range(rng.randint(0, 4))) for _ in range(12)]
    return core, short + full


def test_frame_sites_centres_short_sites():
    framed = em_finder.frame_sites(["ACGTAC", "A" * 12], 10)
    assert framed == ["NNACGTACNN", "A" * 12]


def test_discover_framed_recovers_the_full_width():
    core, sites = _mixed_length_sites()
    fair = em_finder.discover_framed(sites, widths=range(12, 30), restarts=2)
    assert 18 <= fair.width <= 22, fair.width
    biased = em_finder.discover(sites, widths=range(12, 30), restarts=2)
    assert biased.width < fair.width          # the bias this replaces
    cons = "".join("ACGT"[i] for i in fair.prob.argmax(axis=0))
    best = max(sum(a == b for a, b in zip(core, cons[o:o + 20])) for o in range(max(1, fair.width - 19)))
    assert best >= 16, cons


def test_discover_framed_needs_three_sites():
    assert em_finder.discover_framed(["ACGTACGTACGTAC", "ACGTACGTACGTAC"]) is None


def test_family_consensus_uses_the_width_fair_construction(monkeypatch):
    index = known_operators.load_index()
    family = max(index["by_family"], key=lambda f: len(index["by_family"][f]))
    called = {}
    real = em_finder.discover_framed

    def spy(sites, **kw):
        called["n"] = len(sites)
        return real(sites, **{**kw, "widths": range(12, 16), "restarts": 1})

    monkeypatch.setattr(em_finder, "discover_framed", spy)
    monkeypatch.setattr(em_finder, "discover", lambda *a, **k: (_ for _ in ()).throw(AssertionError("biased")))
    pwm, n = known_operators.family_consensus(family, cache=False)
    assert called["n"] == n and pwm is not None and pwm.shape[0] == 4


def test_tf_balanced_takes_operators_round_robin_across_tfs(monkeypatch):
    index = {"by_tf": {"A": ["a1", "a2", "a3", "a4"], "B": ["b1"], "C": ["c1", "c2"]},
             "tf_meta": {"A": {"family": "F"}, "B": {"family": "F"}, "C": {"family": "F"}}}
    monkeypatch.setattr(known_operators, "load_index", lambda: index)
    pool = ["a1", "a2", "a3", "a4", "b1", "c1", "c2", "x1"]
    assert known_operators._tf_balanced(pool, "F", 5) == ["a1", "b1", "c1", "x1", "a2"]
    assert known_operators._tf_balanced(pool, "F", 20) == pool      # within budget: unchanged
