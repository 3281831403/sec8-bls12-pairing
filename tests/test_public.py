"""Public contract tests for aggregated BLS signatures."""

from __future__ import annotations

import pytest

from blspair import (
    add_signature,
    begin_aggregation,
    decode_signature,
    encode_signature,
    hash_to_curve,
    keygen,
    seal_aggregation,
    sign,
    verify_aggregate,
)

SEED = bytes(range(32))
SEED2 = bytes(range(1, 33))
DST = b"BLS_SIG_V1"
OTHER_DST = b"BLS_SIG_V2"
MESSAGE = b"hello threshold"
PUBLIC_KEY = (2917753, 5399271)
PUBLIC_KEY2 = (6469221, 5754910)
HASH = (7900313, 8263129)
SIG = (7688028, 1760611)
SIG_TEXT = "bls1 03754f5c"
SIG2 = (7470743, 5803942)
AGGREGATE = (187119, 8277760)
LEADING_ZERO = (4997, 4465048)
ODD_Y = (2611296, 5019653)


def test_public_keygen_and_message_mapping() -> None:
    bundle = keygen(SEED)
    assert bundle["secret"] == 640943
    assert bundle["public_key"] == PUBLIC_KEY
    assert keygen(SEED) == bundle
    assert hash_to_curve(MESSAGE, DST) == HASH
    with pytest.raises(ValueError):
        keygen(b"short")
    with pytest.raises(ValueError):
        hash_to_curve(b"", DST)


def test_public_single_signature_acceptance() -> None:
    signature = sign(640943, MESSAGE, DST)
    assert signature == SIG
    assert verify_aggregate([(PUBLIC_KEY, MESSAGE, signature)], signature, DST) is True
    assert verify_aggregate([(PUBLIC_KEY, b"other", signature)], signature, DST) is False
    with pytest.raises(ValueError):
        sign(0, MESSAGE, DST)


def test_public_aggregation_ceremony() -> None:
    state = begin_aggregation(DST)
    assert state["phase"] == "opened"
    state = add_signature(state, MESSAGE, PUBLIC_KEY, SIG)
    state = add_signature(state, b"world", PUBLIC_KEY2, SIG2)
    assert len(state["pairs"]) == 2
    state = seal_aggregation(state)
    assert state["phase"] == "sealed"
    assert state["aggregate"] == AGGREGATE
    pairs = [(PUBLIC_KEY, MESSAGE, SIG), (PUBLIC_KEY2, b"world", SIG2)]
    assert verify_aggregate(pairs, AGGREGATE, DST) is True
    with pytest.raises(ValueError):
        add_signature(state, b"later", PUBLIC_KEY, SIG)


def test_public_canonical_signature_text() -> None:
    assert encode_signature(SIG) == SIG_TEXT
    assert decode_signature(SIG_TEXT) == SIG
    assert encode_signature(LEADING_ZERO) == "bls1 02001385"
    assert decode_signature("bls1 02001385") == LEADING_ZERO
    assert decode_signature(encode_signature(ODD_Y)) == ODD_Y
    for bad in (
        SIG_TEXT.upper(),
        "bls1 03754f5",
        SIG_TEXT + " ",
        "bls1 04754f5c",
    ):
        with pytest.raises(ValueError):
            decode_signature(bad)
    with pytest.raises(ValueError):
        encode_signature((0, 0))


def test_public_domain_separation_and_duplicate_signers() -> None:
    separated = hash_to_curve(MESSAGE, OTHER_DST)
    assert separated == (7382743, 7975224)
    assert separated != HASH
    assert verify_aggregate([(PUBLIC_KEY, MESSAGE, SIG)], SIG, OTHER_DST) is False
    with pytest.raises(ValueError):
        verify_aggregate(
            [(PUBLIC_KEY, MESSAGE, SIG), (PUBLIC_KEY, b"world", SIG2)],
            AGGREGATE,
            DST,
        )