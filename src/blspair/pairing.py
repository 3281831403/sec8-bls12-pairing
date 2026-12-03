"""BLS signatures over a small pairing-friendly curve with a stateful aggregator.

The curve is the supersingular curve ``y^2 = x^3 + x`` over a 24-bit prime
field, with group order ``p + 1 = 4 * r`` and embedding degree two.  Signatures
live in the prime order subgroup of the base curve; the symmetric reduced Tate
pairing is evaluated through the distortion map ``(x, y) -> (-x, i*y)`` into
``Fp2``.  Aggregation is a four stage ceremony: open, collect, seal, verify.
"""

from __future__ import annotations

import hashlib
import re

_P = 8389027
_R = 2097257
_COFACTOR = 4
_GX = 2232268
_GY = 2074866
_G = (_GX, _GY)
_X_HEX = 2 * ((_P.bit_length() + 7) // 8)
_POINT_TEXT = re.compile(r"^bls1 (02|03)([0-9a-f]{%d})\Z" % _X_HEX)
# Reduced Tate pairing final exponent: (p^2 - 1) / r (embedding degree two).
_FINAL_EXP = (_P * _P - 1) // _R
_MAX_DST = 64
_MAX_MESSAGE = 256
_MAX_SIGNERS = 16


# --- field arithmetic -------------------------------------------------------

def _f2_add(left, right):
    return ((left[0] + right[0]) % _P, (left[1] + right[1]) % _P)


def _f2_sub(left, right):
    return ((left[0] - right[0]) % _P, (left[1] - right[1]) % _P)


def _f2_mul(left, right):
    a, b = left
    c, d = right
    return ((a * c - b * d) % _P, (a * d + b * c) % _P)


def _f2_sqr(value):
    return _f2_mul(value, value)


def _f2_inv(value):
    norm = (value[0] * value[0] + value[1] * value[1]) % _P
    inverse = pow(norm, -1, _P)
    return (value[0] * inverse % _P, (-value[1]) * inverse % _P)


def _f2_pow(value, exponent):
    result = (1, 0)
    base = value
    while exponent:
        if exponent & 1:
            result = _f2_mul(result, base)
        base = _f2_sqr(base)
        exponent >>= 1
    return result


# --- base curve arithmetic in Fp -------------------------------------------

def _on_curve(point):
    if not isinstance(point, tuple) or len(point) != 2:
        return False
    x, y = point
    if type(x) is not int or type(y) is not int:
        return False
    if not (0 <= x < _P and 0 <= y < _P):
        return False
    return (y * y - x * x * x - x) % _P == 0


def _g1_double(point):
    if point is None:
        return None
    x, y = point
    if y == 0:
        return None
    slope = (3 * x * x + 1) % _P * pow(2 * y, -1, _P) % _P
    x3 = (slope * slope - 2 * x) % _P
    return (x3, (slope * (x - x3) - y) % _P)


def _g1_add(left, right):
    if left is None:
        return right
    if right is None:
        return left
    if left[0] == right[0]:
        if (left[1] + right[1]) % _P == 0:
            return None
        return _g1_double(left)
    slope = (right[1] - left[1]) * pow(right[0] - left[0], -1, _P) % _P
    x3 = (slope * slope - left[0] - right[0]) % _P
    return (x3, (slope * (left[0] - x3) - left[1]) % _P)


def _g1_mul(scalar, point):
    result = None
    addend = point
    while scalar:
        if scalar & 1:
            result = _g1_add(result, addend)
        addend = _g1_double(addend)
        scalar >>= 1
    return result


def _to_f2(point):
    if point is None:
        return None
    return ((point[0], 0), (point[1], 0))


def _f2_zero(value):
    return value[0] == 0 and value[1] == 0


def _e_add(left, right):
    if left is None:
        return right
    if right is None:
        return left
    x1, y1 = left
    x2, y2 = right
    if x1 == x2:
        if _f2_zero(_f2_add(y1, y2)):
            return None
        slope = _f2_mul(
            _f2_add(_f2_mul((3, 0), _f2_sqr(x1)), (1, 0)),
            _f2_inv(_f2_mul((2, 0), y1)),
        )
    else:
        slope = _f2_mul(_f2_sub(y2, y1), _f2_inv(_f2_sub(x2, x1)))
    x3 = _f2_sub(_f2_sub(_f2_sqr(slope), x1), x2)
    y3 = _f2_sub(_f2_mul(slope, _f2_sub(x1, x3)), y1)
    return (x3, y3)


def _e_double(point):
    x1, y1 = point
    slope = _f2_mul(
        _f2_add(_f2_mul((3, 0), _f2_sqr(x1)), (1, 0)),
        _f2_inv(_f2_mul((2, 0), y1)),
    )
    x3 = _f2_sub(_f2_sqr(slope), _f2_mul((2, 0), x1))
    y3 = _f2_sub(_f2_mul(slope, _f2_sub(x1, x3)), y1)
    return (x3, y3)


def _distort(point):
    x, y = point
    return ((-x) % _P, 0), (0, y)


# --- Miller loop and final exponentiation ----------------------------------

def _tangent(point, target):
    x1, y1 = point
    xq, yq = target
    slope = _f2_mul(
        _f2_add(_f2_mul((3, 0), _f2_sqr(x1)), (1, 0)),
        _f2_inv(_f2_mul((2, 0), y1)),
    )
    line = _f2_sub(_f2_sub(yq, y1), _f2_mul(slope, _f2_sub(xq, x1)))
    x3 = _f2_sub(_f2_sqr(slope), _f2_mul((2, 0), x1))
    vertical = _f2_sub(xq, x3)
    y3 = _f2_sub(_f2_mul(slope, _f2_sub(x1, x3)), y1)
    return line, vertical, (x3, y3)


def _chord(point, other, target):
    x1, y1 = point
    x2, y2 = other
    xq, yq = target
    slope = _f2_mul(_f2_sub(y2, y1), _f2_inv(_f2_sub(x2, x1)))
    line = _f2_sub(_f2_sub(yq, y1), _f2_mul(slope, _f2_sub(xq, x1)))
    x3 = _f2_sub(_f2_sub(_f2_sqr(slope), x1), x2)
    vertical = _f2_sub(xq, x3)
    y3 = _f2_sub(_f2_mul(slope, _f2_sub(x1, x3)), y1)
    return line, vertical, (x3, y3)


def _miller(point, target):
    numerator = (1, 0)
    denominator = (1, 0)
    current = _to_f2(point)
    anchor = _to_f2(point)
    for bit in bin(_R)[3:]:
        if current is None:
            break
        line, vertical, current = _tangent(current, target)
        numerator = _f2_mul(_f2_sqr(numerator), line)
        denominator = _f2_mul(_f2_sqr(denominator), vertical)
        if bit == "1":
            if _f2_zero(_f2_sub(current[0], anchor[0])) and _f2_zero(
                _f2_add(current[1], anchor[1])
            ):
                numerator = _f2_mul(numerator, _f2_sub(target[0], current[0]))
                current = None
                break
            line, vertical, current = _chord(current, anchor, target)
            numerator = _f2_mul(numerator, line)
            denominator = _f2_mul(denominator, vertical)
    return _f2_mul(numerator, _f2_inv(denominator))


def _pairing(left, right):
    value = _miller(left, _distort(right))
    # Final exponentiation turns the raw Miller evaluation into the reduced
    # Tate pairing, which is bilinear and takes values in the r-th roots.
    return _f2_pow(value, _FINAL_EXP)


# --- public API -------------------------------------------------------------

def _check_dst(dst):
    if not isinstance(dst, (bytes, bytearray)):
        raise ValueError("invalid domain")
    dst = bytes(dst)
    if not (1 <= len(dst) <= _MAX_DST):
        raise ValueError("invalid domain")
    if any(byte < 0x20 or byte > 0x7E for byte in dst):
        raise ValueError("invalid domain")
    return dst


def _check_message(message):
    if not isinstance(message, (bytes, bytearray)):
        raise ValueError("invalid message")
    message = bytes(message)
    if not (1 <= len(message) <= _MAX_MESSAGE):
        raise ValueError("invalid message")
    return message


def _check_public_key(public_key):
    if not _on_curve(public_key) or public_key is None:
        raise ValueError("invalid public key")
    if _g1_mul(_R, public_key) is not None:
        raise ValueError("invalid public key")
    return public_key


def _check_signature(signature):
    if not _on_curve(signature) or signature is None:
        raise ValueError("invalid signature")
    if _g1_mul(_R, signature) is not None:
        raise ValueError("invalid signature")
    return signature


def keygen(seed):
    """Derive a signing scalar and its public key from a 32 byte seed."""
    if not isinstance(seed, (bytes, bytearray)) or len(seed) != 32:
        raise ValueError("invalid seed")
    secret = int.from_bytes(hashlib.sha256(b"bls-secret|" + bytes(seed)).digest(), "big") % (_R - 1) + 1
    return {"secret": secret, "public_key": _g1_mul(secret, _G)}


def hash_to_curve(message, dst):
    """Map a message into the prime order subgroup with a domain separator."""
    message = _check_message(message)
    dst = _check_dst(dst)
    for counter in range(256):
        digest = hashlib.sha256(
            b"bls-h2c|" + dst + b"|" + message + bytes([counter])
        ).digest()
        x = int.from_bytes(digest, "big") % _P
        square = (x * x * x + x) % _P
        y = pow(square, (_P + 1) // 4, _P)
        # p == 3 (mod 4): the exponentiation yields a root only when ``square``
        # is a quadratic residue; otherwise the candidate x has no sqrt and the
        # counter advances.
        if y * y % _P != square:
            continue
        # Try-and-increment produced a curve point; clear the cofactor so the
        # result lands in the prime order subgroup of size _R.
        point = _g1_mul(_COFACTOR, (x, y))
        if point is None:
            continue
        if _g1_mul(_R, point) is not None:
            continue
        return point
    raise ValueError("invalid message")


def sign(secret, message, dst):
    """Sign a message with the derived secret scalar."""
    if type(secret) is not int or not (1 <= secret < _R):
        raise ValueError("invalid secret")
    return _g1_mul(secret, hash_to_curve(message, dst))


def begin_aggregation(dst):
    """Stage 1: open an aggregation session bound to one domain separator."""
    dst = _check_dst(dst)
    return {
        "phase": "opened",
        "domain": dst,
        "pairs": [],
        "seen": [],
        "aggregate": None,
    }


def add_signature(state, message, public_key, signature):
    """Stage 2: validate and append one signed message."""
    if not isinstance(state, dict) or state.get("phase") != "opened":
        raise ValueError("bad phase")
    message = _check_message(message)
    public_key = _check_public_key(public_key)
    signature = _check_signature(signature)
    if public_key in state["seen"]:
        raise ValueError("duplicate signer")
    if any(pair["message"] == message for pair in state["pairs"]):
        raise ValueError("duplicate message")
    if _pairing(signature, _G) != _pairing(hash_to_curve(message, state["domain"]), public_key):
        raise ValueError("invalid signature")
    added = dict(state)
    added["pairs"] = state["pairs"] + [
        {"message": message, "public_key": public_key, "signature": signature}
    ]
    added["seen"] = state["seen"] + [public_key]
    return added


def seal_aggregation(state):
    """Stage 3: sum the collected signatures and re-check the aggregate."""
    if not isinstance(state, dict) or state.get("phase") != "opened":
        raise ValueError("bad phase")
    if not state["pairs"]:
        raise ValueError("empty aggregate")
    aggregate = None
    for pair in state["pairs"]:
        aggregate = _g1_add(aggregate, pair["signature"])
    pairs = [(pair["public_key"], pair["message"], pair["signature"]) for pair in state["pairs"]]
    if not verify_aggregate(pairs, aggregate, state["domain"]):
        raise ValueError("invalid aggregate")
    sealed = dict(state)
    sealed["aggregate"] = aggregate
    sealed["phase"] = "sealed"
    return sealed


def verify_aggregate(pairs, aggregate, dst):
    """Stage 4: verify a multi-message aggregate against its signer set."""
    dst = _check_dst(dst)
    if not isinstance(pairs, (list, tuple)) or not (1 <= len(pairs) <= _MAX_SIGNERS):
        raise ValueError("invalid batch")
    if not _on_curve(aggregate) or aggregate is None:
        raise ValueError("invalid aggregate")
    if _g1_mul(_R, aggregate) is not None:
        raise ValueError("invalid aggregate")
    seen_keys = []
    seen_messages = []
    product = (1, 0)
    for pair in pairs:
        if not isinstance(pair, (tuple, list)) or len(pair) != 3:
            raise ValueError("invalid batch")
        public_key, message, signature = pair
        public_key = _check_public_key(public_key)
        message = _check_message(message)
        signature = _check_signature(signature)
        if message in seen_messages or public_key in seen_keys:
            raise ValueError("invalid batch")
        seen_keys.append(public_key)
        seen_messages.append(message)
        expected = _pairing(hash_to_curve(message, dst), public_key)
        # Every individual signature must authenticate its own message/key;
        # otherwise a substituted signature would be masked by the aggregate.
        if _pairing(signature, _G) != expected:
            return False
        product = _f2_mul(product, expected)
    # The aggregate signature is the sum of the individual signatures, so the
    # verification equation is e(aggregate, G) == product e(H(m_i), pk_i).
    return _pairing(aggregate, _G) == product


def encode_signature(point):
    """Render a subgroup point as fixed width canonical text."""
    _check_signature(point)
    x, y = point
    prefix = "02" if y % 2 == 0 else "03"
    return "bls1 %s%0*x" % (prefix, _X_HEX, x)


def decode_signature(text):
    """Parse canonical point text and recover the even or odd y coordinate."""
    if not isinstance(text, str):
        raise ValueError("invalid signature")
    match = _POINT_TEXT.match(text)
    if match is None:
        raise ValueError("invalid signature")
    x = int(match.group(2), 16)
    if not (0 <= x < _P):
        raise ValueError("invalid signature")
    square = (x * x * x + x) % _P
    y = pow(square, (_P + 1) // 4, _P)
    if y * y % _P != square:
        raise ValueError("invalid signature")
    # The marker records the parity of the canonical y coordinate; pick the
    # matching square root so encoding then decoding restores the exact point.
    if y % 2 != int(match.group(1)) % 2:
        y = (-y) % _P
    point = (x, y)
    _check_signature(point)
    return point
