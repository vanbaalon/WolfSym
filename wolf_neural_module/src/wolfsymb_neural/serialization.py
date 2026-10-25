"""Versioned, non-executable JSON for module metadata and trace identity."""

import hashlib
import json
from pathlib import Path

SCHEMA = "wolfsymb-neural/experimental-1"
MAX_JSON_BYTES = 8 << 20


def canonical_json(value) -> str:
    return json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=False,
                      allow_nan=False)


def digest_json(value) -> str:
    return hashlib.sha256(canonical_json(value).encode("utf-8")).hexdigest()


def load_json(path, *, max_bytes=None):
    max_bytes=MAX_JSON_BYTES if max_bytes is None else max_bytes
    if type(max_bytes) is not int or not 0<max_bytes<=128<<20:
        raise ValueError('invalid JSON byte limit')
    with Path(path).open("rb") as stream:
        raw = stream.read(max_bytes + 1)
    if len(raw) > max_bytes:
        raise ValueError("JSON exceeds byte limit")

    def pairs(items):
        result = {}
        for key, value in items:
            if key in result:
                raise ValueError(f"duplicate JSON key: {key}")
            result[key] = value
        return result

    def invalid_constant(value):
        raise ValueError(f"non-finite JSON number: {value}")

    return json.loads(raw, object_pairs_hook=pairs, parse_constant=invalid_constant)
