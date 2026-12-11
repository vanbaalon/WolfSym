"""Values without a native Python type in the data formats: CBOR tags, MessagePack extensions, exact decimal text."""

from __future__ import annotations

import re
from dataclasses import dataclass

__all__ = ["Tagged", "Ext", "Simple", "UNDEFINED", "RawNumber"]


@dataclass(frozen=True)
class Tagged:
    """A CBOR tag the reader does not interpret (tags 2, 3, 4, 5, 30, 55799 and the typed arrays are decoded):
    the tag number and the tagged value. Writing a Tagged value writes the tag."""

    tag: int
    value: object


@dataclass(frozen=True)
class Ext:
    """A MessagePack extension: the type code (-128..127; -1 is the timestamp) and the payload bytes."""

    type: int
    data: bytes


@dataclass(frozen=True)
class Simple:
    """A CBOR simple value other than false, true and null: 23 is undefined (UNDEFINED), the others are
    unassigned. Kept as such so that a document reads back and writes out unchanged."""

    value: int

    def __repr__(self):
        return "UNDEFINED" if self.value == 23 else f"Simple({self.value})"


UNDEFINED = Simple(23)

_NUMBER = re.compile(r"-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?\Z")


class RawNumber(str):
    """Exact decimal text written as a number (JSON) or a decimal fraction (CBOR tag 4), never through a double:
    RawNumber("0.1"). The text must be a JSON number."""

    def __new__(cls, text):
        text = str(text)
        if not _NUMBER.match(text):
            raise ValueError(f"not a JSON number: {text!r}")
        return super().__new__(cls, text)
