"""Identifier cleaning, folding and probability input validation.

Split out of performance_evidence.py without behaviour change."""

from __future__ import annotations

import math
import re
import unicodedata
from typing import Any, Sequence
from cellboundary._performance_evidence_constants import (
    MAXIMUM_CLASSES,
    MAXIMUM_IDENTIFIER_LENGTH,
    MAXIMUM_PROBABILITY_ENTRIES,
    MAXIMUM_ROWS,
    ROW_SUM_TOLERANCE,
)


def _is_number(value: Any) -> bool:
    if not isinstance(value, (int, float)) or isinstance(value, bool):
        return False
    try:
        return math.isfinite(float(value))
    except (OverflowError, ValueError):
        return False


def _materialize(value: Any, name: str, limit: int | None = None) -> list[Any]:
    if isinstance(value, (str, bytes, dict)):
        raise ValueError(f"{name} must be a sequence")
    try:
        iterator = iter(value)
    except TypeError:
        raise ValueError(f"{name} must be a sequence") from None
    result = []
    for item in iterator:
        result.append(item)
        if limit is not None and len(result) > limit:
            raise ValueError(f"{name} exceeds the recorded size cap")
    return result


def _clean_identifier(value: Any, allow_single_spaces: bool = False, max_length: int = MAXIMUM_IDENTIFIER_LENGTH) -> bool:
    """Identifier and context hygiene.

    Rejects every Unicode format, control, line separator, paragraph
    separator and surrogate character, every space separator other than
    the plain space, and any other whitespace. Plain spaces are allowed
    only as single internal separators when allow_single_spaces is set
    (class names, evidence references and rule context text). Row
    identifiers such as donor and cell identifiers allow no whitespace
    at all. Letters from more than one script in one value are rejected
    so a Cyrillic or Greek homoglyph cannot hide inside a Latin
    identifier. Identifiers and recorded context are ASCII only, so
    whole script homoglyph spelling cannot manufacture multiplicity.
    """
    if not isinstance(value, str) or not value or not value.isascii():
        return False
    if len(value) > max_length:
        return False
    if unicodedata.normalize("NFC", value) != value:
        return False
    if unicodedata.normalize("NFKC", value) != value:
        return False
    if allow_single_spaces:
        if value != value.strip() or "  " in value:
            return False
    scripts = set()
    for char in value:
        category = unicodedata.category(char)
        if category in ("Cf", "Cc", "Zl", "Zp", "Cs", "Mn", "Me", "Mc", "Nl", "No"):
            return False
        if not char.isascii() and category[0] in ("P", "S"):
            return False
        if category == "Zs" and not (allow_single_spaces and char == " "):
            return False
        if char.isspace() and not (allow_single_spaces and char == " "):
            return False
        if category.startswith("L"):
            name = unicodedata.name(char, "")
            if name:
                scripts.add(name.split(" ", 1)[0])
    return len(scripts) <= 1


_HOMOGLYPH_FOLD = str.maketrans({
    # Cyrillic lookalikes
    "а": "a", "е": "e", "о": "o", "р": "p", "с": "c", "у": "y",
    "х": "x", "к": "k", "м": "m", "н": "h", "т": "t", "в": "b",
    "ѕ": "s", "і": "i", "ј": "j", "һ": "h", "ԁ": "d", "ԝ": "w",
    "ԛ": "q", "ԥ": "p", "ԝ": "w",
    # Greek lookalikes
    "α": "a", "ε": "e", "ι": "i", "κ": "k", "ν": "v", "ο": "o",
    "ρ": "p", "τ": "t", "υ": "u", "χ": "x", "ω": "w", "β": "b",
    "η": "n", "μ": "u", "π": "n", "ς": "c", "σ": "o", "θ": "o",
    "λ": "a", "γ": "y", "ζ": "z", "ξ": "e", "φ": "o", "ψ": "y",
    "ø": "o",
    # Cherokee glyphs that visually spell Latin identifiers.
    "Ꭰ": "d", "Ꭺ": "a", "Ꭲ": "i", "Ꭳ": "o", "Ꭴ": "u", "Ꭵ": "v",
    "Ꭹ": "y", "Ꭽ": "h", "Ꭿ": "h", "Ꮀ": "h", "Ꮃ": "w", "Ꮎ": "o",
    "Ꮑ": "n", "Ꮝ": "s", "Ꮢ": "r", "Ꮤ": "t", "Ꮦ": "t", "Ꮭ": "l",
    "Ꮯ": "c", "Ꮲ": "p", "Ᏼ": "b",
    # Coptic lookalikes, lowercase after casefold.
    "ⲁ": "a", "ⲃ": "b", "ⲉ": "e", "ⲏ": "h", "ⲕ": "k", "ⲙ": "m",
    "ⲛ": "n", "ⲟ": "o", "ⲣ": "p", "ⲥ": "c", "ⲧ": "t", "ⲭ": "x",
    "ⲱ": "w", "ⲩ": "y", "ⲁ": "a",
})


def _fold_identifier(value: str, confusable: bool | str = True) -> str:
    folded = unicodedata.normalize("NFKC", value).casefold()
    # Whole script homoglyph spelling must not split one identifier
    # into two. Folding is for collision detection only. Accents,
    # Unicode decimal digits, punctuation wrapping or insertion and
    # common visual substitutions are folded conservatively so one
    # asserted identity cannot manufacture donor, class, cell,
    # candidate, baseline or evidence multiplicity by spelling.
    folded = folded.translate(_HOMOGLYPH_FOLD)
    folded = "".join(
        char for char in unicodedata.normalize("NFKD", folded)
        if unicodedata.category(char) != "Mn"
    )
    folded = "".join(
        str(unicodedata.digit(char))
        if unicodedata.category(char) == "Nd" else char
        for char in folded
    )
    folded = folded.replace("rn", "m").replace("cl", "d").replace("vv", "w")
    if confusable == "cell":
        # Internal separator position carries identity in cell
        # identifiers, so cell-1-23 and cell-12-3 stay distinct.
        # Separator kind and wrapping punctuation do not.
        folded = "".join(
            "-" if unicodedata.category(char).startswith(("P", "S")) else char
            for char in folded if not char.isspace()
        ).strip("-")
        # Repeated or mixed separators do not split one cell
        # identifier. Single separator position still carries
        # identity, so cell-1-23 and cell-12-3 stay distinct.
        folded = re.sub(r"-+", "-", folded)
    else:
        folded = "".join(
            char for char in folded
            if not unicodedata.category(char).startswith(("P", "S"))
            and not char.isspace()
        )
    if confusable:
        # Letter and digit lookalikes fold for every identity kind,
        # including cells. This is conservative collision
        # detection only.
        folded = folded.translate(str.maketrans({
            "l": "1", "i": "1", "o": "0", "s": "5", "b": "8",
            "z": "2", "g": "6", "q": "9", "t": "7", "e": "3",
            "a": "4",
        }))
        folded = re.sub(r"\d+", lambda m: m.group(0).lstrip("0") or "0", folded)
    return folded


def _folded_unique(values: Sequence[str], confusable: bool | str = True) -> bool:
    return len({_fold_identifier(value, confusable) for value in values}) == len(set(values))


def _validate_probabilities(
    name: str, values: Sequence[Sequence[float]] | None
) -> list[list[float]] | None:
    if values is None:
        return None
    rows: list[list[float]] = []
    width: int | None = None
    entries = 0
    if isinstance(values, (str, bytes, dict)):
        raise ValueError(f"{name} must be a sequence")
    try:
        iterator = iter(values)
    except TypeError:
        raise ValueError(f"{name} must be a sequence") from None
    # Stream rows so row and entry caps fire before oversized
    # input is fully materialized or converted.
    for index, row in enumerate(iterator):
        if index >= MAXIMUM_ROWS:
            raise ValueError(f"{name} exceeds the recorded size cap")
        if isinstance(row, (str, bytes, dict)):
            raise ValueError(f"{name} row {index} must be a sequence")
        row = _materialize(row, f"{name} row {index}", MAXIMUM_CLASSES)
        entries += len(row)
        if entries > MAXIMUM_PROBABILITY_ENTRIES:
            raise ValueError("probability entry count exceeds the recorded size cap")
        converted: list[float] = []
        for value in row:
            if not _is_number(value):
                raise ValueError(f"{name} contains a non finite or non numeric value")
            number = float(value)
            if number < 0.0 or number > 1.0:
                raise ValueError(f"{name} contains a probability outside zero to one")
            converted.append(number)
        if len(converted) < 2:
            raise ValueError(f"{name} rows must carry at least two classes")
        if width is None:
            width = len(converted)
        elif len(converted) != width:
            raise ValueError(f"{name} rows must have equal width")
        if abs(sum(converted) - 1.0) > ROW_SUM_TOLERANCE:
            raise ValueError(f"{name} row {index} does not sum to one")
        rows.append(converted)
    if not rows:
        raise ValueError(f"{name} must not be empty")
    return rows
