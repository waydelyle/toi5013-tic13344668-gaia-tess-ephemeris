#!/usr/bin/env python3
"""
Pure Python standard-library release integrity, strict input validation,
safe POSIX path resolution, non-blocking regular-file I/O, strict JSON/CSV
parsing, and W3C PNG 3rd Edition validation guards.
"""

import sys

sys.dont_write_bytecode = True

import errno
import hashlib
import json
import math
import os
import re
import stat
import struct
import unicodedata
import zlib
from pathlib import Path

EXPECTED_VERSION = "v1.0.1"
EXPECTED_CREATOR_TUPLE = (
    "Lyle, Wayde",
    "Independent (Isle of Man)",
    "0009-0002-3379-4540",
)

CANONICAL_FIGURES = {
    "fig1": "fig1_toi5013_triple_synthesis.png",
    "fig2": "fig2_tic13344668_bd_synthesis.png",
}

PINNED_RELEASE_SHA256 = {
    ".gitignore": "40610d15b70cbec97813ec70177d2bcc463e53c5b505a4052e08fdc6250f1030",
    "LICENSE": "87139eeaa93ec7b45b301588027b7eac36bbdf2a43389ce15e93724649624c5b",
    "README.md": "a3f7d28d64d7379675be89ad50d2d04c5d48267603b3302d6e7a1000833ac28b",
    "data/tic13344668_s32_cycle_check.csv": "3246c1b36dc198e4aa87c915d4fb04d7df7d50d83245d7982601f4fc574d2038",
    "data/tic13344668_synthesis.json": "375c976d63f1c0404043944865ae297ecfaf132d66ce4bca0873df831cc528e3",
    "data/toi5013_depth_duration.csv": "d7f7bfd50bb003775d77f0d4363a53fb128574df84947feb9f56c2a712ad2adf",
    "data/toi5013_ephemeris_2027.csv": "182fb68ca2a1da8fa46e53f4d7187d437f8e4f63e20c01746ddbc0a1f2a7ff14",
    "data/toi5013_synthesis.json": "481da434b1c90b5ab074cee556abeed80ca620bab88b90b96ba074594e64e358",
    "data/toi5013_timing_canonical.csv": "f474f217970544ca613e9ed2035066752df3d246502db84d23b90fd7aca9fa77",
    "data/transit_predictions_2027_2028.csv": "dd93f0d162533a695974962b9662594408bbc0022fdee6950e66d11435a7367b",
    "figures/fig1_toi5013_triple_synthesis.png": "f0d341c9c098d6119d6368b3a7b99cd1fccfe075757eda99557e33ef81b2bd55",
    "figures/fig2_tic13344668_bd_synthesis.png": "3d7295e5d8f25e501ce6539ba2b97e9c4ffe1fc641923a03b77c9b5a84a6840d",
    "paper/MANUSCRIPT.md": "89487f56b2494fe6fe4874c2850253d241e76802c73e883129ea9a51434cfe2d",
}

EXPECTED_TRACKED_FILES = frozenset(
    set(PINNED_RELEASE_SHA256.keys())
    | {
        ".zenodo.json",
        "SHA256SUMS",
        "figures/generate_figures.py",
        "verification/release_guard.py",
        "verification/verify_all.py",
    }
)

DEFAULT_MAX_FILE_BYTES = 16 * 1024 * 1024
DEFAULT_MAX_JSON_DEPTH = 32
DEFAULT_MAX_PNG_PIXELS = 32_000_000
DEFAULT_MAX_PNG_DECOMPRESSED = 64 * 1024 * 1024
DEFAULT_MAX_ICC_BYTES = 4 * 1024 * 1024
DEFAULT_MAX_GIT_ENTRIES = 50_000
PNG_SIGNATURE = b"\x89PNG\r\n\x1a\n"
PNG_MAX_UINT31 = 0x7FFFFFFF
_SRGB_GAMA = 45455
_SRGB_CHRM: tuple[int, ...] = (
    31270,
    32900,
    64000,
    33000,
    30000,
    60000,
    15000,
    6000,
)

_RE_SHA256_LINE = re.compile(r"\A([0-9a-f]{64})  ([^\x00-\x1f\x7f]+)\Z")
_RE_REL_POSIX_PATH = re.compile(r"\A[A-Za-z0-9._-]+(?:/[A-Za-z0-9._-]+)*\Z")
_RE_PNG_LEAF = re.compile(r"\A[A-Za-z0-9][A-Za-z0-9._-]*\.png\Z")
_RE_STRICT_INT = re.compile(r"\A-?(?:0|[1-9][0-9]*)\Z")
_RE_STRICT_DECIMAL = re.compile(
    r"\A-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?\Z"
)
_RE_STRICT_FRACTION = re.compile(
    r"\A(-?(?:0|[1-9][0-9]*))/([1-9][0-9]*)\Z"
)
_RE_GIT_HEAD = re.compile(
    r"\A(?:ref: refs/[A-Za-z0-9._/-]+|[0-9a-f]{40}|[0-9a-f]{64})\Z"
)
_RE_ORCID = re.compile(r"\A[0-9]{4}-[0-9]{4}-[0-9]{4}-[0-9]{3}[0-9X]\Z")

_ADAM7_PASSES = (
    (0, 0, 8, 8),
    (4, 0, 8, 8),
    (0, 4, 4, 8),
    (2, 0, 4, 4),
    (0, 2, 2, 4),
    (1, 0, 2, 2),
    (0, 1, 1, 2),
)

_PNG_VALID_BIT_DEPTHS = {
    0: frozenset({1, 2, 4, 8, 16}),
    2: frozenset({8, 16}),
    3: frozenset({1, 2, 4, 8}),
    4: frozenset({8, 16}),
    6: frozenset({8, 16}),
}

_PNG_SAMPLES_PER_PIXEL = {
    0: 1,
    2: 3,
    3: 1,
    4: 2,
    6: 4,
}

_PNG_CRITICAL_CHUNKS = frozenset({b"IHDR", b"PLTE", b"IDAT", b"IEND"})
_MACOS_LEADING_SYMLINKS = frozenset({"tmp", "var", "etc"})


def python_subprocess_flags() -> list[str]:
    """Return interpreter flags preserving -B, -S, and -O/-OO."""
    flags = ["-B"]
    if sys.flags.no_site:
        flags.append("-S")
    if sys.flags.optimize >= 2:
        flags.append("-OO")
    elif sys.flags.optimize == 1:
        flags.append("-O")
    return flags


def require_str(
    val: object,
    name: str,
    *,
    non_empty: bool = False,
    min_len: int | None = None,
    max_len: int | None = None,
) -> str:
    """Validate that val is an exact str meeting optional length bounds."""
    if type(name) is not str or not name:
        raise TypeError("name must be a non-empty exact str")
    if type(non_empty) is not bool:
        raise TypeError("non_empty must be exact bool")
    if min_len is not None:
        if type(min_len) is not int or min_len < 0:
            raise TypeError("min_len must be None or non-negative exact int")
    if max_len is not None:
        if type(max_len) is not int or max_len < 0:
            raise TypeError("max_len must be None or non-negative exact int")
    if min_len is not None and max_len is not None and min_len > max_len:
        raise ValueError("min_len cannot exceed max_len")
    if type(val) is not str:
        raise TypeError(f"{name} must be exact str, got {type(val).__name__}")
    if non_empty and not val:
        raise ValueError(f"{name} must be non-empty")
    if min_len is not None and len(val) < min_len:
        raise ValueError(f"{name} length {len(val)} < {min_len}")
    if max_len is not None and len(val) > max_len:
        raise ValueError(f"{name} length {len(val)} > {max_len}")
    return val


def require_bool(val: object, name: str) -> bool:
    """Validate that val is an exact bool."""
    require_str(name, "name", non_empty=True)
    if type(val) is not bool:
        raise TypeError(f"{name} must be exact bool, got {type(val).__name__}")
    return val


def require_bytes(
    val: object,
    name: str,
    *,
    min_len: int | None = None,
    max_len: int | None = None,
) -> bytes:
    """Validate that val is exact bytes (rejecting bytearray and subclasses)."""
    require_str(name, "name", non_empty=True)
    if min_len is not None:
        if type(min_len) is not int or min_len < 0:
            raise TypeError("min_len must be None or non-negative exact int")
    if max_len is not None:
        if type(max_len) is not int or max_len < 0:
            raise TypeError("max_len must be None or non-negative exact int")
    if min_len is not None and max_len is not None and min_len > max_len:
        raise ValueError("min_len cannot exceed max_len")
    if type(val) is not bytes:
        raise TypeError(f"{name} must be exact bytes, got {type(val).__name__}")
    if min_len is not None and len(val) < min_len:
        raise ValueError(f"{name} length {len(val)} < {min_len}")
    if max_len is not None and len(val) > max_len:
        raise ValueError(f"{name} length {len(val)} > {max_len}")
    return val


def require_int(
    val: object,
    name: str,
    *,
    min_value: int | None = None,
    max_value: int | None = None,
    max_digits: int | None = None,
) -> int:
    """Validate exact int with base-10 digit bound checked before formatting."""
    require_str(name, "name", non_empty=True)
    if min_value is not None and type(min_value) is not int:
        raise TypeError("min_value must be None or exact int")
    if max_value is not None and type(max_value) is not int:
        raise TypeError("max_value must be None or exact int")
    if min_value is not None and max_value is not None and min_value > max_value:
        raise ValueError("min_value cannot exceed max_value")
    if max_digits is not None:
        if type(max_digits) is not int:
            raise TypeError("max_digits must be None or exact int")
        if max_digits < 1 or max_digits > 1000:
            raise ValueError("max_digits must be in [1, 1000]")
    if type(val) is not int:
        raise TypeError(f"{name} must be exact int, got {type(val).__name__}")
    if max_digits is not None and abs(val) >= 10 ** max_digits:
        raise ValueError(f"{name} exceeds {max_digits} base-10 digits")
    if min_value is not None and val < min_value:
        raise ValueError(f"{name} must be >= {min_value}")
    if max_value is not None and val > max_value:
        raise ValueError(f"{name} must be <= {max_value}")
    return val


def _validate_bound_real(bound: object, bound_name: str) -> float:
    """Validate min_value/max_value bound as finite exact int or exact float."""
    require_str(bound_name, "bound_name", non_empty=True)
    if type(bound) is int:
        if abs(bound) >= 10 ** 309:
            raise ValueError(f"{bound_name} out of float range")
        out = float(bound)
    elif type(bound) is float:
        out = bound
    else:
        raise TypeError(f"{bound_name} must be exact int or float, got {type(bound).__name__}")
    if not math.isfinite(out):
        raise ValueError(f"{bound_name} must be finite")
    return out


def require_real(
    val: object,
    name: str,
    *,
    min_value: int | float | None = None,
    max_value: int | float | None = None,
    allow_int: bool = True,
    max_digits: int | None = None,
) -> float:
    """Validate finite real (exact float, or exact int when allow_int=True).
    All constraint arguments are validated before branching on val."""
    require_str(name, "name", non_empty=True)
    require_bool(allow_int, "allow_int")
    if max_digits is not None:
        require_int(max_digits, "max_digits", min_value=1, max_value=1000)
    min_f = _validate_bound_real(min_value, "min_value") if min_value is not None else None
    max_f = _validate_bound_real(max_value, "max_value") if max_value is not None else None
    if min_f is not None and max_f is not None and min_f > max_f:
        raise ValueError("min_value cannot exceed max_value")

    if type(val) is int:
        if not allow_int:
            raise TypeError(f"{name} must be exact float, got int")
        if max_digits is not None and abs(val) >= 10 ** max_digits:
            raise ValueError(f"{name} exceeds {max_digits} base-10 digits")
        if abs(val) >= 10 ** 309:
            raise ValueError(f"{name} integer overflows float")
        fval = float(val)
    elif type(val) is float:
        fval = val
    else:
        raise TypeError(f"{name} must be exact float/int, got {type(val).__name__}")

    if not math.isfinite(fval):
        raise ValueError(f"{name} must be finite")
    if min_f is not None and fval < min_f:
        raise ValueError(f"{name} must be >= {min_f}")
    if max_f is not None and fval > max_f:
        raise ValueError(f"{name} must be <= {max_f}")
    return fval


def require_exact_sequence(
    seq: object,
    name: str,
    *,
    container_types: tuple[type, ...] = (tuple, list),
    min_len: int | None = None,
    max_len: int | None = None,
) -> tuple | list:
    """Validate that seq has an exact container type (rejecting subclasses)."""
    require_str(name, "name", non_empty=True)
    if type(container_types) is not tuple or not container_types:
        raise TypeError("container_types must be a non-empty exact tuple")
    for ct in container_types:
        if ct not in (tuple, list):
            raise TypeError("container_types entries must be tuple or list")
    if min_len is not None:
        require_int(min_len, "min_len", min_value=0)
    if max_len is not None:
        require_int(max_len, "max_len", min_value=0)
    if min_len is not None and max_len is not None and min_len > max_len:
        raise ValueError("min_len cannot exceed max_len")
    if type(seq) not in container_types:
        raise TypeError(f"{name} must be exact {container_types}, got {type(seq).__name__}")
    if min_len is not None and len(seq) < min_len:
        raise ValueError(f"{name} length {len(seq)} < {min_len}")
    if max_len is not None and len(seq) > max_len:
        raise ValueError(f"{name} length {len(seq)} > {max_len}")
    return seq


def require_exact_dict(val: object, name: str) -> dict:
    """Validate that val is an exact dict (rejecting dict subclasses)."""
    require_str(name, "name", non_empty=True)
    if type(val) is not dict:
        raise TypeError(f"{name} must be exact dict, got {type(val).__name__}")
    return val


def parse_strict_int(
    text: object,
    name: str,
    *,
    min_value: int | None = None,
    max_value: int | None = None,
    max_digits: int = 18,
) -> int:
    """Parse an exact base-10 integer string with digit check before int()."""
    require_str(name, "name", non_empty=True)
    require_int(max_digits, "max_digits", min_value=1, max_value=1000)
    if min_value is not None:
        require_int(min_value, "min_value")
    if max_value is not None:
        require_int(max_value, "max_value")
    if min_value is not None and max_value is not None and min_value > max_value:
        raise ValueError("min_value cannot exceed max_value")
    s = require_str(text, name, non_empty=True)
    if _RE_STRICT_INT.fullmatch(s) is None:
        raise ValueError(f"{name} is not a valid base-10 integer: {s!r}")
    digits = s[1:] if s.startswith("-") else s
    if len(digits) > max_digits:
        raise ValueError(f"{name} exceeds {max_digits} base-10 digits")
    val = int(s)
    return require_int(val, name, min_value=min_value, max_value=max_value, max_digits=max_digits)


def parse_strict_float(
    text: object,
    name: str,
    *,
    min_value: int | float | None = None,
    max_value: int | float | None = None,
    max_digits: int = 32,
) -> float:
    """Parse a strict finite decimal/scientific string with digit bounds before float()."""
    require_str(name, "name", non_empty=True)
    require_int(max_digits, "max_digits", min_value=1, max_value=1000)
    min_f = _validate_bound_real(min_value, "min_value") if min_value is not None else None
    max_f = _validate_bound_real(max_value, "max_value") if max_value is not None else None
    if min_f is not None and max_f is not None and min_f > max_f:
        raise ValueError("min_value cannot exceed max_value")
    s = require_str(text, name, non_empty=True)
    if _RE_STRICT_DECIMAL.fullmatch(s) is None:
        raise ValueError(f"{name} is not a valid decimal number: {s!r}")
    body = s[1:] if s.startswith("-") else s
    if "e" in body or "E" in body:
        sep = "e" if "e" in body else "E"
        mantissa, exp_part = body.split(sep, 1)
        exp_digits = exp_part[1:] if exp_part[0] in "+-" else exp_part
        if len(exp_digits) > 4:
            raise ValueError(f"{name} exponent exceeds 4 base-10 digits")
    else:
        mantissa = body
    mantissa_digits = mantissa.replace(".", "")
    if len(mantissa_digits) > max_digits:
        raise ValueError(f"{name} mantissa exceeds {max_digits} base-10 digits")
    val = float(s)
    return require_real(val, name, min_value=min_f, max_value=max_f)


def parse_strict_fraction(
    text: object,
    name: str,
    *,
    max_digits: int = 18,
) -> tuple[int, int]:
    """Parse a strict integer fraction 'num/den' with digit bounds before int()."""
    require_str(name, "name", non_empty=True)
    require_int(max_digits, "max_digits", min_value=1, max_value=1000)
    s = require_str(text, name, non_empty=True)
    m = _RE_STRICT_FRACTION.fullmatch(s)
    if m is None:
        raise ValueError(f"{name} is not a valid integer fraction: {s!r}")
    num_s, den_s = m.group(1), m.group(2)
    num_digits = num_s[1:] if num_s.startswith("-") else num_s
    if len(num_digits) > max_digits or len(den_s) > max_digits:
        raise ValueError(f"{name} exceeds {max_digits} base-10 digits")
    return int(num_s), int(den_s)


def expect_error(
    exc_types: type[BaseException] | tuple[type[BaseException], ...],
    fn: object,
    *args: object,
    **kwargs: object,
) -> BaseException:
    """Strictly typed negative-test helper asserting fn raises exc_types."""
    if type(exc_types) is tuple:
        if not exc_types:
            raise ValueError("exc_types tuple must be non-empty")
        for et in exc_types:
            if not (isinstance(et, type) and issubclass(et, BaseException)):
                raise TypeError("exc_types entries must be BaseException subclasses")
    elif isinstance(exc_types, type) and issubclass(exc_types, BaseException):
        pass
    else:
        raise TypeError("exc_types must be an exception class or non-empty tuple of them")
    if not callable(fn):
        raise TypeError("fn must be callable")
    try:
        fn(*args, **kwargs)
    except exc_types as exc:
        return exc
    raise RuntimeError(f"Expected {exc_types!r} from {fn!r}, but no exception was raised")


def fold_apfs_name(name: str) -> tuple[str, str]:
    """Return NFC and NFD case-folded forms for APFS spelling-only matching."""
    require_str(name, "name", non_empty=True)
    return (
        unicodedata.normalize("NFC", name).casefold(),
        unicodedata.normalize("NFD", name).casefold(),
    )


def names_are_apfs_aliases(a: str, b: str) -> bool:
    """Return True if a and b match by NFC/NFD case-folded spelling."""
    na_nfc, na_nfd = fold_apfs_name(a)
    nb_nfc, nb_nfd = fold_apfs_name(b)
    return na_nfc == nb_nfc or na_nfd == nb_nfd


def _is_forbidden_control_char(ch: str) -> bool:
    require_str(ch, "ch", min_len=1, max_len=1)
    code = ord(ch)
    if code < 0x20 or code == 0x7F or (0x80 <= code <= 0x9F):
        return True
    if unicodedata.category(ch) in ("Cc", "Zl", "Zp"):
        return True
    return False


def decode_strict_utf8_lf(
    raw: bytes,
    *,
    name: str = "input",
    max_bytes: int = DEFAULT_MAX_FILE_BYTES,
) -> str:
    """Decode strict UTF-8 LF-only bytes (rejecting BOM, CR/CRLF, NUL, U+0085/U+2028/U+2029)."""
    require_str(name, "name", non_empty=True)
    require_int(max_bytes, "max_bytes", min_value=1)
    data = require_bytes(raw, name, max_len=max_bytes)
    if data.startswith(b"\xef\xbb\xbf"):
        raise ValueError(f"{name}: UTF-8 BOM is forbidden")
    if b"\x00" in data:
        raise ValueError(f"{name}: NUL byte is forbidden")
    if b"\r" in data:
        raise ValueError(f"{name}: CR/CRLF line endings are forbidden")
    try:
        text = data.decode("utf-8", errors="strict")
    except UnicodeDecodeError as exc:
        raise ValueError(f"{name}: invalid UTF-8: {exc}") from exc
    for bad in ("\u0085", "\u2028", "\u2029"):
        if bad in text:
            raise ValueError(f"{name}: forbidden Unicode line separator U+{ord(bad):04X}")
    return text


def _check_json_depth_and_values(root: object, max_depth: int) -> None:
    """Iteratively validate JSON nesting depth and finite numeric values."""
    require_int(max_depth, "max_depth", min_value=1, max_value=1024)
    stack: list[tuple[object, int]] = [(root, 0)]
    while stack:
        obj, depth = stack.pop()
        if depth > max_depth:
            raise ValueError(f"JSON nesting depth exceeds {max_depth}")
        t = type(obj)
        if t is dict:
            for k, v in obj.items():
                if type(k) is not str:
                    raise ValueError("JSON object key must be exact str")
                stack.append((v, depth + 1))
        elif t is list:
            for item in obj:
                stack.append((item, depth + 1))
        elif t is float:
            if not math.isfinite(obj):
                raise ValueError("Non-finite float in JSON")
        elif t in (int, bool, str) or obj is None:
            continue
        else:
            raise ValueError(f"Unexpected JSON value type: {t.__name__}")


def _json_parse_int(token: str) -> int:
    return parse_strict_int(token, "json_int", max_digits=30)


def _json_parse_float(token: str) -> float:
    return parse_strict_float(token, "json_float", max_digits=40)


def _json_reject_constant(token: str) -> object:
    raise ValueError(f"Forbidden JSON constant: {token!r}")


def _json_unique_pairs(pairs: list[tuple[str, object]]) -> dict[str, object]:
    require_exact_sequence(pairs, "pairs", container_types=(list, tuple))
    out: dict[str, object] = {}
    for pair in pairs:
        if type(pair) is not tuple or len(pair) != 2:
            raise TypeError("JSON object pair must be an exact 2-tuple")
        k, v = pair
        if type(k) is not str:
            raise ValueError("JSON key must be exact str")
        if k in out:
            raise ValueError(f"Duplicate JSON object key: {k!r}")
        out[k] = v
    return out


def parse_strict_json(
    raw_or_text: bytes | str,
    *,
    name: str = "json",
    max_bytes: int = DEFAULT_MAX_FILE_BYTES,
    max_depth: int = DEFAULT_MAX_JSON_DEPTH,
) -> object:
    """Strictly parse JSON rejecting duplicate keys, NaN/Inf, CR/BOM, and depth/size abuse."""
    require_str(name, "name", non_empty=True)
    require_int(max_bytes, "max_bytes", min_value=1)
    require_int(max_depth, "max_depth", min_value=1, max_value=1024)
    if type(raw_or_text) is bytes:
        text = decode_strict_utf8_lf(raw_or_text, name=name, max_bytes=max_bytes)
    elif type(raw_or_text) is str:
        if len(raw_or_text) > max_bytes:
            raise ValueError(f"{name} length {len(raw_or_text)} > {max_bytes}")
        raw_utf8 = raw_or_text.encode("utf-8")
        text = decode_strict_utf8_lf(raw_utf8, name=name, max_bytes=max_bytes)
    else:
        raise TypeError(f"{name} must be exact bytes or str, got {type(raw_or_text).__name__}")
    try:
        parsed = json.loads(
            text,
            object_pairs_hook=_json_unique_pairs,
            parse_constant=_json_reject_constant,
            parse_int=_json_parse_int,
            parse_float=_json_parse_float,
        )
    except json.JSONDecodeError as exc:
        raise ValueError(f"{name}: invalid JSON: {exc}") from exc
    _check_json_depth_and_values(parsed, max_depth)
    return parsed


def dump_strict_json(obj: object, *, indent: int | None = 2) -> str:
    """Serialize JSON strictly with allow_nan=False."""
    if indent is not None:
        require_int(indent, "indent", min_value=0, max_value=8)
    _check_json_depth_and_values(obj, DEFAULT_MAX_JSON_DEPTH)
    return json.dumps(obj, indent=indent, allow_nan=False)


def _parse_rfc4180_single_line(line: str, *, name: str, line_no: int) -> list[str]:
    """Parse one RFC 4180 CSV line rejecting bare quotes, unclosed quotes, and control chars."""
    require_str(line, "line")
    require_str(name, "name", non_empty=True)
    require_int(line_no, "line_no", min_value=1)
    fields: list[str] = []
    i = 0
    n = len(line)
    while True:
        if i < n and line[i] == '"':
            i += 1
            buf: list[str] = []
            closed = False
            while i < n:
                ch = line[i]
                if ch == '"':
                    if i + 1 < n and line[i + 1] == '"':
                        buf.append('"')
                        i += 2
                        continue
                    i += 1
                    closed = True
                    break
                if _is_forbidden_control_char(ch):
                    raise ValueError(
                        f"{name}:{line_no}: forbidden control character U+{ord(ch):04X}"
                    )
                buf.append(ch)
                i += 1
            if not closed:
                raise ValueError(
                    f"{name}:{line_no}: unclosed quoted field (multiline cells forbidden)"
                )
            fields.append("".join(buf))
            if i == n:
                break
            if line[i] != ",":
                raise ValueError(
                    f"{name}:{line_no}: unexpected character after closing quote: {line[i]!r}"
                )
            i += 1
            if i == n:
                fields.append("")
                break
        else:
            start = i
            while i < n and line[i] != ",":
                ch = line[i]
                if ch == '"':
                    raise ValueError(f"{name}:{line_no}: bare quote in unquoted CSV field")
                if _is_forbidden_control_char(ch):
                    raise ValueError(
                        f"{name}:{line_no}: forbidden control character U+{ord(ch):04X}"
                    )
                i += 1
            fields.append(line[start:i])
            if i == n:
                break
            i += 1
            if i == n:
                fields.append("")
                break
    return fields


def parse_strict_csv(
    raw: bytes,
    *,
    name: str = "csv",
    expected_header: tuple[str, ...],
    line_ending: str = "lf",
    allow_duplicate_rows: bool = False,
    max_bytes: int = DEFAULT_MAX_FILE_BYTES,
    max_rows: int = 100_000,
) -> list[dict[str, str]]:
    """Parse a strict single-line RFC 4180 CSV with exact header, control-char, and duplicate checks."""
    require_str(name, "name", non_empty=True)
    require_str(line_ending, "line_ending", non_empty=True)
    if line_ending not in ("lf", "crlf"):
        raise ValueError("line_ending must be 'lf' or 'crlf'")
    require_bool(allow_duplicate_rows, "allow_duplicate_rows")
    require_int(max_bytes, "max_bytes", min_value=1)
    require_int(max_rows, "max_rows", min_value=1)
    require_exact_sequence(expected_header, "expected_header", container_types=(tuple,), min_len=1)
    seen_hdr: set[str] = set()
    for col in expected_header:
        require_str(col, "expected_header entry", non_empty=True)
        if col in seen_hdr:
            raise ValueError(f"Duplicate column in expected_header: {col!r}")
        seen_hdr.add(col)

    data = require_bytes(raw, name, min_len=1, max_len=max_bytes)
    if data.startswith(b"\xef\xbb\xbf"):
        raise ValueError(f"{name}: UTF-8 BOM is forbidden")
    if b"\x00" in data:
        raise ValueError(f"{name}: NUL byte is forbidden")
    try:
        text = data.decode("utf-8", errors="strict")
    except UnicodeDecodeError as exc:
        raise ValueError(f"{name}: invalid UTF-8: {exc}") from exc
    for bad in ("\u0085", "\u2028", "\u2029"):
        if bad in text:
            raise ValueError(f"{name}: forbidden Unicode line separator U+{ord(bad):04X}")

    if line_ending == "lf":
        if "\r" in text:
            raise ValueError(f"{name}: CR/CRLF forbidden in LF-only CSV")
        if not text.endswith("\n"):
            raise ValueError(f"{name}: CSV must end with LF")
        lines = text[:-1].split("\n")
    else:
        if not text.endswith("\r\n"):
            raise ValueError(f"{name}: CRLF CSV must end with CRLF")
        lines = text[:-2].split("\r\n")
        for idx, ln in enumerate(lines, start=1):
            if "\r" in ln or "\n" in ln:
                raise ValueError(f"{name}:{idx}: bare CR or LF inside CRLF CSV")

    if not lines or not lines[0]:
        raise ValueError(f"{name}: empty CSV header")
    if len(lines) - 1 > max_rows:
        raise ValueError(f"{name}: row count exceeds {max_rows}")

    header = tuple(_parse_rfc4180_single_line(lines[0], name=name, line_no=1))
    if header != expected_header:
        raise ValueError(f"{name}: header mismatch: got {header!r}, expected {expected_header!r}")

    ncols = len(expected_header)
    rows: list[dict[str, str]] = []
    seen_rows: set[tuple[str, ...]] = set()
    for line_no, ln in enumerate(lines[1:], start=2):
        if ln == "":
            raise ValueError(f"{name}:{line_no}: empty line in CSV")
        fields = _parse_rfc4180_single_line(ln, name=name, line_no=line_no)
        if len(fields) != ncols:
            raise ValueError(
                f"{name}:{line_no}: expected {ncols} columns, got {len(fields)}"
            )
        row_key = tuple(fields)
        if not allow_duplicate_rows and row_key in seen_rows:
            raise ValueError(f"{name}:{line_no}: duplicate CSV row detected")
        seen_rows.add(row_key)
        rows.append(dict(zip(expected_header, fields)))
    return rows


def _is_git_component(comp: str) -> bool:
    nfc, nfd = fold_apfs_name(comp)
    return nfc == ".git" or nfd == ".git"


def _resolve_abs_components(
    components: list[str],
    *,
    allow_nonexistent_leaf: bool,
    allow_git_leaf: bool,
) -> str:
    """Walk absolute POSIX path components via lstat, rejecting symlinks and bad hops."""
    require_exact_sequence(components, "components", container_types=(list,))
    for idx_c, item_c in enumerate(components):
        require_str(item_c, f"components[{idx_c}]")
    require_bool(allow_nonexistent_leaf, "allow_nonexistent_leaf")
    require_bool(allow_git_leaf, "allow_git_leaf")
    current = "/"
    total = len(components)
    for idx, comp in enumerate(components):
        is_last = idx == total - 1
        if comp == "":
            raise ValueError("Empty path component (double slash) is forbidden")
        if comp == ".":
            raise ValueError("Dot path component '.' is forbidden")
        for ch in comp:
            if _is_forbidden_control_char(ch):
                raise ValueError(f"Control character U+{ord(ch):04X} forbidden in path")
        if _is_git_component(comp) and not (allow_git_leaf and is_last):
            raise ValueError(f"Path component {comp!r} referencing .git is forbidden")
        if comp == "..":
            if current == "/":
                raise ValueError("Cannot traverse above filesystem root")
            st_cur = os.lstat(current)
            if not stat.S_ISDIR(st_cur.st_mode):
                raise ValueError("Cannot apply '..' to non-directory")
            current = os.path.dirname(current) or "/"
            continue

        candidate = f"/{comp}" if current == "/" else f"{current}/{comp}"
        try:
            st = os.lstat(candidate)
        except FileNotFoundError:
            if is_last and allow_nonexistent_leaf:
                current = candidate
                continue
            raise ValueError(f"Missing path component: {candidate!r}")

        if stat.S_ISLNK(st.st_mode):
            if current == "/" and comp in _MACOS_LEADING_SYMLINKS:
                target = os.readlink(candidate)
                if target in (f"private/{comp}", f"/private/{comp}"):
                    priv = f"/private/{comp}"
                    st_priv = os.lstat(priv)
                    if stat.S_ISDIR(st_priv.st_mode) and not stat.S_ISLNK(st_priv.st_mode):
                        current = priv
                        continue
            raise ValueError(f"Symlink component is forbidden: {candidate!r}")

        if not is_last and not stat.S_ISDIR(st.st_mode):
            raise ValueError(f"Non-directory intermediate path component: {candidate!r}")
        current = candidate
    return current


def resolve_safe_posix_path(
    raw_path: object,
    *,
    base_dir: str | None = None,
    allow_nonexistent_leaf: bool = False,
) -> Path:
    """Resolve a raw POSIX path component-by-component without lexical '..' collapse.
    Rejects trailing '/', '/.', '//', 'file/../', 'sym/../', symlinks, and '.git'/'.GIT'
    components (allowing only macOS leading /tmp, /var, /etc OS symlinks)."""
    require_bool(allow_nonexistent_leaf, "allow_nonexistent_leaf")
    base_str: str | None = None
    if base_dir is not None:
        base_str = require_str(base_dir, "base_dir", non_empty=True)
        if not base_str.startswith("/"):
            raise ValueError("base_dir must be an absolute POSIX path")
    if type(raw_path) is str:
        raw_str = raw_path
    elif isinstance(raw_path, Path) and type(raw_path) in (Path, type(Path("/"))):
        raw_str = os.fspath(raw_path)
    else:
        raise TypeError(f"raw_path must be exact str or Path, got {type(raw_path).__name__}")

    if not raw_str:
        raise ValueError("Path must be non-empty")
    if "\x00" in raw_str:
        raise ValueError("NUL byte forbidden in path")
    if raw_str != "/" and raw_str.endswith("/"):
        raise ValueError(f"Trailing slash is forbidden in path: {raw_str!r}")
    if "//" in raw_str:
        raise ValueError(f"Double slash is forbidden in path: {raw_str!r}")

    if raw_str.startswith("/"):
        if raw_str == "/":
            return Path("/")
        comps = raw_str[1:].split("/")
        resolved = _resolve_abs_components(
            comps,
            allow_nonexistent_leaf=allow_nonexistent_leaf,
            allow_git_leaf=False,
        )
        return Path(resolved)

    if base_str is not None:
        resolved_base = resolve_safe_posix_path(base_str, allow_nonexistent_leaf=False)
    else:
        resolved_base = resolve_safe_posix_path(os.getcwd(), allow_nonexistent_leaf=False)

    base_comps = [] if str(resolved_base) == "/" else str(resolved_base)[1:].split("/")
    rel_comps = raw_str.split("/")
    resolved = _resolve_abs_components(
        base_comps + rel_comps,
        allow_nonexistent_leaf=allow_nonexistent_leaf,
        allow_git_leaf=False,
    )
    return Path(resolved)


def read_regular_file_bytes(
    path: object,
    *,
    max_bytes: int = DEFAULT_MAX_FILE_BYTES,
    bytes_cache: dict[str, bytes] | None = None,
    cache_key: str | None = None,
) -> bytes:
    """Non-blocking regular-file read with lstat + O_NOFOLLOW|O_NONBLOCK + fstat (dev, ino) check."""
    require_int(max_bytes, "max_bytes", min_value=1)
    if bytes_cache is not None:
        require_exact_dict(bytes_cache, "bytes_cache")
    if cache_key is not None:
        require_str(cache_key, "cache_key", non_empty=True)

    resolved = resolve_safe_posix_path(path, allow_nonexistent_leaf=False)
    path_str = str(resolved)
    key = cache_key if cache_key is not None else path_str
    if bytes_cache is not None and key in bytes_cache:
        cached = bytes_cache[key]
        return require_bytes(cached, "cached file bytes", max_len=max_bytes)

    st_l = os.lstat(path_str)
    if not stat.S_ISREG(st_l.st_mode):
        raise ValueError(f"Refusing to read non-regular file: {path_str!r}")
    if st_l.st_size > max_bytes:
        raise ValueError(f"File exceeds max_bytes ({st_l.st_size} > {max_bytes}): {path_str!r}")

    flags = (
        os.O_RDONLY
        | getattr(os, "O_NOFOLLOW", 0)
        | getattr(os, "O_NONBLOCK", 0)
        | getattr(os, "O_CLOEXEC", 0)
    )
    fd = os.open(path_str, flags)
    try:
        st_f = os.fstat(fd)
        if not stat.S_ISREG(st_f.st_mode):
            raise ValueError(f"Opened descriptor is not a regular file: {path_str!r}")
        if (st_f.st_dev, st_f.st_ino) != (st_l.st_dev, st_l.st_ino):
            raise ValueError(f"File identity changed between lstat and open: {path_str!r}")
        if st_f.st_size > max_bytes:
            raise ValueError(f"File exceeds max_bytes ({st_f.st_size} > {max_bytes}): {path_str!r}")

        chunks: list[bytes] = []
        total = 0
        while True:
            chunk = os.read(fd, min(65536, max_bytes + 1 - total))
            if not chunk:
                break
            total += len(chunk)
            if total > max_bytes:
                raise ValueError(f"File grew past max_bytes ({max_bytes}): {path_str!r}")
            chunks.append(chunk)
        data = b"".join(chunks)
    finally:
        os.close(fd)

    if bytes_cache is not None:
        bytes_cache[key] = data
    return data


def _validate_png_latin1_keyword(raw_name: bytes) -> None:
    require_bytes(raw_name, "keyword", min_len=1, max_len=79)
    if raw_name[0] == 0x20 or raw_name[-1] == 0x20:
        raise ValueError("PNG keyword cannot have leading or trailing space")
    if b"  " in raw_name:
        raise ValueError("PNG keyword cannot contain consecutive spaces")
    for b in raw_name:
        if not ((0x20 <= b <= 0x7E) or (0xA1 <= b <= 0xFF)):
            raise ValueError(f"Invalid PNG Latin-1 keyword byte: 0x{b:02x}")


def _decompress_zlib_bounded(
    payload: bytes,
    *,
    max_output: int,
    name: str,
    exact_size: int | None = None,
) -> bytes:
    require_bytes(payload, name, min_len=2)
    require_int(max_output, "max_output", min_value=1)
    require_str(name, "name", non_empty=True)
    if exact_size is not None:
        require_int(exact_size, "exact_size", min_value=0, max_value=max_output)

    decomp = zlib.decompressobj()
    out_chunks: list[bytes] = []
    total = 0
    limit = exact_size if exact_size is not None else max_output
    try:
        pos = 0
        step = 65536
        while pos < len(payload):
            piece = payload[pos : pos + step]
            pos += step
            chunk = decomp.decompress(piece, limit + 1 - total)
            total += len(chunk)
            if total > limit:
                raise ValueError(f"{name}: decompressed stream exceeds bound ({limit} bytes)")
            if chunk:
                out_chunks.append(chunk)
            if decomp.unconsumed_tail:
                raise ValueError(f"{name}: decompressed stream exceeds bound ({limit} bytes)")
            if decomp.eof:
                if pos < len(payload) or decomp.unused_data:
                    raise ValueError(f"{name}: trailing bytes after zlib stream")
                break
        tail = decomp.flush(limit + 1 - total)
        total += len(tail)
        if total > limit:
            raise ValueError(f"{name}: decompressed stream exceeds bound ({limit} bytes)")
        if tail:
            out_chunks.append(tail)
    except zlib.error as exc:
        raise ValueError(f"{name}: zlib decompression failed: {exc}") from exc

    if not decomp.eof:
        raise ValueError(f"{name}: truncated zlib stream")
    if decomp.unused_data:
        raise ValueError(f"{name}: trailing bytes after zlib stream")
    result = b"".join(out_chunks)
    if exact_size is not None and len(result) != exact_size:
        raise ValueError(
            f"{name}: decompressed size {len(result)} != expected {exact_size}"
        )
    return result


def _validate_icc_profile(icc: bytes, color_type: int) -> None:
    """Validate decompressed ICC profile header, alignment, zero padding, color space, PCS, and tag table."""
    require_bytes(icc, "icc_profile", min_len=132, max_len=DEFAULT_MAX_ICC_BYTES)
    require_int(color_type, "color_type", min_value=0, max_value=6)
    if len(icc) % 4 != 0:
        raise ValueError(f"iCCP profile length {len(icc)} is not 4-byte aligned")
    declared_size = struct.unpack(">I", icc[0:4])[0]
    if declared_size != len(icc):
        raise ValueError(
            f"iCCP profile size header {declared_size} != decompressed length {len(icc)}"
        )
    if icc[36:40] != b"acsp":
        raise ValueError("iCCP profile missing 'acsp' signature")
    color_space = icc[16:20]
    if color_type in (0, 4):
        if color_space != b"GRAY":
            raise ValueError(
                f"iCCP color space {color_space!r} incompatible with grayscale color_type {color_type}"
            )
    else:
        if color_space != b"RGB ":
            raise ValueError(
                f"iCCP color space {color_space!r} incompatible with RGB/indexed color_type {color_type}"
            )
    pcs = icc[20:24]
    if pcs not in (b"XYZ ", b"Lab "):
        raise ValueError(f"iCCP invalid PCS {pcs!r}; expected b'XYZ ' or b'Lab '")

    tag_count = struct.unpack(">I", icc[128:132])[0]
    if tag_count > 4096:
        raise ValueError(f"iCCP tag count {tag_count} exceeds limit")
    tag_table_end = 132 + tag_count * 12
    if tag_table_end > len(icc):
        raise ValueError("iCCP tag table extends beyond profile end")
    seen_tag_sigs: set[bytes] = set()
    covered = bytearray(len(icc))
    for idx in range(tag_count):
        base = 132 + idx * 12
        tag_sig = icc[base : base + 4]
        if any(b < 0x20 or b > 0x7E for b in tag_sig):
            raise ValueError(f"iCCP tag {idx} has non-ASCII signature {tag_sig!r}")
        if tag_sig in seen_tag_sigs:
            raise ValueError(f"iCCP duplicate tag signature {tag_sig!r}")
        seen_tag_sigs.add(tag_sig)
        tag_offset, tag_size = struct.unpack(">II", icc[base + 4 : base + 12])
        if tag_offset % 4 != 0:
            raise ValueError(f"iCCP tag {idx} offset {tag_offset} is not 4-byte aligned")
        if tag_size < 8:
            raise ValueError(f"iCCP tag {idx} size {tag_size} < 8")
        if tag_offset < tag_table_end or tag_offset + tag_size > len(icc):
            raise ValueError(
                f"iCCP tag {idx} range [{tag_offset}, {tag_offset + tag_size}) out of bounds"
            )
        pad_len = (-tag_size) % 4
        if pad_len:
            pad_slice = icc[tag_offset + tag_size : tag_offset + tag_size + pad_len]
            if any(b != 0 for b in pad_slice):
                raise ValueError(
                    f"iCCP tag {idx} has non-zero 4-byte alignment padding at offset {tag_offset + tag_size}"
                )
        covered[tag_offset : tag_offset + tag_size] = b"\x01" * tag_size

    for pos_idx in range(tag_table_end, len(icc)):
        if covered[pos_idx] == 0 and icc[pos_idx] != 0:
            raise ValueError(
                f"iCCP profile contains non-zero unreferenced padding byte at offset {pos_idx}"
            )


def _is_valid_calendar_date(year: int, month: int, day: int) -> bool:
    require_int(year, "year", min_value=0, max_value=65535)
    require_int(month, "month", min_value=0, max_value=255)
    require_int(day, "day", min_value=0, max_value=255)
    if month < 1 or month > 12 or day < 1:
        return False
    if month in (1, 3, 5, 7, 8, 10, 12):
        max_day = 31
    elif month in (4, 6, 9, 11):
        max_day = 30
    else:
        leap = (year % 4 == 0) and (year % 100 != 0 or year % 400 == 0)
        max_day = 29 if leap else 28
    return day <= max_day


def _paeth_predictor(a: int, b: int, c: int) -> int:
    require_int(a, "a", min_value=0, max_value=255)
    require_int(b, "b", min_value=0, max_value=255)
    require_int(c, "c", min_value=0, max_value=255)
    p = a + b - c
    pa = abs(p - a)
    pb = abs(p - b)
    pc = abs(p - c)
    if pa <= pb and pa <= pc:
        return a
    if pb <= pc:
        return b
    return c


def _unfilter_scanline(
    filter_type: int,
    scanline: bytes,
    prev_scanline: bytes,
    bpp: int,
) -> bytes:
    """Unfilter one PNG scanline using strict exact bytes inputs."""
    require_int(filter_type, "filter_type", min_value=0, max_value=4)
    require_bytes(scanline, "scanline", min_len=1)
    require_bytes(prev_scanline, "prev_scanline", min_len=1)
    require_int(bpp, "bpp", min_value=1, max_value=8)
    n = len(scanline)
    if len(prev_scanline) != n:
        raise ValueError("scanline and prev_scanline lengths must match")
    if filter_type == 0:
        return scanline

    out = bytearray(n)
    if filter_type == 1:
        for i in range(n):
            a = out[i - bpp] if i >= bpp else 0
            out[i] = (scanline[i] + a) & 0xFF
    elif filter_type == 2:
        for i in range(n):
            out[i] = (scanline[i] + prev_scanline[i]) & 0xFF
    elif filter_type == 3:
        for i in range(n):
            a = out[i - bpp] if i >= bpp else 0
            b = prev_scanline[i]
            out[i] = (scanline[i] + ((a + b) >> 1)) & 0xFF
    else:
        for i in range(n):
            a = out[i - bpp] if i >= bpp else 0
            b = prev_scanline[i]
            c = prev_scanline[i - bpp] if i >= bpp else 0
            out[i] = (scanline[i] + _paeth_predictor(a, b, c)) & 0xFF
    return bytes(out)


def _check_indexed_scanline_bounds(
    recon: bytes,
    pixel_width: int,
    bit_depth: int,
    palette_entries: int,
    used_indices: set[int] | None = None,
) -> None:
    """Verify every decoded palette index in an indexed scanline is < palette_entries."""
    require_bytes(recon, "recon", min_len=1)
    require_int(pixel_width, "pixel_width", min_value=1)
    require_int(bit_depth, "bit_depth", min_value=1, max_value=8)
    require_int(palette_entries, "palette_entries", min_value=1, max_value=256)
    if used_indices is not None and type(used_indices) is not set:
        raise TypeError("used_indices must be exact set or None")
    if bit_depth == 8:
        if max(recon) >= palette_entries:
            raise ValueError(
                f"Indexed PNG pixel index {max(recon)} >= palette entries {palette_entries}"
            )
        if used_indices is not None:
            used_indices.update(recon[:pixel_width])
        return
    if bit_depth == 4:
        px = 0
        for byte_val in recon:
            hi = byte_val >> 4
            if hi >= palette_entries:
                raise ValueError(
                    f"Indexed PNG 4-bit pixel index {hi} >= palette entries {palette_entries}"
                )
            if used_indices is not None:
                used_indices.add(hi)
            px += 1
            if px >= pixel_width:
                break
            lo = byte_val & 0x0F
            if lo >= palette_entries:
                raise ValueError(
                    f"Indexed PNG 4-bit pixel index {lo} >= palette entries {palette_entries}"
                )
            if used_indices is not None:
                used_indices.add(lo)
            px += 1
            if px >= pixel_width:
                break
        return
    if bit_depth == 2:
        px = 0
        for byte_val in recon:
            for shift in (6, 4, 2, 0):
                idx = (byte_val >> shift) & 0x03
                if idx >= palette_entries:
                    raise ValueError(
                        f"Indexed PNG 2-bit pixel index {idx} >= palette entries {palette_entries}"
                    )
                if used_indices is not None:
                    used_indices.add(idx)
                px += 1
                if px >= pixel_width:
                    return
        return
    if bit_depth == 1:
        px = 0
        for byte_val in recon:
            for shift in (7, 6, 5, 4, 3, 2, 1, 0):
                idx = (byte_val >> shift) & 0x01
                if idx >= palette_entries:
                    raise ValueError(
                        f"Indexed PNG 1-bit pixel index {idx} >= palette entries {palette_entries}"
                    )
                if used_indices is not None:
                    used_indices.add(idx)
                px += 1
                if px >= pixel_width:
                    return
        return
    raise ValueError(f"Invalid indexed PNG bit depth: {bit_depth}")


def validate_png_bytes(
    data: bytes,
    *,
    name: str = "png",
    max_bytes: int = DEFAULT_MAX_FILE_BYTES,
    max_pixels: int = DEFAULT_MAX_PNG_PIXELS,
    max_decompressed: int = DEFAULT_MAX_PNG_DECOMPRESSED,
) -> dict[str, int]:
    """Validate PNG bytes strictly against W3C PNG 3rd Edition including scanline
    unfiltering and indexed palette-index bounds across bit depths 1/2/4/8 and Adam7."""
    require_str(name, "name", non_empty=True)
    require_int(max_bytes, "max_bytes", min_value=57)
    require_int(max_pixels, "max_pixels", min_value=1)
    require_int(max_decompressed, "max_decompressed", min_value=1)
    raw = require_bytes(data, name, min_len=57, max_len=max_bytes)

    if raw[:8] != PNG_SIGNATURE:
        raise ValueError(f"{name}: invalid PNG signature")

    pos = 8
    total_len = len(raw)
    width = 0
    height = 0
    bit_depth = 0
    color_type = 0
    interlace = 0
    seen_ihdr = False
    seen_plte = False
    palette_entries = 0
    seen_idat = False
    idat_closed = False
    seen_iend = False
    seen_unique: set[bytes] = set()
    idat_parts: list[bytes] = []
    gama_val: int | None = None
    chrm_vals: tuple[int, ...] | None = None
    hist_counts: tuple[int, ...] | None = None

    while pos < total_len:
        if seen_iend:
            raise ValueError(f"{name}: trailing bytes after IEND")
        if pos + 12 > total_len:
            raise ValueError(f"{name}: truncated PNG chunk header")
        chunk_len = struct.unpack(">I", raw[pos : pos + 4])[0]
        if chunk_len > PNG_MAX_UINT31:
            raise ValueError(f"{name}: chunk length {chunk_len} exceeds 2^31 - 1")
        chunk_end = pos + 12 + chunk_len
        if chunk_end > total_len:
            raise ValueError(f"{name}: truncated PNG chunk payload")
        ctype = raw[pos + 4 : pos + 8]
        for b in ctype:
            if not ((65 <= b <= 90) or (97 <= b <= 122)):
                raise ValueError(f"{name}: invalid non-ASCII chunk type {ctype!r}")
        if (ctype[2] & 0x20) != 0:
            raise ValueError(
                f"{name}: invalid chunk type {ctype!r}: reserved bit (byte 2) must be uppercase"
            )
        cdata = raw[pos + 8 : pos + 8 + chunk_len]
        expected_crc = struct.unpack(">I", raw[pos + 8 + chunk_len : chunk_end])[0]
        actual_crc = zlib.crc32(raw[pos + 4 : pos + 8 + chunk_len]) & 0xFFFFFFFF
        if actual_crc != expected_crc:
            raise ValueError(
                f"{name}: CRC32 mismatch in {ctype.decode('ascii')} chunk"
            )
        pos = chunk_end

        if not seen_ihdr:
            if ctype != b"IHDR":
                raise ValueError(f"{name}: first chunk must be IHDR, got {ctype!r}")
            if chunk_len != 13:
                raise ValueError(f"{name}: IHDR length must be 13, got {chunk_len}")
            width, height, bit_depth, color_type, comp, filt, interlace = struct.unpack(
                ">IIBBBBB", cdata
            )
            if width < 1 or width > PNG_MAX_UINT31 or height < 1 or height > PNG_MAX_UINT31:
                raise ValueError(f"{name}: invalid IHDR dimensions {width}x{height}")
            if width * height > max_pixels:
                raise ValueError(
                    f"{name}: pixel count {width * height} exceeds {max_pixels}"
                )
            if color_type not in _PNG_VALID_BIT_DEPTHS:
                raise ValueError(f"{name}: invalid PNG color_type {color_type}")
            if bit_depth not in _PNG_VALID_BIT_DEPTHS[color_type]:
                raise ValueError(
                    f"{name}: invalid bit_depth {bit_depth} for color_type {color_type}"
                )
            if comp != 0:
                raise ValueError(f"{name}: invalid compression method {comp}")
            if filt != 0:
                raise ValueError(f"{name}: invalid filter method {filt}")
            if interlace not in (0, 1):
                raise ValueError(f"{name}: invalid interlace method {interlace}")
            seen_ihdr = True
            continue

        if ctype == b"IHDR":
            raise ValueError(f"{name}: duplicate IHDR chunk")

        is_critical = (ctype[0] & 0x20) == 0
        if is_critical and ctype not in _PNG_CRITICAL_CHUNKS:
            raise ValueError(f"{name}: unknown critical chunk {ctype.decode('ascii')!r}")

        if ctype == b"IDAT":
            if idat_closed:
                raise ValueError(f"{name}: non-consecutive IDAT chunks")
            seen_idat = True
            idat_parts.append(cdata)
            continue

        if seen_idat:
            idat_closed = True

        if ctype == b"IEND":
            if chunk_len != 0:
                raise ValueError(f"{name}: IEND chunk must have length 0")
            seen_iend = True
            continue

        if ctype == b"PLTE":
            if seen_plte:
                raise ValueError(f"{name}: duplicate PLTE chunk")
            if seen_idat:
                raise ValueError(f"{name}: PLTE after IDAT")
            if color_type in (0, 4):
                raise ValueError(f"{name}: PLTE forbidden for color_type {color_type}")
            if (
                b"tRNS" in seen_unique
                or b"bKGD" in seen_unique
                or b"hIST" in seen_unique
            ):
                raise ValueError(f"{name}: PLTE must precede tRNS, bKGD, and hIST")
            if chunk_len == 0 or chunk_len % 3 != 0:
                raise ValueError(f"{name}: invalid PLTE length {chunk_len}")
            palette_entries = chunk_len // 3
            if palette_entries > 256:
                raise ValueError(f"{name}: PLTE entries {palette_entries} > 256")
            if color_type == 3 and palette_entries > (1 << bit_depth):
                raise ValueError(
                    f"{name}: PLTE entries {palette_entries} > 2^{bit_depth}"
                )
            seen_plte = True
            continue

        if ctype == b"gAMA":
            if ctype in seen_unique or seen_plte or seen_idat:
                raise ValueError(f"{name}: invalid gAMA placement or duplicate")
            if chunk_len != 4:
                raise ValueError(f"{name}: gAMA length must be 4")
            gamma = struct.unpack(">I", cdata)[0]
            if gamma < 1 or gamma > PNG_MAX_UINT31:
                raise ValueError(f"{name}: gAMA value {gamma} out of range 1..2^31-1")
            gama_val = gamma
            seen_unique.add(ctype)
            continue

        if ctype == b"sRGB":
            if ctype in seen_unique or seen_plte or seen_idat:
                raise ValueError(f"{name}: invalid sRGB placement or duplicate")
            if b"iCCP" in seen_unique:
                raise ValueError(f"{name}: sRGB and iCCP are mutually exclusive")
            if chunk_len != 1 or cdata[0] > 3:
                raise ValueError(f"{name}: invalid sRGB chunk")
            seen_unique.add(ctype)
            continue

        if ctype == b"cHRM":
            if ctype in seen_unique or seen_plte or seen_idat:
                raise ValueError(f"{name}: invalid cHRM placement or duplicate")
            if chunk_len != 32:
                raise ValueError(f"{name}: cHRM length must be 32")
            vals = struct.unpack(">8I", cdata)
            for v in vals:
                if v > PNG_MAX_UINT31:
                    raise ValueError(f"{name}: cHRM coordinate {v} > 2^31-1")
            chrm_vals = vals
            seen_unique.add(ctype)
            continue

        if ctype == b"cICP":
            if ctype in seen_unique or seen_plte or seen_idat:
                raise ValueError(f"{name}: invalid cICP placement or duplicate")
            if chunk_len != 4:
                raise ValueError(f"{name}: cICP length must be 4")
            if cdata[2] != 0:
                raise ValueError(f"{name}: cICP matrix coefficients must be 0")
            if cdata[3] not in (0, 1):
                raise ValueError(f"{name}: cICP video full range flag must be 0 or 1")
            seen_unique.add(ctype)
            continue

        if ctype == b"mDCV":
            if ctype in seen_unique or seen_plte or seen_idat:
                raise ValueError(f"{name}: invalid mDCV placement or duplicate")
            if chunk_len != 24:
                raise ValueError(f"{name}: mDCV length must be 24")
            mdcv_vals = struct.unpack(">8HII", cdata)
            if any(c > 50000 for c in mdcv_vals[:8]):
                raise ValueError(f"{name}: mDCV chromaticity coordinate exceeds 50000")
            if mdcv_vals[9] > mdcv_vals[8]:
                raise ValueError(f"{name}: mDCV min luminance exceeds max luminance")
            seen_unique.add(ctype)
            continue

        if ctype == b"cLLI":
            if ctype in seen_unique or seen_plte or seen_idat:
                raise ValueError(f"{name}: invalid cLLI placement or duplicate")
            if chunk_len != 8:
                raise ValueError(f"{name}: cLLI length must be 8")
            seen_unique.add(ctype)
            continue

        if ctype == b"iCCP":
            if ctype in seen_unique or seen_plte or seen_idat:
                raise ValueError(f"{name}: invalid iCCP placement or duplicate")
            if b"sRGB" in seen_unique:
                raise ValueError(f"{name}: iCCP and sRGB are mutually exclusive")
            sep = cdata.find(b"\x00")
            if sep < 1 or sep > 79 or sep + 2 >= chunk_len:
                raise ValueError(f"{name}: malformed iCCP header")
            _validate_png_latin1_keyword(cdata[:sep])
            if cdata[sep + 1] != 0:
                raise ValueError(f"{name}: iCCP compression method must be 0")
            icc_bytes = _decompress_zlib_bounded(
                cdata[sep + 2 :],
                max_output=DEFAULT_MAX_ICC_BYTES,
                name=f"{name}:iCCP",
            )
            _validate_icc_profile(icc_bytes, color_type)
            seen_unique.add(ctype)
            continue

        if ctype == b"sBIT":
            if ctype in seen_unique or seen_plte or seen_idat:
                raise ValueError(f"{name}: invalid sBIT placement or duplicate")
            expected_sbit_len = {0: 1, 2: 3, 3: 3, 4: 2, 6: 4}[color_type]
            max_sig_bits = 8 if color_type == 3 else bit_depth
            if chunk_len != expected_sbit_len:
                raise ValueError(f"{name}: sBIT length must be {expected_sbit_len}")
            for sb in cdata:
                if sb < 1 or sb > max_sig_bits:
                    raise ValueError(f"{name}: sBIT sample {sb} outside 1..{max_sig_bits}")
            seen_unique.add(ctype)
            continue

        if ctype == b"pHYs":
            if ctype in seen_unique or seen_idat:
                raise ValueError(f"{name}: invalid pHYs placement or duplicate")
            if chunk_len != 9:
                raise ValueError(f"{name}: pHYs length must be 9")
            ppux, ppuy, unit = struct.unpack(">IIB", cdata)
            if ppux > PNG_MAX_UINT31 or ppuy > PNG_MAX_UINT31:
                raise ValueError(f"{name}: pHYs pixels-per-unit exceeds 2^31-1")
            if unit not in (0, 1):
                raise ValueError(f"{name}: pHYs unit specifier {unit} not in (0, 1)")
            seen_unique.add(ctype)
            continue

        if ctype == b"tRNS":
            if ctype in seen_unique or seen_idat:
                raise ValueError(f"{name}: invalid tRNS placement or duplicate")
            if color_type in (4, 6):
                raise ValueError(f"{name}: tRNS forbidden for color_type {color_type}")
            if color_type == 0:
                if chunk_len != 2:
                    raise ValueError(f"{name}: grayscale tRNS length must be 2")
                gray = struct.unpack(">H", cdata)[0]
                if gray >= (1 << bit_depth):
                    raise ValueError(f"{name}: grayscale tRNS value {gray} out of range")
            elif color_type == 2:
                if chunk_len != 6:
                    raise ValueError(f"{name}: RGB tRNS length must be 6")
                limit = 1 << bit_depth
                for sample in struct.unpack(">3H", cdata):
                    if sample >= limit:
                        raise ValueError(f"{name}: RGB tRNS sample {sample} out of range")
            else:
                if not seen_plte:
                    raise ValueError(f"{name}: indexed tRNS must follow PLTE")
                if chunk_len < 1 or chunk_len > palette_entries:
                    raise ValueError(
                        f"{name}: indexed tRNS length {chunk_len} outside 1..{palette_entries}"
                    )
            seen_unique.add(ctype)
            continue

        if ctype == b"bKGD":
            if ctype in seen_unique or seen_idat:
                raise ValueError(f"{name}: invalid bKGD placement or duplicate")
            if color_type == 3:
                if not seen_plte:
                    raise ValueError(f"{name}: indexed bKGD must follow PLTE")
                if chunk_len != 1 or cdata[0] >= palette_entries:
                    raise ValueError(f"{name}: indexed bKGD out of palette bounds")
            elif color_type in (0, 4):
                if chunk_len != 2:
                    raise ValueError(f"{name}: grayscale bKGD length must be 2")
                gray = struct.unpack(">H", cdata)[0]
                if gray >= (1 << bit_depth):
                    raise ValueError(f"{name}: grayscale bKGD value {gray} out of range")
            else:
                if chunk_len != 6:
                    raise ValueError(f"{name}: RGB bKGD length must be 6")
                limit = 1 << bit_depth
                for sample in struct.unpack(">3H", cdata):
                    if sample >= limit:
                        raise ValueError(f"{name}: RGB bKGD sample {sample} out of range")
            seen_unique.add(ctype)
            continue

        if ctype == b"hIST":
            if ctype in seen_unique or seen_idat or not seen_plte:
                raise ValueError(f"{name}: hIST must appear once after PLTE and before IDAT")
            if chunk_len != 2 * palette_entries:
                raise ValueError(
                    f"{name}: hIST length {chunk_len} != 2 * palette_entries ({2 * palette_entries})"
                )
            hist_counts = struct.unpack(f">{palette_entries}H", cdata)
            seen_unique.add(ctype)
            continue

        if ctype == b"tIME":
            if ctype in seen_unique:
                raise ValueError(f"{name}: duplicate tIME chunk")
            if chunk_len != 7:
                raise ValueError(f"{name}: tIME length must be 7")
            yr, mo, dy, hr, mn, sc = struct.unpack(">HBBBBB", cdata)
            if not _is_valid_calendar_date(yr, mo, dy):
                raise ValueError(f"{name}: invalid tIME date {yr:04d}-{mo:02d}-{dy:02d}")
            if hr > 23 or mn > 59 or sc > 60:
                raise ValueError(f"{name}: invalid tIME clock {hr:02d}:{mn:02d}:{sc:02d}")
            seen_unique.add(ctype)
            continue

    if not seen_ihdr or not seen_idat or not seen_iend:
        raise ValueError(f"{name}: PNG missing required IHDR/IDAT/IEND chunk")
    if color_type == 3 and not seen_plte:
        raise ValueError(f"{name}: indexed PNG missing required PLTE chunk")
    if b"sRGB" in seen_unique:
        if gama_val is not None and gama_val != _SRGB_GAMA:
            raise ValueError(
                f"{name}: sRGB chunk conflicts with gAMA={gama_val} (expected {_SRGB_GAMA})"
            )
        if chrm_vals is not None and chrm_vals != _SRGB_CHRM:
            raise ValueError(
                f"{name}: sRGB chunk conflicts with cHRM={chrm_vals} (expected {_SRGB_CHRM})"
            )
    if b"mDCV" in seen_unique and b"cICP" not in seen_unique:
        raise ValueError(f"{name}: mDCV chunk requires cICP chunk to be present")

    spp = _PNG_SAMPLES_PER_PIXEL[color_type]
    bits_per_pixel = spp * bit_depth
    bpp = max(1, (bits_per_pixel + 7) // 8)

    if interlace == 0:
        passes = ((width, height),)
    else:
        pass_list: list[tuple[int, int]] = []
        for x0, y0, dx, dy in _ADAM7_PASSES:
            pw = (width - x0 + dx - 1) // dx if width > x0 else 0
            ph = (height - y0 + dy - 1) // dy if height > y0 else 0
            if pw > 0 and ph > 0:
                pass_list.append((pw, ph))
        passes = tuple(pass_list)

    expected_raw_len = 0
    pass_layouts: list[tuple[int, int, int]] = []
    for pw, ph in passes:
        row_bytes = (pw * bits_per_pixel + 7) // 8
        pass_layouts.append((pw, ph, row_bytes))
        expected_raw_len += ph * (1 + row_bytes)

    if expected_raw_len > max_decompressed:
        raise ValueError(
            f"{name}: expected decompressed size {expected_raw_len} exceeds {max_decompressed}"
        )

    idat_stream = b"".join(idat_parts)
    raw_scanlines = _decompress_zlib_bounded(
        idat_stream,
        max_output=max_decompressed,
        name=f"{name}:IDAT",
        exact_size=expected_raw_len,
    )

    offset = 0
    used_palette_indices: set[int] = set()
    track_hist = color_type == 3 and hist_counts is not None
    for pw, ph, row_bytes in pass_layouts:
        prev = b"\x00" * row_bytes
        for _ in range(ph):
            ftype = raw_scanlines[offset]
            offset += 1
            scanline = raw_scanlines[offset : offset + row_bytes]
            offset += row_bytes
            if ftype > 4:
                raise ValueError(f"{name}: invalid scanline filter type {ftype}")
            recon = _unfilter_scanline(ftype, scanline, prev, bpp)
            if color_type == 3:
                _check_indexed_scanline_bounds(
                    recon,
                    pw,
                    bit_depth,
                    palette_entries,
                    used_palette_indices if track_hist else None,
                )
            prev = recon

    if track_hist and hist_counts is not None:
        for used_idx in sorted(used_palette_indices):
            if hist_counts[used_idx] == 0:
                raise ValueError(
                    f"{name}: hIST count for used palette index {used_idx} must be nonzero"
                )

    return {
        "width": width,
        "height": height,
        "bit_depth": bit_depth,
        "color_type": color_type,
        "interlace": interlace,
        "palette_entries": palette_entries,
        "size_bytes": len(raw),
    }


def _validate_git_dir(git_dir_path: Path) -> None:
    """Strictly validate .git directory when present in a repository checkout."""
    if type(git_dir_path) not in (Path, type(Path("/"))):
        raise TypeError(f"git_dir_path must be exact Path, got {type(git_dir_path).__name__}")
    path_str = str(git_dir_path)
    st_git = os.lstat(path_str)
    if stat.S_ISLNK(st_git.st_mode) or not stat.S_ISDIR(st_git.st_mode):
        raise ValueError(".git must be a real directory, not a symlink or file")

    for req_file in ("HEAD", "config"):
        req_path = git_dir_path / req_file
        try:
            st_req = os.lstat(str(req_path))
        except FileNotFoundError as exc:
            raise ValueError(f".git missing required file {req_file}") from exc
        if not stat.S_ISREG(st_req.st_mode):
            raise ValueError(f".git/{req_file} must be a regular file")

    for req_dir in ("objects", "refs"):
        req_path = git_dir_path / req_dir
        try:
            st_req = os.lstat(str(req_path))
        except FileNotFoundError as exc:
            raise ValueError(f".git missing required directory {req_dir}") from exc
        if not stat.S_ISDIR(st_req.st_mode) or stat.S_ISLNK(st_req.st_mode):
            raise ValueError(f".git/{req_dir} must be a real directory")

    head_path = str(git_dir_path / "HEAD")
    st_l = os.lstat(head_path)
    if not stat.S_ISREG(st_l.st_mode) or st_l.st_size > 4096:
        raise ValueError(".git/HEAD must be a small regular file")
    flags = (
        os.O_RDONLY
        | getattr(os, "O_NOFOLLOW", 0)
        | getattr(os, "O_NONBLOCK", 0)
        | getattr(os, "O_CLOEXEC", 0)
    )
    fd = os.open(head_path, flags)
    try:
        st_f = os.fstat(fd)
        if not stat.S_ISREG(st_f.st_mode) or (st_f.st_dev, st_f.st_ino) != (
            st_l.st_dev,
            st_l.st_ino,
        ):
            raise ValueError(".git/HEAD changed during read")
        head_raw = os.read(fd, 4097)
    finally:
        os.close(fd)
    head_text = decode_strict_utf8_lf(head_raw, name=".git/HEAD", max_bytes=4096)
    if not head_text.endswith("\n"):
        raise ValueError(".git/HEAD must end with LF")
    head_line = head_text[:-1]
    if _RE_GIT_HEAD.fullmatch(head_line) is None:
        raise ValueError(f".git/HEAD has invalid content: {head_line!r}")
    if head_line.startswith("ref: "):
        ref_name = head_line[5:]
        if ".." in ref_name or "//" in ref_name or "@{" in ref_name or ref_name.endswith(".") or ref_name.endswith("/"):
            raise ValueError(f".git/HEAD has invalid ref syntax: {head_line!r}")
        ref_parts = ref_name.split("/")
        if len(ref_parts) < 2 or ref_parts[0] != "refs":
            raise ValueError(f".git/HEAD has invalid ref path: {head_line!r}")
        for comp in ref_parts:
            if (
                not comp
                or comp == "@"
                or comp.startswith(".")
                or comp.endswith(".")
                or comp.endswith(".lock")
            ):
                raise ValueError(f".git/HEAD has invalid ref component {comp!r}: {head_line!r}")

    stack = [path_str]
    visited = 0
    while stack:
        cur = stack.pop()
        with os.scandir(cur) as it:
            for entry in it:
                visited += 1
                if visited > DEFAULT_MAX_GIT_ENTRIES:
                    raise ValueError(".git entry count exceeds safety cap")
                st = entry.stat(follow_symlinks=False)
                if stat.S_ISLNK(st.st_mode):
                    raise ValueError(f"Symlink forbidden inside .git: {entry.path!r}")
                if stat.S_ISDIR(st.st_mode):
                    stack.append(entry.path)
                elif not stat.S_ISREG(st.st_mode):
                    raise ValueError(f"Special file forbidden inside .git: {entry.path!r}")


def _collect_repo_inventory(repo_root: Path) -> set[str]:
    """Walk the entire repository with zero exclusions (validating .git separately if present)."""
    if type(repo_root) not in (Path, type(Path("/"))):
        raise TypeError(f"repo_root must be exact Path, got {type(repo_root).__name__}")
    root_str = str(repo_root)
    files: set[str] = set()
    dir_stack: list[tuple[str, str]] = [(root_str, "")]
    while dir_stack:
        cur_abs, cur_rel = dir_stack.pop()
        child_count = 0
        with os.scandir(cur_abs) as it:
            entries = sorted(it, key=lambda e: e.name)
        for entry in entries:
            name = entry.name
            if cur_rel == "" and name == ".git":
                _validate_git_dir(Path(entry.path))
                continue
            if _is_git_component(name):
                raise ValueError(f"Forbidden .git variant in repository: {entry.path!r}")
            child_count += 1
            st = entry.stat(follow_symlinks=False)
            if stat.S_ISLNK(st.st_mode):
                raise ValueError(f"Symlink forbidden in repository: {entry.path!r}")
            rel = name if not cur_rel else f"{cur_rel}/{name}"
            if _RE_REL_POSIX_PATH.fullmatch(rel) is None:
                raise ValueError(f"Invalid repository relative path: {rel!r}")
            if stat.S_ISDIR(st.st_mode):
                dir_stack.append((entry.path, rel))
            elif stat.S_ISREG(st.st_mode):
                files.add(rel)
            else:
                raise ValueError(f"Special file forbidden in repository: {entry.path!r}")
        if cur_rel != "" and child_count == 0:
            raise ValueError(f"Unexpected empty directory in repository: {cur_rel!r}")
    return files


def validate_zenodo_metadata(raw_bytes: bytes) -> dict[str, object]:
    """Strictly validate .zenodo.json schema, version, license, and creator tuple."""
    text = decode_strict_utf8_lf(raw_bytes, name=".zenodo.json")
    if "\u2014" in text or "\u2013" in text:
        raise ValueError(".zenodo.json contains forbidden em/en dash")
    meta = parse_strict_json(raw_bytes, name=".zenodo.json")
    if type(meta) is not dict:
        raise ValueError(".zenodo.json top-level must be an object")

    required_exact = {
        "upload_type": "publication",
        "publication_type": "preprint",
        "version": EXPECTED_VERSION,
        "license": "MIT",
    }
    for key, expected in required_exact.items():
        if key not in meta:
            raise ValueError(f".zenodo.json missing required field {key!r}")
        val = require_str(meta[key], f".zenodo.json[{key}]", non_empty=True)
        if val != expected:
            raise ValueError(
                f".zenodo.json[{key}] must be {expected!r}, got {val!r}"
            )

    require_str(meta.get("title"), ".zenodo.json[title]", non_empty=True)
    require_str(meta.get("description"), ".zenodo.json[description]", non_empty=True)

    creators = require_exact_sequence(
        meta.get("creators"),
        ".zenodo.json[creators]",
        container_types=(list,),
        min_len=1,
        max_len=1,
    )
    c0 = require_exact_dict(creators[0], ".zenodo.json[creators][0]")
    if set(c0.keys()) != {"name", "affiliation", "orcid"}:
        raise ValueError(".zenodo.json creator object must have exact keys name, affiliation, orcid")
    creator_tuple = (
        require_str(c0["name"], "creator.name", non_empty=True),
        require_str(c0["affiliation"], "creator.affiliation", non_empty=True),
        require_str(c0["orcid"], "creator.orcid", non_empty=True),
    )
    if _RE_ORCID.fullmatch(creator_tuple[2]) is None:
        raise ValueError(f"Invalid creator ORCID format: {creator_tuple[2]!r}")
    if creator_tuple != EXPECTED_CREATOR_TUPLE:
        raise ValueError(
            f".zenodo.json creator mismatch: got {creator_tuple!r}, expected {EXPECTED_CREATOR_TUPLE!r}"
        )

    keywords = require_exact_sequence(
        meta.get("keywords"),
        ".zenodo.json[keywords]",
        container_types=(list,),
        min_len=1,
    )
    seen_kw: set[str] = set()
    for idx, kw in enumerate(keywords):
        s_kw = require_str(kw, f".zenodo.json[keywords][{idx}]", non_empty=True)
        if s_kw in seen_kw:
            raise ValueError(f"Duplicate keyword in .zenodo.json: {s_kw!r}")
        seen_kw.add(s_kw)

    rel_ids = require_exact_sequence(
        meta.get("related_identifiers"),
        ".zenodo.json[related_identifiers]",
        container_types=(list,),
        min_len=1,
    )
    for idx, item in enumerate(rel_ids):
        d = require_exact_dict(item, f".zenodo.json[related_identifiers][{idx}]")
        if set(d.keys()) != {"identifier", "relation", "scheme"}:
            raise ValueError(
                f".zenodo.json[related_identifiers][{idx}] must have exact keys identifier, relation, scheme"
            )
        for k in ("identifier", "relation", "scheme"):
            require_str(d[k], f".zenodo.json[related_identifiers][{idx}][{k}]", non_empty=True)

    return meta


def parse_sha256sums(raw_bytes: bytes) -> list[tuple[str, str]]:
    """Strictly parse SHA256SUMS (LF-only, sorted, unique, no self-entry)."""
    text = decode_strict_utf8_lf(raw_bytes, name="SHA256SUMS")
    if not text or not text.endswith("\n"):
        raise ValueError("SHA256SUMS must be non-empty and end with LF")
    lines = text[:-1].split("\n")
    entries: list[tuple[str, str]] = []
    seen_paths: set[str] = set()
    for idx, line in enumerate(lines, start=1):
        m = _RE_SHA256_LINE.fullmatch(line)
        if m is None:
            raise ValueError(f"SHA256SUMS:{idx}: malformed checksum line")
        digest, rel_path = m.group(1), m.group(2)
        if _RE_REL_POSIX_PATH.fullmatch(rel_path) is None:
            raise ValueError(f"SHA256SUMS:{idx}: invalid relative path {rel_path!r}")
        for comp in rel_path.split("/"):
            if comp in (".", "..") or _is_git_component(comp):
                raise ValueError(f"SHA256SUMS:{idx}: forbidden path component in {rel_path!r}")
        if rel_path == "SHA256SUMS":
            raise ValueError("SHA256SUMS must not list itself")
        if rel_path in seen_paths:
            raise ValueError(f"SHA256SUMS:{idx}: duplicate path {rel_path!r}")
        seen_paths.add(rel_path)
        entries.append((rel_path, digest))
    paths = [p for p, _ in entries]
    if paths != sorted(paths):
        raise ValueError("SHA256SUMS entries must be strictly sorted by path")
    return entries


def verify_release_integrity(
    repo_root: object,
    *,
    bytes_cache: dict[str, bytes] | None = None,
) -> dict[str, object]:
    """Perform full zero-exclusion inventory, .git validation, SHA256SUMS check,
    pinned SHA-256 verification (including both canonical PNGs), .zenodo.json validation,
    and W3C PNG 3rd Edition validation on all canonical figures."""
    resolved_root = resolve_safe_posix_path(repo_root, allow_nonexistent_leaf=False)
    st_root = os.lstat(str(resolved_root))
    if not stat.S_ISDIR(st_root.st_mode):
        raise ValueError(f"repo_root must be a directory: {resolved_root}")

    cache = bytes_cache if bytes_cache is not None else {}
    require_exact_dict(cache, "bytes_cache")

    actual_files = _collect_repo_inventory(resolved_root)
    missing = sorted(EXPECTED_TRACKED_FILES - actual_files)
    extra = sorted(actual_files - EXPECTED_TRACKED_FILES)
    if missing or extra:
        raise ValueError(
            f"Repository inventory mismatch: missing={missing!r}, extra={extra!r}"
        )

    manifest_raw = read_regular_file_bytes(
        resolved_root / "SHA256SUMS",
        bytes_cache=cache,
        cache_key="SHA256SUMS",
    )
    manifest_entries = parse_sha256sums(manifest_raw)
    manifest_map = dict(manifest_entries)
    expected_manifest_files = EXPECTED_TRACKED_FILES - {"SHA256SUMS"}
    if set(manifest_map.keys()) != expected_manifest_files:
        raise ValueError(
            "SHA256SUMS coverage mismatch against expected tracked files"
        )

    computed_digests: dict[str, str] = {}
    for rel_path, expected_digest in manifest_entries:
        raw = read_regular_file_bytes(
            resolved_root / rel_path,
            bytes_cache=cache,
            cache_key=rel_path,
        )
        actual_digest = hashlib.sha256(raw).hexdigest()
        if actual_digest != expected_digest:
            raise ValueError(
                f"SHA-256 mismatch for {rel_path}: expected {expected_digest}, got {actual_digest}"
            )
        computed_digests[rel_path] = actual_digest

    for rel_path, pinned_digest in sorted(PINNED_RELEASE_SHA256.items()):
        if manifest_map.get(rel_path) != pinned_digest:
            raise ValueError(
                f"Pinned release SHA-256 mismatch in SHA256SUMS for {rel_path}"
            )
        if computed_digests.get(rel_path) != pinned_digest:
            raise ValueError(
                f"Pinned release SHA-256 mismatch on disk for {rel_path}"
            )

    zenodo_meta = validate_zenodo_metadata(cache[".zenodo.json"])

    png_reports: dict[str, dict[str, int]] = {}
    for fig_key, fig_name in sorted(CANONICAL_FIGURES.items()):
        rel_png = f"figures/{fig_name}"
        png_reports[fig_key] = validate_png_bytes(cache[rel_png], name=rel_png)

    return {
        "repo_root": str(resolved_root),
        "file_count": len(actual_files),
        "manifest_count": len(manifest_entries),
        "pinned_count": len(PINNED_RELEASE_SHA256),
        "zenodo_version": zenodo_meta["version"],
        "png_reports": png_reports,
        "bytes_cache": cache,
    }


def validate_png_leaf_name(filename: object) -> str:
    """Validate a clean ASCII lowercase .png leaf filename."""
    s = require_str(filename, "filename", non_empty=True, max_len=255)
    if _RE_PNG_LEAF.fullmatch(s) is None:
        raise ValueError(f"Invalid PNG leaf filename: {s!r}")
    return s
