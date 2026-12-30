#!/usr/bin/env python3
"""
Independent zero-shared-code Python verifier for hypercube L(2,1)-labelings,
square colorings, Theorem 2 bipartite-odd maps, release metadata, and CSV tables.

Every vertex u in Q_n has n neighbors at distance 1. In Q_n, any two vertices at
distance 2 share exactly two common neighbors, so checking:
  (a) |f(u) - f(v)| >= 2 for every edge (u, v), and
  (b) the n neighbors of every center u receive n pairwise-distinct labels
is mathematically equivalent to checking all distance-1 and distance-2 constraints.
We additionally verify exact pair counts, Theorem 2 bipartite-odd maps, strict
UTF-8 LF-only formatting, strict JSON metadata (.zenodo.json), and strict CSV
integrity bound to recomputed witness metrics.
"""
from __future__ import annotations

import argparse
import copy
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import re
import subprocess
import sys
import tempfile
from typing import Any


FORBIDDEN_TEXT_CHARS = (
    "\x00",
    "\r",
    "\x0b",
    "\x0c",
    "\x1c",
    "\x1d",
    "\x1e",
    "\x85",
    "\u2028",
    "\u2029",
)

ORCID_ASCII_RE = re.compile(r"^[0-9]{4}-[0-9]{4}-[0-9]{4}-[0-9]{3}[0-9X]$", re.ASCII)

EXPECTED_VERSION = "v1.0.1"
EXPECTED_ORCID = "0009-0002-3379-4540"
EXPECTED_CREATOR_NAME = "Lyle, Wayde"
EXPECTED_CREATOR_AFFILIATION = "Independent (Isle of Man)"
EXPECTED_ZENODO_KEYS = frozenset(
    {"title", "upload_type", "description", "creators", "license", "version", "keywords"}
)
EXPECTED_CREATOR_KEYS = frozenset({"name", "affiliation", "orcid"})
EXPECTED_ZENODO_TITLE = (
    "Improved L(2, 1)-Labeling Spans of Hypercubes: Explicit Witnesses for "
    "lambda(Q_15) <= 25 and lambda(Q_16) <= 27 and Infinite Families"
)
EXPECTED_ZENODO_DESCRIPTION = (
    "Explicit, exhaustively verified L(2, 1)-labeling witnesses establishing "
    "upper bounds lambda(Q_15) <= 25 (improving the published bound 30 by 5) "
    "and lambda(Q_16) <= 27 (improving the published bound 31 by 4), together "
    "with a Modular Parity Product construction, a closed-form Hamming "
    "bipartite-odd bound, deterministic reconstruction scripts, independent "
    "C++20 and Python verifiers with hostile negative controls, and improved "
    "infinite-family upper bounds including lambda(Q_31) <= 51, "
    "lambda(Q_32) <= 51, lambda(Q_33) <= 55, and lambda(Q_34) <= 55."
)
EXPECTED_ZENODO_KEYWORDS = [
    "L(2,1)-labeling",
    "hypercube",
    "graph coloring",
    "distance-two coloring",
    "square of hypercube",
    "exhaustive verification",
]

RECORDS_HEADER = [
    "n",
    "lower_bound",
    "prior_published_ub",
    "new_ub",
    "delta",
    "status",
    "construction_or_source",
    "verification_status",
]
RECORDS_NS = list(range(1, 35)) + [63, 66, 70, 127, 134, 142]
RECORDS_STATUSES = frozenset(
    {
        "EXACT",
        "UNCHANGED_UB",
        "IMPROVED_EXPLICIT_WITNESS",
        "IMPROVED_CONSTRUCTIVE_UB",
        "IMPROVED_INFINITE_FAMILY",
    }
)
RECORDS_KNOWN_LB = {
    1: 2,
    2: 4,
    3: 6,
    4: 7,
    5: 8,
    6: 10,
    7: 12,
    8: 12,
    9: 12,
    16: 20,
}
RECORDS_PROSE_SHA256 = (
    "327dca2eed0480c00f1080bc5419ee259e3dd65f9cb803c35add1dcb4fc0a232"
)

DEAD_END_HEADER = [
    "target",
    "parameter_details",
    "method",
    "published_ub_before",
    "attempted_bound",
    "outcome",
    "verification_status",
    "notes",
]
DEAD_END_ROW_COUNT = 28
DEAD_END_LEDGER_SHA256 = (
    "f02baab7a9bad1484cd84253496f2f72a5edcd2d7d737ab683fc923d21aa51e5"
)


def _require(condition: bool, message: str) -> None:
    """Explicit runtime guard that remains active under -O and -OO."""
    if not condition:
        raise ValueError(message)


def python_flag_args() -> list[str]:
    """Propagate -B and active -O/-OO optimization flags to Python subprocesses."""
    flags = ["-B"]
    if sys.flags.optimize >= 2:
        flags.append("-OO")
    elif sys.flags.optimize == 1:
        flags.append("-O")
    return flags


def _check_clean_string(text: str, source: str, *, allow_newline: bool = True) -> None:
    """Reject unpaired UTF-16 surrogates, NUL bytes, and forbidden line/control chars."""
    _require(type(text) is str, f"{source}: expected str, got {type(text).__name__}")
    for ch in FORBIDDEN_TEXT_CHARS:
        if ch in text:
            raise ValueError(f"{source}: forbidden control or line-break character {ch!r}")
    if not allow_newline and "\n" in text:
        raise ValueError(f"{source}: unexpected newline in single-line string")
    for idx, ch in enumerate(text):
        code = ord(ch)
        if 0xD800 <= code <= 0xDFFF:
            raise ValueError(
                f"{source}: unpaired UTF-16 surrogate U+{code:04X} at index {idx}"
            )


def read_utf8_lf_text(path: Path) -> str:
    """Read a file as strict UTF-8 with LF-only line endings and trailing newline."""
    _require(path.is_file(), f"Missing regular file: {path}")
    raw_bytes = path.read_bytes()
    _require(len(raw_bytes) > 0, f"{path}: file is empty")
    _require(
        not raw_bytes.startswith(b"\xef\xbb\xbf"),
        f"{path}: unexpected UTF-8 BOM",
    )
    try:
        text = raw_bytes.decode("utf-8", errors="strict")
    except UnicodeDecodeError as exc:
        raise ValueError(f"{path}: invalid UTF-8 bytes: {exc}") from exc
    _check_clean_string(text, str(path), allow_newline=True)
    _require(text.endswith("\n"), f"{path}: missing trailing LF newline")
    return text


def split_lf_lines(text: str, source: str) -> list[str]:
    """Split LF-only text strictly on '\\n' without universal newline translation."""
    _check_clean_string(text, source, allow_newline=True)
    _require(text.endswith("\n"), f"{source}: missing trailing LF newline")
    return text[:-1].split("\n")


def write_utf8_lf_text(path: Path, text: str) -> None:
    """Write strict LF-only UTF-8 text without platform newline translation."""
    _check_clean_string(text, str(path), allow_newline=True)
    _require(text.endswith("\n"), f"{path}: output text must end with LF")
    path.write_bytes(text.encode("utf-8"))


def parse_canonical_int(
    token: str,
    label: str,
    *,
    allow_negative: bool = False,
) -> int:
    """Parse a canonical ASCII decimal integer (no +, -0, leading zeros, or underscores)."""
    _require(type(token) is str and len(token) > 0, f"{label}: empty integer token")
    if token.startswith("-"):
        _require(allow_negative, f"{label}: negative integer not allowed: {token!r}")
        body = token[1:]
        _require(
            len(body) >= 1
            and "1" <= body[0] <= "9"
            and all("0" <= ch <= "9" for ch in body),
            f"{label}: non-canonical negative integer {token!r}",
        )
    else:
        if token != "0":
            _require(
                "1" <= token[0] <= "9" and all("0" <= ch <= "9" for ch in token),
                f"{label}: non-canonical integer {token!r}",
            )
    val = int(token)
    _require(type(val) is int, f"{label}: parsed value is not int")
    return val


def _strict_json_constant(token: str, source: str) -> Any:
    raise ValueError(f"{source}: invalid JSON constant {token!r}")


def _strict_json_float(token: str, source: str) -> float:
    val = float(token)
    _require(math.isfinite(val), f"{source}: non-finite float overflow {token!r}")
    if val == 0.0:
        _require(
            not token.startswith("-") and math.copysign(1.0, val) > 0.0,
            f"{source}: negative zero float not allowed: {token!r}",
        )
        mantissa = token.split("e", 1)[0].split("E", 1)[0]
        _require(
            not any("1" <= ch <= "9" for ch in mantissa),
            f"{source}: float underflow to 0.0 not allowed: {token!r}",
        )
    return val


def _strict_json_int(token: str, source: str) -> int:
    _require(token != "-0", f"{source}: negative zero integer not allowed: {token!r}")
    return parse_canonical_int(token, source, allow_negative=True)


def _strict_json_object_pairs(pairs: list[tuple[str, Any]], source: str) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for key, val in pairs:
        _check_clean_string(key, f"{source} key", allow_newline=False)
        _require(key not in out, f"{source}: duplicate JSON key {key!r}")
        out[key] = val
    return out


def _validate_json_tree(value: Any, source: str) -> None:
    """Recursively validate all decoded JSON keys, strings, and numbers."""
    if value is None or type(value) is bool:
        return
    if type(value) is int:
        return
    if type(value) is float:
        _require(math.isfinite(value), f"{source}: non-finite float in JSON")
        if value == 0.0:
            _require(math.copysign(1.0, value) > 0.0, f"{source}: -0.0 in JSON")
        return
    if type(value) is str:
        _check_clean_string(value, source, allow_newline=True)
        return
    if type(value) is list:
        for idx, item in enumerate(value):
            _validate_json_tree(item, f"{source}[{idx}]")
        return
    if type(value) is dict:
        for key, item in value.items():
            _check_clean_string(key, f"{source} key", allow_newline=False)
            _validate_json_tree(item, f"{source}.{key}")
        return
    raise ValueError(f"{source}: unsupported JSON value type {type(value).__name__}")


def parse_strict_json_text(raw: str, source: str = "<json>") -> Any:
    """Parse JSON with strict duplicate-key, number, surrogate, and NUL enforcement."""
    _check_clean_string(raw, source, allow_newline=True)
    _require(raw.endswith("\n"), f"{source}: JSON text must end with LF")
    try:
        parsed = json.loads(
            raw,
            parse_constant=lambda tok: _strict_json_constant(tok, source),
            parse_float=lambda tok: _strict_json_float(tok, source),
            parse_int=lambda tok: _strict_json_int(tok, source),
            object_pairs_hook=lambda pairs: _strict_json_object_pairs(pairs, source),
        )
    except json.JSONDecodeError as exc:
        raise ValueError(f"{source}: invalid JSON syntax: {exc}") from exc
    _validate_json_tree(parsed, source)
    return parsed


def load_strict_json(path: Path) -> Any:
    """Read and strictly validate a UTF-8 LF-only JSON file."""
    raw = read_utf8_lf_text(path)
    return parse_strict_json_text(raw, str(path))


def dump_strict_json(obj: Any, source: str = "<json>") -> str:
    """Serialize JSON strictly with allow_nan=False and trailing LF."""
    _validate_json_tree(obj, source)
    return json.dumps(obj, indent=2, ensure_ascii=False, allow_nan=False) + "\n"


def validate_orcid(orcid: str, source: str = "orcid") -> None:
    """Validate ORCID syntax and ISO 7064 MOD 11-2 checksum."""
    _require(type(orcid) is str, f"{source}: ORCID must be str")
    _require(
        ORCID_ASCII_RE.match(orcid) is not None,
        f"{source}: invalid ORCID format {orcid!r}",
    )
    digits = orcid.replace("-", "")
    total = 0
    for ch in digits[:-1]:
        total = (total + int(ch)) * 2
    remainder = total % 11
    result = (12 - remainder) % 11
    expected_check = "X" if result == 10 else str(result)
    _require(
        digits[-1] == expected_check,
        f"{source}: ORCID ISO 7064 MOD 11-2 checksum mismatch for {orcid!r} "
        f"(expected {expected_check!r}, got {digits[-1]!r})",
    )


def validate_zenodo_json(path: Path) -> dict[str, Any]:
    """Validate .zenodo.json against closed schema, version v1.0.1, and creator ORCID."""
    data = load_strict_json(path)
    _require(type(data) is dict, f"{path}: top-level JSON must be an object")
    _require(
        set(data.keys()) == EXPECTED_ZENODO_KEYS,
        f"{path}: unexpected top-level keys {sorted(data.keys())}",
    )

    _require(
        data["version"] == EXPECTED_VERSION,
        f"{path}: expected version {EXPECTED_VERSION!r}, got {data['version']!r}",
    )
    _require(
        data["upload_type"] == "dataset",
        f"{path}: expected upload_type 'dataset', got {data['upload_type']!r}",
    )
    _require(
        data["license"] == "MIT",
        f"{path}: expected license 'MIT', got {data['license']!r}",
    )

    title = data["title"]
    _require(
        type(title) is str and len(title) > 0 and title == title.strip() and "\n" not in title,
        f"{path}: invalid title",
    )
    _require(
        title == EXPECTED_ZENODO_TITLE,
        f"{path}: title mismatch with expected release title",
    )

    description = data["description"]
    _require(
        type(description) is str
        and len(description) > 0
        and description == description.strip()
        and "\n" not in description,
        f"{path}: invalid description",
    )
    _require(
        description == EXPECTED_ZENODO_DESCRIPTION,
        f"{path}: description mismatch with expected release description",
    )

    creators = data["creators"]
    _require(
        type(creators) is list and len(creators) == 1,
        f"{path}: creators must be a single-element list",
    )
    creator = creators[0]
    _require(type(creator) is dict, f"{path}: creator entry must be an object")
    _require(
        set(creator.keys()) == EXPECTED_CREATOR_KEYS,
        f"{path}: unexpected creator keys {sorted(creator.keys())}",
    )
    _require(
        creator["name"] == EXPECTED_CREATOR_NAME,
        f"{path}: unexpected creator name {creator['name']!r}",
    )
    _require(
        creator["affiliation"] == EXPECTED_CREATOR_AFFILIATION,
        f"{path}: unexpected creator affiliation {creator['affiliation']!r}",
    )
    validate_orcid(creator["orcid"], f"{path}.creators[0].orcid")
    _require(
        creator["orcid"] == EXPECTED_ORCID,
        f"{path}: unexpected ORCID {creator['orcid']!r}",
    )

    keywords = data["keywords"]
    _require(
        type(keywords) is list and len(keywords) == len(EXPECTED_ZENODO_KEYWORDS),
        f"{path}: expected {len(EXPECTED_ZENODO_KEYWORDS)} keywords",
    )
    seen_kw: set[str] = set()
    for idx, kw in enumerate(keywords):
        _require(
            type(kw) is str and len(kw) > 0 and kw == kw.strip() and "\n" not in kw,
            f"{path}: invalid keyword at index {idx}",
        )
        _require(kw not in seen_kw, f"{path}: duplicate keyword {kw!r}")
        seen_kw.add(kw)
    _require(
        keywords == EXPECTED_ZENODO_KEYWORDS,
        f"{path}: keywords mismatch with expected release keywords",
    )

    return data


def read_strict_csv(path: Path, expected_header: list[str]) -> list[list[str]]:
    """Read a strict UTF-8 LF-only CSV with no duplicate headers or embedded newlines."""
    raw = read_utf8_lf_text(path)
    raw_lines = split_lf_lines(raw, str(path))
    try:
        rows = list(csv.reader(io.StringIO(raw, newline=""), strict=True))
    except csv.Error as exc:
        raise ValueError(f"{path}: CSV parse error: {exc}") from exc
    _require(len(rows) >= 2, f"{path}: CSV must contain header and at least one data row")
    _require(
        len(rows) == len(raw_lines),
        f"{path}: embedded newline or blank line detected ({len(rows)} rows vs {len(raw_lines)} lines)",
    )
    header = rows[0]
    _require(
        len(set(header)) == len(header),
        f"{path}: duplicate column header in {header!r}",
    )
    _require(
        header == expected_header,
        f"{path}: header mismatch: expected {expected_header!r}, got {header!r}",
    )
    width = len(expected_header)
    data_rows = rows[1:]
    for row_idx, row in enumerate(data_rows, start=2):
        _require(
            len(row) == width,
            f"{path}: line {row_idx} has {len(row)} columns, expected {width}",
        )
        for col_idx, cell in enumerate(row):
            _check_clean_string(
                cell,
                f"{path}:line {row_idx} col {col_idx}",
                allow_newline=False,
            )
    return data_rows


def independent_wgm_upper_bound(n: int) -> int:
    """Independent calculation of Whittlesey-Georges-Mauro (1995) Theorem 3 envelope."""
    _require(type(n) is int and n >= 1, f"n must be positive int, got {n!r}")
    best = 2 * n
    k = 1
    while True:
        min_m = (1 << k) - (k + 1)
        for q in range(1, k + 2):
            m = (1 << k) - q
            if m >= n:
                bound = (1 << k) + (1 << (k - q + 1)) - 2
                if bound < best:
                    best = bound
        if min_m > n and k >= 3:
            break
        k += 1
    return best


def _expected_doubled_ub(n: int) -> int | None:
    """Compute doubled infinite-family upper bound for j >= 1 from Q_8^2 (13) and Q_9^2 (14)."""
    for j in range(1, 10):
        start_n = (1 << (j + 4)) - 1
        na = 17 * (1 << j) - 2
        nb = 18 * (1 << j) - 2
        if start_n <= n <= na:
            return 26 * (1 << j) - 1
        if na < n <= nb:
            return 28 * (1 << j) - 1
    return None


def validate_records_csv(
    path: Path,
    verified_witnesses: dict[str, dict[str, Any]] | None = None,
) -> list[dict[str, Any]]:
    """Strictly validate data/records.csv and bind rows to recomputed metrics and prose digest."""
    rows = read_strict_csv(path, RECORDS_HEADER)
    _require(
        len(rows) == len(RECORDS_NS),
        f"{path}: expected {len(RECORDS_NS)} rows, got {len(rows)}",
    )

    records: list[dict[str, Any]] = []
    seen_ns: list[int] = []
    prose_lines: list[str] = []

    for idx, row in enumerate(rows, start=2):
        n = parse_canonical_int(row[0], f"{path}:line {idx} n")
        lb = parse_canonical_int(row[1], f"{path}:line {idx} lower_bound")
        prior_ub = parse_canonical_int(row[2], f"{path}:line {idx} prior_published_ub")
        new_ub = parse_canonical_int(row[3], f"{path}:line {idx} new_ub")
        delta = parse_canonical_int(row[4], f"{path}:line {idx} delta", allow_negative=True)
        status = row[5]
        source = row[6]
        vstat = row[7]

        seen_ns.append(n)
        _require(status in RECORDS_STATUSES, f"{path}:line {idx} invalid status {status!r}")
        _require(len(source) > 0 and source == source.strip(), f"{path}:line {idx} empty/unstripped source")
        _require(len(vstat) > 0 and vstat == vstat.strip(), f"{path}:line {idx} empty/unstripped verification_status")

        _require(
            delta == new_ub - prior_ub,
            f"{path}:line {idx} n={n}: delta {delta} != new_ub - prior_ub ({new_ub - prior_ub})",
        )
        _require(
            lb <= new_ub <= prior_ub,
            f"{path}:line {idx} n={n}: bound ordering violated ({lb}, {new_ub}, {prior_ub})",
        )

        expected_lb = RECORDS_KNOWN_LB.get(n, n + 3)
        _require(
            lb == expected_lb,
            f"{path}:line {idx} n={n}: lower_bound {lb} != expected {expected_lb}",
        )

        if n == 7:
            expected_prior = 13
        elif n == 8:
            expected_prior = 14
        else:
            expected_prior = independent_wgm_upper_bound(n)
        _require(
            prior_ub == expected_prior,
            f"{path}:line {idx} n={n}: prior_published_ub {prior_ub} != expected {expected_prior}",
        )

        if n <= 6:
            _require(status == "EXACT" and lb == new_ub == prior_ub and delta == 0, f"{path}:line {idx} bad EXACT row")
        elif n == 15:
            _require(status == "IMPROVED_EXPLICIT_WITNESS", f"{path}:line {idx} bad Q_15 status")
            if verified_witnesses is not None and "Q15_S25" in verified_witnesses:
                w = verified_witnesses["Q15_S25"]
                _require(new_ub == w["span"], f"{path}: Q_15 new_ub {new_ub} != verified span {w['span']}")
                expected_tag = f"({w['vertices']} vertices; {w['d1_pairs']} d1; {w['d2_pairs']} d2)"
                _require(expected_tag in vstat, f"{path}: Q_15 verification_status missing {expected_tag}")
            else:
                _require(new_ub == 25, f"{path}: Q_15 new_ub {new_ub} != 25")
        elif n == 16:
            _require(status == "IMPROVED_EXPLICIT_WITNESS", f"{path}:line {idx} bad Q_16 status")
            if verified_witnesses is not None and "Q16_S27" in verified_witnesses:
                w = verified_witnesses["Q16_S27"]
                _require(new_ub == w["span"], f"{path}: Q_16 new_ub {new_ub} != verified span {w['span']}")
                expected_tag = f"({w['vertices']} vertices; {w['d1_pairs']} d1; {w['d2_pairs']} d2)"
                _require(expected_tag in vstat, f"{path}: Q_16 verification_status missing {expected_tag}")
            else:
                _require(new_ub == 27, f"{path}: Q_16 new_ub {new_ub} != 27")
        else:
            doubled = _expected_doubled_ub(n)
            if doubled is not None:
                expected_status = "IMPROVED_CONSTRUCTIVE_UB" if n <= 34 else "IMPROVED_INFINITE_FAMILY"
                _require(status == expected_status, f"{path}:line {idx} n={n} bad improved status {status!r}")
                _require(new_ub == doubled, f"{path}:line {idx} n={n} new_ub {new_ub} != doubled {doubled}")
                _require(delta < 0, f"{path}:line {idx} n={n} expected negative delta")
            else:
                _require(
                    status == "UNCHANGED_UB" and new_ub == prior_ub and delta == 0 and lb < new_ub,
                    f"{path}:line {idx} n={n} bad UNCHANGED_UB row",
                )

        prose_lines.append(f"{row[0]}|{status}|{source}|{vstat}")
        records.append(
            {
                "n": n,
                "lower_bound": lb,
                "prior_published_ub": prior_ub,
                "new_ub": new_ub,
                "delta": delta,
                "status": status,
                "construction_or_source": source,
                "verification_status": vstat,
            }
        )

    _require(
        seen_ns == RECORDS_NS,
        f"{path}: row order or dimension set mismatch: got {seen_ns}",
    )
    prose_digest = hashlib.sha256("\n".join(prose_lines).encode("utf-8")).hexdigest()
    _require(
        prose_digest == RECORDS_PROSE_SHA256,
        f"{path}: prose digest mismatch: {prose_digest} != {RECORDS_PROSE_SHA256}",
    )
    return records


def validate_dead_end_ledger_csv(
    path: Path,
    verified_witnesses: dict[str, dict[str, Any]] | None = None,
) -> list[list[str]]:
    """Strictly validate data/dead_end_ledger.csv and bind witness rows and digest."""
    rows = read_strict_csv(path, DEAD_END_HEADER)
    _require(
        len(rows) == DEAD_END_ROW_COUNT,
        f"{path}: expected {DEAD_END_ROW_COUNT} rows, got {len(rows)}",
    )
    for row_idx, row in enumerate(rows, start=2):
        for col_idx, cell in enumerate(row):
            _require(
                len(cell) > 0 and cell == cell.strip(),
                f"{path}:line {row_idx} col {col_idx} empty or unstripped",
            )

    if verified_witnesses is not None:
        if "Q15_S25" in verified_witnesses:
            w = verified_witnesses["Q15_S25"]
            tag = f"({w['vertices']} vertices; {w['d1_pairs']} d1; {w['d2_pairs']} d2)"
            matched = [
                r for r in rows
                if r[0] == "Q_15" and r[4] == str(w["span"]) and tag in r[6]
            ]
            _require(len(matched) == 1, f"{path}: missing verified Q_15 span-25 row")
        if "Q15_S27" in verified_witnesses:
            w = verified_witnesses["Q15_S27"]
            tag = f"({w['vertices']} vertices; {w['d1_pairs']} d1; {w['d2_pairs']} d2)"
            matched = [
                r for r in rows
                if r[0] == "Q_15" and r[4] == str(w["span"]) and tag in r[6]
            ]
            _require(len(matched) == 1, f"{path}: missing verified Q_15 span-27 row")
        if "Q16_S27" in verified_witnesses:
            w = verified_witnesses["Q16_S27"]
            tag = f"({w['vertices']} vertices; {w['d1_pairs']} d1; {w['d2_pairs']} d2)"
            matched = [
                r for r in rows
                if r[0] == "Q_16" and r[4] == str(w["span"]) and tag in r[6]
            ]
            _require(len(matched) == 1, f"{path}: missing verified Q_16 span-27 row")
        if "Q8_sq_13col" in verified_witnesses:
            w = verified_witnesses["Q8_sq_13col"]
            tag = f"({w['vertices']} vertices; {w['d1_pairs']} d1; {w['d2_pairs']} d2)"
            matched = [
                r for r in rows
                if r[0] == "Q_8^2" and r[4] == str(w["K"]) and tag in r[6]
            ]
            _require(len(matched) == 1, f"{path}: missing verified Q_8^2 13-col row")

    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    _require(
        digest == DEAD_END_LEDGER_SHA256,
        f"{path}: ledger digest mismatch: {digest} != {DEAD_END_LEDGER_SHA256}",
    )
    return rows


def _read_two_line_witness(path: Path, expected_tag: str) -> tuple[int, int, list[int]]:
    """Strictly parse a 2-line single-space-delimited LF-only witness file."""
    raw = read_utf8_lf_text(path)
    lines = split_lf_lines(raw, str(path))
    _require(len(lines) == 2, f"{path}: expected exactly 2 lines, got {len(lines)}")

    header_parts = lines[0].split(" ")
    _require(
        len(header_parts) == 3,
        f"{path}: expected 3 space-separated header fields, got {len(header_parts)}",
    )
    _require(
        header_parts[0] == expected_tag,
        f"{path}: bad header tag {header_parts[0]!r}, expected {expected_tag!r}",
    )
    dim = parse_canonical_int(header_parts[1], f"{path}:header dim")
    param = parse_canonical_int(header_parts[2], f"{path}:header param")
    _require(1 <= dim <= 24, f"{path}: dimension {dim} out of supported range")

    expected_count = 1 << dim
    value_tokens = lines[1].split(" ")
    _require(
        len(value_tokens) == expected_count,
        f"{path}: expected {expected_count} entries, got {len(value_tokens)}",
    )
    values = [
        parse_canonical_int(tok, f"{path}:entry[{idx}]")
        for idx, tok in enumerate(value_tokens)
    ]
    return dim, param, values


def read_explicit_l21_strict(path: Path) -> tuple[int, int, list[int]]:
    """Strictly read an EXPLICIT L(2,1)-labeling witness file."""
    n, span, labels = _read_two_line_witness(path, "EXPLICIT")
    _require(span >= 1, f"{path}: span must be >= 1, got {span}")
    mn = min(labels)
    mx = max(labels)
    _require(
        mn == 0 and mx == span,
        f"{path}: expected label range [0, {span}], got [{mn}, {mx}]",
    )
    return n, span, labels


def read_q2_coloring_strict(path: Path) -> tuple[int, int, list[int]]:
    """Strictly read a Q2COLOR hypercube square-coloring witness file."""
    a, K, colors = _read_two_line_witness(path, "Q2COLOR")
    _require(K >= 1, f"{path}: color count K must be >= 1, got {K}")
    mn = min(colors)
    mx = max(colors)
    _require(
        mn == 0 and mx == K - 1,
        f"{path}: expected color range [0, {K - 1}], got [{mn}, {mx}]",
    )
    return a, K, colors


def verify_l21_labels(
    n: int,
    expected_span: int,
    labels: list[int],
    source: str = "<labels>",
) -> dict[str, int]:
    """Exhaustively verify all distance-1 and distance-2 L(2,1) constraints on Q_n."""
    _require(type(n) is int and n >= 1, f"{source}: invalid dimension {n!r}")
    _require(
        type(expected_span) is int and expected_span >= 1,
        f"{source}: invalid span {expected_span!r}",
    )
    V = 1 << n
    _require(len(labels) == V, f"{source}: expected {V} labels, got {len(labels)}")
    for idx, val in enumerate(labels):
        _require(
            type(val) is int and 0 <= val <= expected_span,
            f"{source}: label[{idx}]={val!r} out of [0, {expected_span}]",
        )
    mn, mx = min(labels), max(labels)
    _require(
        mn == 0 and mx == expected_span,
        f"{source}: expected range [0, {expected_span}], got [{mn}, {mx}]",
    )

    bits = [1 << i for i in range(n)]
    min_edge_gap = expected_span + 1
    directed_edges = 0
    for u in range(V):
        lu = labels[u]
        seen_nb: set[int] = set()
        for b in bits:
            lv = labels[u ^ b]
            directed_edges += 1
            gap = abs(lu - lv)
            if gap < min_edge_gap:
                min_edge_gap = gap
            if gap < 2:
                raise ValueError(f"{source}: d=1 violation at u={u}, v={u ^ b}: {lu} vs {lv}")
            if lv in seen_nb:
                raise ValueError(
                    f"{source}: d=2 violation around center u={u}: repeated neighbor label {lv}"
                )
            seen_nb.add(lv)

    d1_pairs = (V * n) // 2
    d2_pairs = (V * n * (n - 1)) // 4
    _require(directed_edges == 2 * d1_pairs, f"{source}: edge count mismatch")
    _require(min_edge_gap >= 2, f"{source}: min_edge_gap {min_edge_gap} < 2")
    return {
        "n": n,
        "span": expected_span,
        "vertices": V,
        "d1_pairs": d1_pairs,
        "d2_pairs": d2_pairs,
        "min_edge_gap": min_edge_gap,
    }


def verify_l21_ball_with_labels(
    path: Path,
    expected_n: int,
    expected_span: int,
    *,
    verbose: bool = True,
) -> tuple[dict[str, int], list[int]]:
    """Read and exhaustively verify an EXPLICIT Q_n L(2,1) witness, returning metrics and labels."""
    n, claimed_span, labels = read_explicit_l21_strict(path)
    _require(
        n == expected_n and claimed_span == expected_span,
        f"{path}: expected EXPLICIT {expected_n} {expected_span}, got EXPLICIT {n} {claimed_span}",
    )
    info = verify_l21_labels(n, expected_span, labels, str(path))
    if verbose:
        print(
            f"[PASS] Python ball-check EXPLICIT Q_{n} (span={expected_span}): "
            f"|V|={info['vertices']}, min_edge_gap={info['min_edge_gap']}, "
            f"d1={info['d1_pairs']}, d2={info['d2_pairs']}, violations=0"
        )
    return info, labels


def verify_l21_ball(
    path: Path,
    expected_n: int,
    expected_span: int,
    *,
    verbose: bool = True,
) -> dict[str, int]:
    """Read and exhaustively verify an EXPLICIT Q_n L(2,1) witness."""
    info, _ = verify_l21_ball_with_labels(
        path, expected_n, expected_span, verbose=verbose
    )
    return info


def verify_q2_colors(
    a: int,
    expected_K: int,
    col: list[int],
    source: str = "<q2colors>",
) -> dict[str, Any]:
    """Exhaustively verify a proper coloring of Q_a^2 (all d=1 and d=2 pairs distinct)."""
    _require(type(a) is int and a >= 1, f"{source}: invalid dimension {a!r}")
    _require(
        type(expected_K) is int and expected_K >= 1,
        f"{source}: invalid color count {expected_K!r}",
    )
    V = 1 << a
    _require(len(col) == V, f"{source}: expected {V} colors, got {len(col)}")
    for idx, val in enumerate(col):
        _require(
            type(val) is int and 0 <= val < expected_K,
            f"{source}: color[{idx}]={val!r} out of [0, {expected_K - 1}]",
        )
    _require(
        min(col) == 0 and max(col) == expected_K - 1,
        f"{source}: expected colors spanning [0, {expected_K - 1}]",
    )

    bits = [1 << i for i in range(a)]
    for u in range(V):
        cu = col[u]
        seen_nb = {cu}
        for b in bits:
            cv = col[u ^ b]
            if cv in seen_nb:
                raise ValueError(
                    f"{source}: Q_{a}^2 violation around center u={u}: repeated color {cv}"
                )
            seen_nb.add(cv)

    sizes = [col.count(c) for c in range(expected_K)]
    _require(all(s > 0 for s in sizes), f"{source}: unused color class in {sizes}")
    _require(sum(sizes) == V, f"{source}: color class sum mismatch")
    d1_pairs = (V * a) // 2
    d2_pairs = (V * a * (a - 1)) // 4
    return {
        "a": a,
        "K": expected_K,
        "vertices": V,
        "d1_pairs": d1_pairs,
        "d2_pairs": d2_pairs,
        "class_sizes": sizes,
    }


def verify_q2_ball_with_colors(
    path: Path,
    expected_a: int,
    expected_K: int,
    *,
    verbose: bool = True,
) -> tuple[dict[str, Any], list[int]]:
    """Read and exhaustively verify a Q2COLOR witness, returning metrics and colors."""
    a, K, col = read_q2_coloring_strict(path)
    _require(
        a == expected_a and K == expected_K,
        f"{path}: expected Q2COLOR {expected_a} {expected_K}, got Q2COLOR {a} {K}",
    )
    info = verify_q2_colors(a, expected_K, col, str(path))
    if verbose:
        print(
            f"[PASS] Python ball-check Q_{a}^2 ({K}-coloring): "
            f"|V|={info['vertices']}, class_sizes={info['class_sizes']}"
        )
    return info, col


def verify_q2_ball(
    path: Path,
    expected_a: int,
    expected_K: int,
    *,
    verbose: bool = True,
) -> dict[str, Any]:
    """Read and exhaustively verify a Q2COLOR witness."""
    info, _ = verify_q2_ball_with_colors(
        path, expected_a, expected_K, verbose=verbose
    )
    return info


def verify_theorem2_bipodd(r: int, M: int, *, verbose: bool = True) -> dict[str, int]:
    """Exhaustively verify Theorem 2 Hamming bipartite-odd map on Q_{2^r - 1} mod M."""
    _require(type(r) is int and r >= 1, f"Invalid r={r!r}")
    _require(
        type(M) is int and M % 2 == 0 and M >= 3 * (1 << r),
        f"Need even M >= {3 * (1 << r)}, got {M!r}",
    )
    b = (1 << r) - 1
    V = 1 << b
    h = [0] * V
    for y in range(V):
        syn = 0
        for bit in range(b):
            if (y >> bit) & 1:
                syn ^= bit + 1
        base = 3 * syn
        wt = y.bit_count()
        val = base + ((base ^ wt) & 1)
        _require(
            0 <= val < M and (val & 1) == (wt & 1),
            f"BIPODD parity/range violation at y={y}: val={val}, wt={wt}, M={M}",
        )
        h[y] = val

    bits = [1 << i for i in range(b)]
    min_cyc = M
    for u in range(V):
        hu = h[u]
        seen_nb: set[int] = set()
        for bm in bits:
            hv = h[u ^ bm]
            diff = abs(hu - hv)
            cyc = min(diff, M - diff)
            if cyc < min_cyc:
                min_cyc = cyc
            if cyc < 2:
                raise ValueError(f"BIPODD d=1 violation at u={u}, v={u ^ bm}")
            if hv in seen_nb:
                raise ValueError(f"BIPODD d=2 violation around center u={u}")
            seen_nb.add(hv)

    _require(min_cyc >= 2, f"BIPODD min_cyc={min_cyc} < 2")
    if verbose:
        print(
            f"[PASS] Python ball-check Theorem 2 BIPODD Q_{b} mod {M}: "
            f"|V|={V}, min_cyclic_edge_gap={min_cyc}, violations=0"
        )
    return {"r": r, "b": b, "M": M, "vertices": V, "min_cyc": min_cyc}


def resolve_repo_paths(
    script_file: Path,
    repo_root_arg: Path | None,
    witnesses_dir_arg: Path | None,
) -> tuple[Path, Path]:
    """Resolve repository root and witnesses directory consistently."""
    default_root = script_file.resolve().parent.parent
    if repo_root_arg is not None:
        repo_root = repo_root_arg.resolve()
        wdir = (
            witnesses_dir_arg.resolve()
            if witnesses_dir_arg is not None
            else (repo_root / "witnesses")
        )
        return repo_root, wdir

    if witnesses_dir_arg is not None:
        wdir = witnesses_dir_arg.resolve()
        if wdir.name == "witnesses" and any(
            (wdir.parent / marker).exists()
            for marker in (".zenodo.json", "data", "README.md", "SHA256SUMS")
        ):
            return wdir.parent, wdir
        return default_root, wdir

    return default_root, default_root / "witnesses"


def compute_theorem2_bipodd_map(r: int, M: int) -> list[int]:
    """Compute Theorem 2 Hamming bipartite-odd map h: V(Q_{2^r - 1}) -> Z_M."""
    _require(type(r) is int and r >= 1, f"Invalid r={r!r}")
    _require(
        type(M) is int and M % 2 == 0 and M >= 3 * (1 << r),
        f"Need even M >= {3 * (1 << r)}, got {M!r}",
    )
    b = (1 << r) - 1
    V = 1 << b
    h = [0] * V
    for y in range(V):
        syn = 0
        for bit in range(b):
            if (y >> bit) & 1:
                syn ^= bit + 1
        base = 3 * syn
        wt = y.bit_count()
        val = base + ((base ^ wt) & 1)
        _require(
            0 <= val < M and (val & 1) == (wt & 1),
            f"BIPODD parity/range violation at y={y}: val={val}, wt={wt}, M={M}",
        )
        h[y] = val
    return h


def verify_parity_product_witness(
    colors: list[int],
    r: int,
    M: int,
    labels: list[int],
    source: str,
) -> None:
    """Verify exact Modular Parity Product identity f(x, y) = (2 * c(x) + h_r(y)) mod M."""
    h = compute_theorem2_bipodd_map(r, M)
    c_len = len(colors)
    h_len = len(h)
    _require(
        c_len > 0 and len(labels) == c_len * h_len,
        f"{source}: product length mismatch ({len(labels)} != {c_len} * {h_len})",
    )
    for y, hy in enumerate(h):
        base = y * c_len
        for x, cx in enumerate(colors):
            expected = (2 * cx + hy) % M
            actual = labels[base + x]
            if actual != expected:
                raise ValueError(
                    f"{source}: Modular Parity Product mismatch at (x={x}, y={y}, "
                    f"v={base + x}): expected {expected}, got {actual}"
                )


def verify_repository(
    repo_root: Path,
    witnesses_dir: Path | None = None,
    *,
    verbose: bool = True,
) -> dict[str, Any]:
    """Run all witness, Theorem 2, parity-product, metadata, and CSV verifications."""
    wdir = witnesses_dir if witnesses_dir is not None else (repo_root / "witnesses")
    verified: dict[str, dict[str, Any]] = {}

    verified["Q15_S25"], labels_q15_25 = verify_l21_ball_with_labels(
        wdir / "witness_Q15_S25.txt", 15, 25, verbose=verbose
    )
    verified["Q16_S27"], labels_q16_27 = verify_l21_ball_with_labels(
        wdir / "witness_Q16_S27.txt", 16, 27, verbose=verbose
    )
    verified["Q15_S27"], labels_q15_27 = verify_l21_ball_with_labels(
        wdir / "witness_Q15_S27.txt", 15, 27, verbose=verbose
    )
    verified["Q8_sq_13col"], colors_q8_13 = verify_q2_ball_with_colors(
        wdir / "witness_Q8_sq_13col.txt", 8, 13, verbose=verbose
    )
    verified["Q8_sq_14col"], colors_q8_14 = verify_q2_ball_with_colors(
        wdir / "witness_Q8_sq_14col.txt", 8, 14, verbose=verbose
    )
    verified["Q9_sq_14col"], colors_q9_14 = verify_q2_ball_with_colors(
        wdir / "witness_Q9_sq_14col.txt", 9, 14, verbose=verbose
    )

    verify_parity_product_witness(
        colors_q8_13, 3, 26, labels_q15_25, "Q8_sq_13col x Q7 -> Q15_S25"
    )
    verify_parity_product_witness(
        colors_q9_14, 3, 28, labels_q16_27, "Q9_sq_14col x Q7 -> Q16_S27"
    )
    verify_parity_product_witness(
        colors_q8_14, 3, 28, labels_q15_27, "Q8_sq_14col x Q7 -> Q15_S27"
    )
    if verbose:
        print(
            "[PASS] Cross-file Modular Parity Product links verified "
            "(Q8^2[13]->Q15[25], Q9^2[14]->Q16[27], Q8^2[14]->Q15[27])"
        )

    for r, M in [(2, 12), (3, 24), (3, 26), (3, 28), (4, 48), (4, 52), (4, 56)]:
        verify_theorem2_bipodd(r, M, verbose=verbose)

    zenodo = validate_zenodo_json(repo_root / ".zenodo.json")
    records = validate_records_csv(repo_root / "data" / "records.csv", verified_witnesses=verified)
    ledger = validate_dead_end_ledger_csv(
        repo_root / "data" / "dead_end_ledger.csv", verified_witnesses=verified
    )

    if verbose:
        print(
            f"[PASS] Strict metadata & CSV checks: .zenodo.json (version={zenodo['version']}), "
            f"records.csv ({len(records)} rows), dead_end_ledger.csv ({len(ledger)} rows)"
        )
    return {
        "witnesses": verified,
        "zenodo": zenodo,
        "records": records,
        "ledger": ledger,
    }


def _expect_raises(label: str, fn: Any) -> None:
    """Assert at runtime (active under -O/-OO) that fn() raises ValueError."""
    try:
        fn()
    except ValueError:
        return
    raise ValueError(f"Selftest failed: {label} unexpectedly succeeded")


def run_selftest(repo_root: Path, witnesses_dir: Path) -> None:
    """Pre-validate all shipped artifacts cleanly, then verify hostile mutations fail."""
    print("[SELFTEST] Pre-validating clean shipped baseline...")
    baseline = verify_repository(repo_root, witnesses_dir, verbose=True)
    verified = baseline["witnesses"]

    with tempfile.TemporaryDirectory(prefix="l21_iv_selftest_") as tmp_str:
        tmp = Path(tmp_str)

        # 1. Witness mutation controls on Q15_S25 and Q8_sq_13col
        q15_raw = read_utf8_lf_text(witnesses_dir / "witness_Q15_S25.txt")
        q15_hdr, q15_body = split_lf_lines(q15_raw, "Q15_S25")
        q15_vals = [int(t) for t in q15_body.split(" ")]

        # 1a. d=1 violation: set vertex 1 equal to vertex 0 + 1
        bad = list(q15_vals)
        bad[1] = bad[0] + 1 if bad[0] < 25 else bad[0] - 1
        p = tmp / "q15_d1.txt"
        write_utf8_lf_text(p, q15_hdr + "\n" + " ".join(str(v) for v in bad) + "\n")
        _expect_raises("Q15 d=1 violation", lambda: verify_l21_ball(p, 15, 25, verbose=False))

        # 1b. d=2 violation: copy neighbor 1 onto neighbor 2 (distance 2 from 1)
        bad = list(q15_vals)
        bad[2] = bad[1]
        p = tmp / "q15_d2.txt"
        write_utf8_lf_text(p, q15_hdr + "\n" + " ".join(str(v) for v in bad) + "\n")
        _expect_raises("Q15 d=2 violation", lambda: verify_l21_ball(p, 15, 25, verbose=False))

        # 1c. Out-of-range label
        bad = list(q15_vals)
        bad[0] = 26
        p = tmp / "q15_oor.txt"
        write_utf8_lf_text(p, q15_hdr + "\n" + " ".join(str(v) for v in bad) + "\n")
        _expect_raises("Q15 out-of-range label", lambda: verify_l21_ball(p, 15, 25, verbose=False))

        # 1d. Header span mismatch
        p = tmp / "q15_hdr.txt"
        write_utf8_lf_text(p, "EXPLICIT 15 24\n" + q15_body + "\n")
        _expect_raises("Q15 header mismatch", lambda: verify_l21_ball(p, 15, 25, verbose=False))

        # 1e. CRLF, NUL, U+2028, and non-canonical int in witness
        p_crlf = tmp / "q15_crlf.txt"
        p_crlf.write_bytes(q15_raw.replace("\n", "\r\n").encode("utf-8"))
        _expect_raises("Q15 CRLF rejection", lambda: verify_l21_ball(p_crlf, 15, 25, verbose=False))

        p_nul = tmp / "q15_nul.txt"
        p_nul.write_bytes((q15_hdr + "\x00\n" + q15_body + "\n").encode("utf-8"))
        _expect_raises("Q15 NUL rejection", lambda: verify_l21_ball(p_nul, 15, 25, verbose=False))

        p_ls = tmp / "q15_ls.txt"
        p_ls.write_bytes((q15_hdr + "\u2028" + q15_body + "\n").encode("utf-8"))
        _expect_raises("Q15 U+2028 rejection", lambda: verify_l21_ball(p_ls, 15, 25, verbose=False))

        p_noncanon = tmp / "q15_noncanon.txt"
        toks = q15_body.split(" ")
        toks[0] = "00"
        write_utf8_lf_text(p_noncanon, q15_hdr + "\n" + " ".join(toks) + "\n")
        _expect_raises("Q15 non-canonical int", lambda: verify_l21_ball(p_noncanon, 15, 25, verbose=False))

        # 1f. Q8^2 square-coloring violation
        q8_raw = read_utf8_lf_text(witnesses_dir / "witness_Q8_sq_13col.txt")
        q8_hdr, q8_body = split_lf_lines(q8_raw, "Q8_sq_13col")
        q8_vals = [int(t) for t in q8_body.split(" ")]
        q8_vals[3] = q8_vals[0]
        p_q8 = tmp / "q8_bad.txt"
        write_utf8_lf_text(p_q8, q8_hdr + "\n" + " ".join(str(v) for v in q8_vals) + "\n")
        _expect_raises("Q8^2 d=2 violation", lambda: verify_q2_ball(p_q8, 8, 13, verbose=False))

        # 1g. Cross-file Modular Parity Product desync (swap Q9 colors 0 and 1, keep Q16 fixed)
        _, q9_cols = verify_q2_ball_with_colors(
            witnesses_dir / "witness_Q9_sq_14col.txt", 9, 14, verbose=False
        )
        _, q16_lbls = verify_l21_ball_with_labels(
            witnesses_dir / "witness_Q16_S27.txt", 16, 27, verbose=False
        )
        q9_swapped = [1 if c == 0 else (0 if c == 1 else c) for c in q9_cols]
        _expect_raises(
            "Q9/Q16 parity-product desync",
            lambda: verify_parity_product_witness(
                q9_swapped, 3, 28, q16_lbls, "selftest Q9 swap -> Q16"
            ),
        )

        # 2. Strict JSON controls
        _expect_raises("JSON duplicate key", lambda: parse_strict_json_text('{"a": 1, "a": 2}\n'))
        _expect_raises("JSON -0 int", lambda: parse_strict_json_text('{"a": -0}\n'))
        _expect_raises("JSON -0.0 float", lambda: parse_strict_json_text('{"a": -0.0}\n'))
        _expect_raises("JSON float overflow", lambda: parse_strict_json_text('{"a": 1e400}\n'))
        _expect_raises("JSON float underflow", lambda: parse_strict_json_text('{"a": 1e-400}\n'))
        _expect_raises("JSON NaN constant", lambda: parse_strict_json_text('{"a": NaN}\n'))
        _expect_raises("JSON Infinity constant", lambda: parse_strict_json_text('{"a": Infinity}\n'))
        _expect_raises("JSON unpaired surrogate", lambda: parse_strict_json_text('{"a": "\\uD800"}\n'))
        _expect_raises("JSON decoded NUL", lambda: parse_strict_json_text('{"a": "\\u0000"}\n'))
        _expect_raises("JSON key surrogate", lambda: parse_strict_json_text('{"\\uD800": 1}\n'))
        _expect_raises("JSON key NUL", lambda: parse_strict_json_text('{"a\\u0000": 1}\n'))

        # 3. .zenodo.json controls
        z_base = load_strict_json(repo_root / ".zenodo.json")
        z_bad_ver = dict(z_base)
        z_bad_ver["version"] = "v1.0.0"
        p_zv = tmp / "zenodo_ver.json"
        write_utf8_lf_text(p_zv, dump_strict_json(z_bad_ver))
        _expect_raises("Zenodo wrong version", lambda: validate_zenodo_json(p_zv))

        z_extra = dict(z_base)
        z_extra["extra_field"] = "unexpected"
        p_ze = tmp / "zenodo_extra.json"
        write_utf8_lf_text(p_ze, dump_strict_json(z_extra))
        _expect_raises("Zenodo extra key", lambda: validate_zenodo_json(p_ze))

        z_orcid = copy.deepcopy(z_base)
        z_orcid["creators"][0]["orcid"] = "0009-0002-3379-4541"
        p_zo = tmp / "zenodo_orcid.json"
        write_utf8_lf_text(p_zo, dump_strict_json(z_orcid))
        _expect_raises("Zenodo bad ORCID checksum", lambda: validate_zenodo_json(p_zo))

        z_bad_delta = copy.deepcopy(z_base)
        z_bad_delta["description"] = z_bad_delta["description"].replace(
            "published bound 30 by 5", "published bound 30 by 99"
        )
        p_zd = tmp / "zenodo_bad_delta.json"
        write_utf8_lf_text(p_zd, dump_strict_json(z_bad_delta))
        _expect_raises("Zenodo wrong improvement delta", lambda: validate_zenodo_json(p_zd))

        z_bad_q34 = copy.deepcopy(z_base)
        z_bad_q34["description"] = z_bad_q34["description"].replace(
            "lambda(Q_34) <= 55", "lambda(Q_34) <= 550"
        )
        p_zq34 = tmp / "zenodo_bad_q34.json"
        write_utf8_lf_text(p_zq34, dump_strict_json(z_bad_q34))
        _expect_raises("Zenodo prefix-extended Q34 bound", lambda: validate_zenodo_json(p_zq34))

        z_bad_title = copy.deepcopy(z_base)
        z_bad_title["title"] = z_bad_title["title"].replace(
            "lambda(Q_15) <= 25", "lambda(Q_15) <= 250"
        )
        p_zt = tmp / "zenodo_bad_title.json"
        write_utf8_lf_text(p_zt, dump_strict_json(z_bad_title))
        _expect_raises("Zenodo prefix-extended title bound", lambda: validate_zenodo_json(p_zt))

        # 4. CSV controls (records.csv and dead_end_ledger.csv)
        rec_raw = read_utf8_lf_text(repo_root / "data" / "records.csv")
        rec_lines = split_lf_lines(rec_raw, "records.csv")

        p_rec_num = tmp / "rec_num.csv"
        write_utf8_lf_text(p_rec_num, rec_raw.replace("15,18,30,25,-5,", "15,18,30,24,-6,", 1))
        _expect_raises(
            "records.csv numeric mutation",
            lambda: validate_records_csv(p_rec_num, verified_witnesses=verified),
        )

        p_rec_swap = tmp / "rec_swap.csv"
        swapped = list(rec_lines)
        swapped[1], swapped[2] = swapped[2], swapped[1]
        write_utf8_lf_text(p_rec_swap, "\n".join(swapped) + "\n")
        _expect_raises(
            "records.csv swapped rows",
            lambda: validate_records_csv(p_rec_swap, verified_witnesses=verified),
        )

        p_rec_prose = tmp / "rec_prose.csv"
        write_utf8_lf_text(p_rec_prose, rec_raw.replace("CALIBRATED_EXACT", "CALIBRATED_FAKE", 1))
        _expect_raises(
            "records.csv prose mutation",
            lambda: validate_records_csv(p_rec_prose, verified_witnesses=verified),
        )

        p_rec_emb = tmp / "rec_emb.csv"
        write_utf8_lf_text(p_rec_emb, rec_raw.replace("CALIBRATED_EXACT", '"CALIBRATED\nEXACT"', 1))
        _expect_raises(
            "records.csv embedded newline",
            lambda: validate_records_csv(p_rec_emb, verified_witnesses=verified),
        )

        p_rec_crlf = tmp / "rec_crlf.csv"
        p_rec_crlf.write_bytes(rec_raw.replace("\n", "\r\n").encode("utf-8"))
        _expect_raises(
            "records.csv CRLF rejection",
            lambda: validate_records_csv(p_rec_crlf, verified_witnesses=verified),
        )

        led_raw = read_utf8_lf_text(repo_root / "data" / "dead_end_ledger.csv")
        p_led = tmp / "ledger_mut.csv"
        write_utf8_lf_text(p_led, led_raw.replace("EXHAUSTIVE_O_V2_PASS", "EXHAUSTIVE_FAKE", 1))
        _expect_raises(
            "dead_end_ledger.csv mutation",
            lambda: validate_dead_end_ledger_csv(p_led, verified_witnesses=verified),
        )

        # 5. Subprocess -B and -O/-OO flag propagation check
        cmd = [sys.executable, *python_flag_args(), "-c", "import sys; print(sys.flags.optimize)"]
        proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
        _require(proc.returncode == 0, f"Flag propagation probe failed: {proc.stderr}")
        _require(
            proc.stdout.strip() == str(sys.flags.optimize),
            f"Optimize flag mismatch: expected {sys.flags.optimize}, got {proc.stdout.strip()!r}",
        )

    print("[PASS] ALL INDEPENDENT VERIFIER SELFTESTS PASSED.")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Independent neighborhood-ball Python verifier.")
    parser.add_argument(
        "--repo-root",
        type=Path,
        default=None,
        help="Path to repository root (defaults to parent of verification/).",
    )
    parser.add_argument(
        "--witnesses-dir",
        type=Path,
        default=None,
        help="Path to witnesses directory (defaults to <repo-root>/witnesses).",
    )
    parser.add_argument(
        "--selftest",
        action="store_true",
        help="Pre-validate all shipped artifacts, then run hostile mutation self-tests.",
    )
    args = parser.parse_args(argv)
    repo_root, wdir = resolve_repo_paths(Path(__file__), args.repo_root, args.witnesses_dir)

    if args.selftest:
        run_selftest(repo_root, wdir)
        return 0

    verify_repository(repo_root, wdir, verbose=True)
    print("ALL INDEPENDENT PYTHON CHECKS PASSED.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
