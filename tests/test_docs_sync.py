"""Repository documentation, API signature, and paper index synchronization tests."""
from __future__ import annotations

import inspect
import re
import unittest
from pathlib import Path
from typing import Any

import ceexp

REPO_ROOT = Path(__file__).resolve().parent.parent
API_DOC = REPO_ROOT / "docs" / "api.md"
PAPERS_INDEX = REPO_ROOT / "papers" / "INDEX.yaml"
README_DOC = REPO_ROOT / "README.md"


def _strip_yaml_comment(line: str) -> str:
    """Strip trailing `# ...` comments outside single or double quotes."""
    in_single = False
    in_double = False
    escaped = False
    for idx, ch in enumerate(line):
        if escaped:
            escaped = False
            continue
        if ch == "\\" and in_double:
            escaped = True
            continue
        if ch == "'" and not in_double:
            in_single = not in_single
        elif ch == '"' and not in_single:
            in_double = not in_double
        elif ch == "#" and not in_single and not in_double:
            if idx == 0 or line[idx - 1].isspace():
                return line[:idx]
    return line


def _split_yaml_key_value(text: str) -> tuple[str, str] | None:
    """Split `key: value` outside quotes, returning None if no mapping separator exists."""
    in_single = False
    in_double = False
    for idx, ch in enumerate(text):
        if ch == "'" and not in_double:
            in_single = not in_single
        elif ch == '"' and not in_single:
            in_double = not in_double
        elif ch == ":" and not in_single and not in_double:
            if idx + 1 == len(text) or text[idx + 1].isspace():
                key = text[:idx].strip().strip('"').strip("'")
                val = text[idx + 1 :].strip()
                return key, val
    return None


def _parse_yaml_scalar(raw: str) -> Any:
    """Parse a scalar or inline sequence from a minimal YAML subset."""
    val = raw.strip()
    if not val or val in {"null", "~", "Null", "NULL", "None"}:
        return None
    if val in {"true", "True", "TRUE"}:
        return True
    if val in {"false", "False", "FALSE"}:
        return False
    if val.startswith("[") and val.endswith("]"):
        inner = val[1:-1].strip()
        if not inner:
            return []
        return [_parse_yaml_scalar(part) for part in inner.split(",")]
    if (val.startswith('"') and val.endswith('"')) or (
        val.startswith("'") and val.endswith("'")
    ):
        return val[1:-1]
    if re.fullmatch(r"-?\d+", val):
        return int(val)
    return val


def _is_seq_line(content: str) -> bool:
    return content == "-" or content.startswith("- ")


def _parse_yaml_block(lines: list[tuple[int, str]], idx: int, indent: int) -> tuple[Any, int]:
    """Recursively parse indented YAML mappings and sequences (stdlib only)."""
    if idx >= len(lines):
        return None, idx

    if _is_seq_line(lines[idx][1]):
        seq: list[Any] = []
        while idx < len(lines) and lines[idx][0] == indent and _is_seq_line(lines[idx][1]):
            content = lines[idx][1]
            rest = content[1:].strip()
            idx += 1
            if not rest:
                if idx < len(lines) and lines[idx][0] > indent:
                    item, idx = _parse_yaml_block(lines, idx, lines[idx][0])
                    seq.append(item)
                else:
                    seq.append(None)
                continue

            kv = _split_yaml_key_value(rest)
            if kv is not None:
                key, val_raw = kv
                entry: dict[str, Any] = {}
                key_col = indent + 2
                if not val_raw:
                    if idx < len(lines) and (
                        lines[idx][0] > key_col
                        or (lines[idx][0] == key_col and _is_seq_line(lines[idx][1]))
                    ):
                        entry[key], idx = _parse_yaml_block(lines, idx, lines[idx][0])
                    else:
                        entry[key] = None
                else:
                    entry[key] = _parse_yaml_scalar(val_raw)

                if idx < len(lines) and lines[idx][0] > indent:
                    sub_indent = lines[idx][0]
                    while idx < len(lines) and lines[idx][0] == sub_indent:
                        if _is_seq_line(lines[idx][1]):
                            break
                        sub_kv = _split_yaml_key_value(lines[idx][1])
                        if sub_kv is None:
                            break
                        sub_k, sub_v_raw = sub_kv
                        idx += 1
                        if not sub_v_raw:
                            if idx < len(lines) and (
                                lines[idx][0] > sub_indent
                                or (lines[idx][0] == sub_indent and _is_seq_line(lines[idx][1]))
                            ):
                                entry[sub_k], idx = _parse_yaml_block(
                                    lines, idx, lines[idx][0]
                                )
                            else:
                                entry[sub_k] = None
                        else:
                            entry[sub_k] = _parse_yaml_scalar(sub_v_raw)
                seq.append(entry)
            else:
                seq.append(_parse_yaml_scalar(rest))
        return seq, idx

    mapping: dict[str, Any] = {}
    while idx < len(lines) and lines[idx][0] == indent:
        content = lines[idx][1]
        if _is_seq_line(content):
            break
        kv = _split_yaml_key_value(content)
        if kv is None:
            raise ValueError(f"Unsupported YAML line: {content!r}")
        key, val_raw = kv
        idx += 1
        if not val_raw:
            if idx < len(lines) and (
                lines[idx][0] > indent
                or (lines[idx][0] == indent and _is_seq_line(lines[idx][1]))
            ):
                mapping[key], idx = _parse_yaml_block(lines, idx, lines[idx][0])
            else:
                mapping[key] = None
        else:
            mapping[key] = _parse_yaml_scalar(val_raw)
    return mapping, idx


def _parse_simple_yaml(text: str) -> Any:
    """Parse a clean YAML subset (mappings, sequences, scalars) using stdlib only."""
    lines: list[tuple[int, str]] = []
    for raw_line in text.splitlines():
        cleaned = _strip_yaml_comment(raw_line).rstrip()
        if not cleaned.strip():
            continue
        if cleaned.strip() in {"---", "..."}:
            continue
        indent = len(cleaned) - len(cleaned.lstrip(" "))
        lines.append((indent, cleaned.strip()))
    if not lines:
        return {}
    parsed, _ = _parse_yaml_block(lines, 0, lines[0][0])
    return parsed


def _extract_doc_signature_params(doc_text: str, func_name: str) -> list[str]:
    """Extract parameter names from a `- `func_name(...)`` entry in docs/api.md."""
    pattern = re.compile(rf"^- `{re.escape(func_name)}\(", re.MULTILINE)
    match = pattern.search(doc_text)
    if match is None:
        raise AssertionError(f"Signature for `{func_name}` not found in {API_DOC}")

    start = match.end()
    depth = 1
    in_single = False
    in_double = False
    pos = start
    while pos < len(doc_text) and depth > 0:
        ch = doc_text[pos]
        if ch == "'" and not in_double:
            in_single = not in_single
        elif ch == '"' and not in_single:
            in_double = not in_double
        elif not in_single and not in_double:
            if ch == "(":
                depth += 1
            elif ch == ")":
                depth -= 1
                if depth == 0:
                    break
        pos += 1

    if depth != 0:
        raise AssertionError(f"Unbalanced parentheses in docs/api.md for `{func_name}`")

    raw_params = doc_text[start:pos]
    parts: list[str] = []
    current: list[str] = []
    bracket_depth = 0
    in_single = False
    in_double = False
    for ch in raw_params:
        if ch == "'" and not in_double:
            in_single = not in_single
        elif ch == '"' and not in_single:
            in_double = not in_double
        elif not in_single and not in_double:
            if ch in "([{":
                bracket_depth += 1
            elif ch in ")]}":
                bracket_depth -= 1
            elif ch == "," and bracket_depth == 0:
                parts.append("".join(current))
                current = []
                continue
        current.append(ch)
    if current:
        parts.append("".join(current))

    names: list[str] = []
    for part in parts:
        token = part.strip()
        if not token or token in {"*", "/"}:
            continue
        token = token.lstrip("*")
        name = re.split(r"[:=]", token, maxsplit=1)[0].strip()
        if name:
            names.append(name)
    return names


class TestDocsSync(unittest.TestCase):
    @unittest.skipUnless(
        API_DOC.is_file(),
        "Requires full repository checkout",
    )
    def test_api_md_signatures_match_inspect(self) -> None:
        doc_text = API_DOC.read_text(encoding="utf-8")
        targets = (
            "decimal_zeta_interval",
            "zeta_interval",
            "certify_constant",
            "certify_rational_interval",
        )
        for func_name in targets:
            fn = getattr(ceexp, func_name)
            expected_params = list(inspect.signature(fn).parameters.keys())
            doc_params = _extract_doc_signature_params(doc_text, func_name)
            self.assertEqual(
                doc_params,
                expected_params,
                f"docs/api.md parameters for {func_name} drifted from ceexp.{func_name}",
            )

        for zeta_fn in ("decimal_zeta_interval", "zeta_interval"):
            self.assertIn(
                "max_digits",
                _extract_doc_signature_params(doc_text, zeta_fn),
            )

    @unittest.skipUnless(
        API_DOC.is_file() and PAPERS_INDEX.is_file(),
        "Requires full repository checkout",
    )
    def test_papers_index_and_readme_sync(self) -> None:
        parsed = _parse_simple_yaml(PAPERS_INDEX.read_text(encoding="utf-8"))
        raw_entries = parsed.get("papers", parsed) if isinstance(parsed, dict) else parsed

        entries: list[dict[str, Any]] = []
        if isinstance(raw_entries, dict):
            for key, value in raw_entries.items():
                item = dict(value) if isinstance(value, dict) else {"value": value}
                item.setdefault("id", key)
                entries.append(item)
        elif isinstance(raw_entries, list):
            for value in raw_entries:
                self.assertIsInstance(value, dict)
                entries.append(value)
        else:
            self.fail(f"Unexpected papers/INDEX.yaml root type: {type(raw_entries).__name__}")

        by_id: dict[str, dict[str, Any]] = {}
        for entry in entries:
            pid = str(entry.get("id") or entry.get("paper") or entry.get("key") or "")
            self.assertTrue(pid, f"Missing paper id in entry: {entry!r}")
            self.assertNotIn(pid, by_id, f"Duplicate paper id {pid} in papers/INDEX.yaml")
            by_id[pid] = entry

        expected_ids = {f"P{i}" for i in range(1, 15)}
        self.assertEqual(set(by_id.keys()), expected_ids)

        readme_text = README_DOC.read_text(encoding="utf-8")
        self.assertNotIn("paper9/", readme_text)
        self.assertNotIn("PR #169", readme_text)

        for idx in range(1, 15):
            pid = f"P{idx}"
            entry = by_id[pid]
            self.assertIn(f"Paper {idx}", readme_text)

            for key in ("tex", "tex_path", "source", "md", "markdown"):
                rel = entry.get(key)
                if rel:
                    self.assertTrue(
                        (REPO_ROOT / str(rel)).is_file(),
                        f"{pid} {key} path missing on disk: {rel}",
                    )
                    self.assertIn(
                        str(rel),
                        readme_text,
                        f"{pid} {key} path missing from README.md: {rel}",
                    )

            for key in ("verifier", "verifier_path", "verifiers"):
                val = entry.get(key)
                if not val:
                    continue
                paths = val if isinstance(val, list) else [val]
                for rel in paths:
                    if not rel:
                        continue
                    self.assertTrue(
                        (REPO_ROOT / str(rel)).is_file(),
                        f"{pid} verifier missing on disk: {rel}",
                    )
                    self.assertIn(
                        str(rel),
                        readme_text,
                        f"{pid} verifier missing from README.md: {rel}",
                    )


if __name__ == "__main__":
    unittest.main()
