#!/usr/bin/env python3
"""Rigorous bounds on Tromp's halting probability of binary lambda calculus (#449, section 7).

The universal machine is Tromp's ``U`` (``BLC.tex``, "Binary Lambda Calculus and
Combinatory Logic"): a program is the code of a de Bruijn term (``1^(n+1) 0`` for the
index ``n``, ``00`` for an abstraction, ``01`` for an application) followed by the data it
reads; ``U`` applies the term to the rest of the input, a list of booleans
``<b_1, <b_2, ...>>`` with ``<P, Q> = \\z. z P Q``, ``0 -> \\x y. x`` and ``1 -> \\x y. y``,
and a free index diverges when it is used. The program ``p`` halts when
``U (p : z) = <M, z>`` for some term ``M``: the result is a pair whose second component is
exactly the rest of the input (Tromp, "Future Research").
``Omega_lambda`` is the measure of the halting programs.

Every infinite bit stream is explored lazily: a bit is read only when the head reduction
needs the top constructor of a subterm of the code that is not parsed yet, or the value of
an input bit. Subterms and input bits read in any order are independent fair bits, so a
leaf of the exploration reached after ``d`` reads has measure ``2^-d``. A leaf is

* ``HALT``: the head normal form of the result is ``\\f. f X Y`` and the weak head normal
  form of ``Y`` is the deepest tail of the input, never applied;
* ``FAIL``: a free index reaches the head, the result has another head normal form shape,
  ``Y`` reduces to anything else, or the machine state repeats (a loop);
* ``UNDECIDED``: the branch needs more than ``L`` bits or more than ``T`` reduction steps.

The ``HALT`` measure is a lower bound ``L_T`` of ``Omega_lambda`` and ``1 - FAIL`` an upper
bound ``U_T``; both are dyadic rationals with denominator ``2^L``.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
import time
from collections.abc import Callable
from dataclasses import dataclass, field
from fractions import Fraction
from itertools import product
from pathlib import Path
from typing import Any

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import ceexp  # noqa: E402

# Term tags. Terms are tuples: (VAR, n), (LAM, body), (APP, f, a), (META, id, depth),
# (SYM, m) the input after m bits, (BIT, k) the k-th input bit, (FVAR,) the variable of the
# abstraction of the result.
VAR, LAM, APP, META, SYM, BIT, FVAR = range(7)
Term = tuple[Any, ...]
TRUE = (LAM, (LAM, (VAR, 1)))
FALSE = (LAM, (LAM, (VAR, 0)))
FVAR_CLOSURE = ((FVAR,), None)

# Results of the machine.
NEED_META, NEED_BIT, WHNF, STUCK, FAIL, TIMEOUT = range(6)
HALT, UNDECIDED_STEPS, UNDECIDED_BITS = "halt", "undecided_steps", "undecided_bits"


@dataclass(slots=True)
class World:
    """What one branch has read: parsed subterms, input bits, and its counters."""

    metas: dict[int, Term] = field(default_factory=dict)
    partial: dict[int, int] = field(default_factory=dict)
    bits: dict[int, int] = field(default_factory=dict)
    next_meta: int = 1
    reads: int = 0
    steps: int = 0
    deepest: int = 0

    def copy(self) -> World:
        return World(dict(self.metas), dict(self.partial), dict(self.bits), self.next_meta, self.reads, self.steps, self.deepest)


_SYMS: list[Term] = []
_BITS: list[Term] = []


def _sym(m: int) -> Term:
    while len(_SYMS) <= m:
        _SYMS.append((SYM, len(_SYMS)))
        _BITS.append((BIT, len(_BITS)))
    return _SYMS[m]


def _same(a: object, b: object, budget: int = 256) -> bool:
    """Structural equality of two machine states, iterative and bounded: ``False`` when the
    comparison would visit more than ``budget`` pairs (a missed loop is only undecided)."""
    pending = [(a, b)]
    while pending:
        x, y = pending.pop()
        if x is y:
            continue
        budget -= 1
        if budget < 0 or not isinstance(x, tuple) or not isinstance(y, tuple) or len(x) != len(y):
            return False
        for u, v in zip(x, y):
            if u is not v:
                if type(u) is tuple:
                    pending.append((u, v))
                elif u != v:
                    return False
    return True


def run(term: Term, env: Term | None, stack: Term | None, world: World, budget: int) -> Term:
    """Head-reduce the closure ``(term, env)`` applied to ``stack`` until it needs a bit, reaches a
    weak head normal form, gets stuck on the variable of the result, fails or times out.
    Returns ``(outcome, term, env, stack)``; the state of a ``NEED_*`` resumes the same step."""
    metas, bits = world.metas, world.bits
    steps = world.steps
    seen_term, seen_env, seen_stack, seen_at, horizon = None, None, None, steps, 1
    while True:
        tag = term[0]
        if tag == APP:
            arg = term[2]
            if arg[0] == VAR:  # push the closure the variable denotes: keeps loops visible
                e = env
                for _ in range(arg[1]):
                    e = e[1]  # type: ignore[index]
                stack = (e[0], stack)  # type: ignore[index]
            else:
                stack = ((arg, env), stack)
            term = term[1]
        elif tag == LAM:
            if stack is None:
                world.steps = steps
                return WHNF, term, env, None
            closure, stack = stack
            env = (closure, env)
            term = term[1]
            steps += 1
            if steps > budget:
                world.steps = steps
                return TIMEOUT, term, env, stack
            if (
                term is seen_term
                and (stack is seen_stack or (stack is not None and seen_stack is not None and stack[0][0] is seen_stack[0][0]))
                and (env is seen_env or (env is not None and seen_env is not None and env[0][0] is seen_env[0][0]))
                and _same(stack, seen_stack)
                and _same(env, seen_env)
            ):
                world.steps = steps
                return FAIL, term, env, stack
            if steps - seen_at >= horizon:  # Brent: move the checkpoint at doubling intervals
                seen_term, seen_env, seen_stack, seen_at, horizon = term, env, stack, steps, horizon * 2
        elif tag == VAR:
            e = env
            for _ in range(term[1]):
                e = e[1]  # type: ignore[index]
            term, env = e[0]  # type: ignore[index]
        elif tag == META:
            expansion = metas.get(term[1])
            if expansion is None:
                world.steps = steps
                return NEED_META, term, env, stack
            term = expansion
        elif tag == SYM:
            if stack is None:
                world.steps = steps
                return WHNF, term, env, None
            m = term[1] + 1
            closure, stack = stack
            if m > world.deepest:
                world.deepest = m
            stack = ((_BITS[m] if m < len(_BITS) else _sym(m) and _BITS[m], None), ((_SYMS[m], None), stack))
            term, env = closure
            steps += 1
            if steps > budget:
                world.steps = steps
                return TIMEOUT, term, env, stack
        elif tag == BIT:
            value = bits.get(term[1])
            if value is None:
                if stack is None:  # a boolean in weak head normal form: both values fail
                    world.steps = steps
                    return FAIL, term, env, None
                world.steps = steps
                return NEED_BIT, term, env, stack
            term, env = (TRUE if value == 0 else FALSE), None
        else:  # FVAR: stuck on the variable of the result
            world.steps = steps
            return STUCK, term, env, stack


def _read_meta(world: World, meta: Term, bit: int) -> Term | None | bool:
    """Feed one code bit to the parse of ``meta``. Returns its expansion once known, ``None``
    while more bits are needed, and ``False`` for a free index (which diverges once used)."""
    ident, depth = meta[1], meta[2]
    state = world.partial.get(ident)
    if state is None:  # no bit yet
        world.partial[ident] = -1 if bit == 0 else 1
        if bit == 1 and depth == 0:
            return False  # index >= 0 at depth 0
        return None
    if state == -1:  # read "0": "00" abstraction, "01" application
        del world.partial[ident]
        if bit == 0:
            child = world.next_meta
            world.next_meta += 1
            expansion: Term = (LAM, (META, child, depth + 1))
        else:
            left, right = world.next_meta, world.next_meta + 1
            world.next_meta += 2
            expansion = (APP, (META, left, depth), (META, right, depth))
        world.metas[ident] = expansion
        return expansion
    # state = number of 1s read: the index is at least state - 1
    if bit == 0:
        del world.partial[ident]
        expansion = (VAR, state - 1)
        world.metas[ident] = expansion
        return expansion
    if state >= depth:  # the index is at least depth: free
        return False
    world.partial[ident] = state + 1
    return None


@dataclass
class Tally:
    """Leaves by number of bits read."""

    max_bits: int
    halt: list[int] = field(default_factory=list)
    fail: list[int] = field(default_factory=list)
    undecided_steps: list[int] = field(default_factory=list)
    undecided_bits: int = 0
    steps: int = 0
    nodes: int = 0

    def __post_init__(self) -> None:
        n = self.max_bits + 1
        self.halt, self.fail, self.undecided_steps = [0] * n, [0] * n, [0] * n

    def mass(self, counts: list[int]) -> int:
        """The measure of these leaves in units of ``2^-max_bits``."""
        return sum(c << (self.max_bits - d) for d, c in enumerate(counts))

    def bounds(self) -> tuple[int, int]:
        """``(L_T, U_T)`` in units of ``2^-max_bits``."""
        low = self.mass(self.halt)
        return low, (1 << self.max_bits) - self.mass(self.fail)

    def check_total(self) -> None:
        total = self.mass(self.halt) + self.mass(self.fail) + self.mass(self.undecided_steps) + self.undecided_bits
        if total != 1 << self.max_bits:
            raise AssertionError(f"leaves cover {total} of {1 << self.max_bits}")


def explore(
    max_bits: int,
    max_steps: int,
    prefix: tuple[int, ...] = (),
    on_leaf: Callable[[str, World], None] | None = None,
) -> Tally:
    """Explore every stream whose first reads are ``prefix`` up to ``max_bits`` reads and
    ``max_steps`` reduction steps per branch; ``on_leaf(kind, world)`` sees every ``HALT`` and
    ``FAIL`` leaf that is counted, with what its branch read.

    The ``2^r`` prefixes of length ``r`` partition the streams exactly: a leaf decided after
    ``j < r`` reads lies under ``2^(r-j)`` prefixes and is counted only under the one that
    continues with zeros."""
    if len(prefix) > max_bits:
        raise ValueError("the prefix is longer than max_bits")
    _sym(max_bits + 2)
    tally = Tally(max_bits)
    early_ok = [not any(prefix[j:]) for j in range(len(prefix) + 1)]
    root = World()
    # (world, phase, term, env, stack); phase 1: the result, 2: under its abstraction, 3: Y.
    tasks: list[tuple[World, int, Term, Term | None, Term | None]] = [
        (root, 1, (META, 0, 0), None, ((_SYMS[0], None), None))
    ]
    def leaf(counts: list[int], world: World) -> None:
        reads = world.reads
        if reads >= len(prefix) or early_ok[reads]:
            counts[reads] += 1
            if on_leaf is not None and counts is not tally.undecided_steps:
                on_leaf(HALT if counts is tally.halt else "fail", world)

    while tasks:
        world, phase, term, env, stack = tasks.pop()
        tally.nodes += 1
        while True:
            before = world.steps
            outcome, term, env, stack = run(term, env, stack, world, max_steps)
            tally.steps += world.steps - before
            if outcome == NEED_META or outcome == NEED_BIT:
                if world.reads == max_bits:
                    tally.undecided_bits += 1  # max_bits >= len(prefix): never early
                    break
                forced = prefix[world.reads] if world.reads < len(prefix) else None
                for bit in (1, 0):
                    if forced is not None and bit != forced:
                        continue
                    child = world.copy() if forced is None and bit == 1 else world
                    child.reads += 1
                    if outcome == NEED_BIT:
                        child.bits[term[1]] = bit
                    elif _read_meta(child, term, bit) is False:
                        leaf(tally.fail, child)
                        continue
                    tasks.append((child, phase, term, env, stack))
                break
            if outcome == FAIL:
                leaf(tally.fail, world)
                break
            if outcome == TIMEOUT:
                leaf(tally.undecided_steps, world)
                break
            tag = term[0]
            if outcome == WHNF and tag == LAM:
                if phase == 1:  # the result is an abstraction: look under it
                    phase, term, env, stack = 2, term[1], (FVAR_CLOSURE, env), None
                    continue
                leaf(tally.fail, world)  # two abstractions, or Y is an abstraction
                break
            if outcome == WHNF:  # an input tail S_m
                m = term[1]
                if phase == 1:  # the result is S_m = <b_(m+1), S_(m+1)>
                    if m + 1 > world.deepest:
                        world.deepest = m + 1
                    leaf(tally.halt if m + 1 == world.deepest else tally.fail, world)
                elif phase == 3:
                    leaf(tally.halt if m == world.deepest else tally.fail, world)
                else:
                    leaf(tally.fail, world)  # a pair under the abstraction
                break
            # STUCK on the variable f of the result
            if phase == 2 and stack is not None and stack[1] is not None and stack[1][1] is None:
                y = stack[1][0]
                phase, term, env, stack = 3, y[0], y[1], None
                continue
            leaf(tally.fail, world)
            break
    return tally


# --- Campaign: partitions, manifest, report ------------------------------------------------

SCHEMA = "ceexp.campaign.omega-blc.v1"
PREFIX_TAG = b"ceexp:campaign:omega-blc:v1:"
EXPANSIONS = ("continued_fraction", "engel", "pierce", "luroth")


def _digest(kind: str, payload: object) -> str:
    text = json.dumps(payload, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(PREFIX_TAG + kind.encode() + b":" + text.encode()).hexdigest()


def bounds_by_level(tally: Tally) -> list[tuple[int, Fraction, Fraction]]:
    """``(L', L_T, U_T)`` for every ``L' <= L`` from one exploration: the leaves at depth
    ``d <= L'`` are those of the exploration stopped at ``L'``."""
    out = []
    halt = fail = 0
    for level in range(tally.max_bits + 1):
        halt += tally.halt[level] << (tally.max_bits - level)
        fail += tally.fail[level] << (tally.max_bits - level)
        scale = 1 << tally.max_bits
        out.append((level, Fraction(halt, scale), Fraction(scale - fail, scale)))
    return out


def _body(record: dict[str, Any]) -> dict[str, Any]:
    return {key: record[key] for key in ("prefix", "halt", "fail", "undecided_steps", "undecided_bits", "nodes", "steps")}


def partition_record(max_bits: int, max_steps: int, prefix: tuple[int, ...]) -> dict[str, Any]:
    """Explore one prefix; its time is recorded beside its digest, not in it."""
    start = time.perf_counter()
    tally = explore(max_bits, max_steps, prefix)
    body = {
        "prefix": "".join(map(str, prefix)),
        "halt": tally.halt,
        "fail": tally.fail,
        "undecided_steps": tally.undecided_steps,
        "undecided_bits": tally.undecided_bits,
        "nodes": tally.nodes,
        "steps": tally.steps,
    }
    return {**body, "sha256": _digest("partition", {"max_bits": max_bits, "max_steps": max_steps, **body}),
            "seconds": round(time.perf_counter() - start, 3)}


def merge(max_bits: int, records: list[dict[str, Any]]) -> Tally:
    tally = Tally(max_bits)
    for record in records:
        for name in ("halt", "fail", "undecided_steps"):
            counts = getattr(tally, name)
            for d, c in enumerate(record[name]):
                counts[d] += c
        tally.undecided_bits += record["undecided_bits"]
        tally.nodes += record["nodes"]
        tally.steps += record["steps"]
    tally.check_total()
    return tally


def certify(low: Fraction, high: Fraction) -> dict[str, list[int]]:
    """The terms of each expansion common to every real of ``[low, high]`` (ceexp certificates,
    each checked again by ``verify_certificate``)."""
    out = {}
    for name in EXPANSIONS:
        certificate = ceexp.certify_rational_interval(name, low, high)
        if not ceexp.verify_certificate(certificate).ok:
            raise ArithmeticError(f"the certificate of {name} does not verify")
        out[name] = [int(t) for t in certificate.terms]
    return out


def dumps(payload: dict[str, Any]) -> str:
    """JSON with one line per element of each top-level list (partitions, bricks, levels)."""
    keys = sorted(payload)
    lines = ["{"]
    for i, key in enumerate(keys):
        value, comma = payload[key], "," if i < len(keys) - 1 else ""
        if isinstance(value, list) and value:
            items = [json.dumps(v, sort_keys=True, separators=(",", ":")) for v in value]
            lines.append(f" {json.dumps(key)}: [")
            lines += [f"  {item}," for item in items[:-1]] + [f"  {items[-1]}", f" ]{comma}"]
        else:
            lines.append(f" {json.dumps(key)}: {json.dumps(value, sort_keys=True)}{comma}")
    return "\n".join(lines + ["}"]) + "\n"


def write_atomically(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(dumps(payload), encoding="utf-8")
    os.replace(temporary, path)


def run_campaign(max_bits: int, max_steps: int, split: int, manifest_path: Path | None = None, workers: int = 1) -> dict[str, Any]:
    """Explore the ``2^split`` prefixes (or resume the ones a manifest already holds), merge
    them, and record the bounds of every level and the certified expansions of the last."""
    prefixes = list(product((0, 1), repeat=split))
    done: dict[str, dict[str, Any]] = {}
    if manifest_path is not None and manifest_path.is_file():
        old = json.loads(manifest_path.read_text(encoding="utf-8"))
        if (old.get("schema"), old.get("max_bits"), old.get("max_steps"), old.get("split")) == (SCHEMA, max_bits, max_steps, split):
            for record in old.get("partitions", []):
                if record.get("sha256") == _digest("partition", {"max_bits": max_bits, "max_steps": max_steps, **_body(record)}):
                    done[record["prefix"]] = record
    manifest: dict[str, Any] = {"schema": SCHEMA, "max_bits": max_bits, "max_steps": max_steps, "split": split,
                                "ceexp_version": ceexp.__version__, "partitions": []}

    last_save = [time.monotonic()]

    def save(force: bool = False) -> None:  # at most every 30 s: the manifest grows with the partitions
        if manifest_path is not None and (force or time.monotonic() - last_save[0] >= 30):
            manifest["partitions"] = [done[k] for k in sorted(done)]
            write_atomically(manifest_path, manifest)
            last_save[0] = time.monotonic()

    pending = [p for p in prefixes if "".join(map(str, p)) not in done]
    if workers <= 1:
        for prefix in pending:
            record = partition_record(max_bits, max_steps, prefix)
            done[record["prefix"]] = record
            save()
    else:
        from concurrent.futures import ProcessPoolExecutor, as_completed

        with ProcessPoolExecutor(max_workers=workers) as pool:
            futures = [pool.submit(partition_record, max_bits, max_steps, prefix) for prefix in pending]
            for future in as_completed(futures):
                record = future.result()
                done[record["prefix"]] = record
                if record["nodes"] >= 10_000:
                    print(f"prefix {record['prefix']}: {record['nodes']:,} nodes, {record['seconds']} s", flush=True)
                save()
    save(force=True)
    manifest["partitions"] = [done[k] for k in sorted(done)]
    manifest["workers"] = workers
    return finish(manifest)


def finish(manifest: dict[str, Any]) -> dict[str, Any]:
    """Merge the partitions of a manifest and fill the bounds of every level, the undecided
    measure, the certified expansions and the digest; recomputes all of it from the partitions."""
    max_bits, max_steps, split = manifest["max_bits"], manifest["max_steps"], manifest["split"]
    records = manifest["partitions"]
    if sorted(r["prefix"] for r in records) != ["".join(map(str, p)) for p in product((0, 1), repeat=split)]:
        raise ValueError("the partitions are not the prefixes of the split")
    for record in records:
        if record["sha256"] != _digest("partition", {"max_bits": max_bits, "max_steps": max_steps, **_body(record)}):
            raise ValueError(f"partition {record['prefix']} does not match its digest")
    tally = merge(max_bits, records)
    levels = bounds_by_level(tally)
    low, high = levels[-1][1], levels[-1][2]
    manifest["levels"] = [[level, str(lo), str(hi)] for level, lo, hi in levels]
    manifest["bounds"] = {"low": str(low), "high": str(high), "width": str(high - low)}
    manifest["undecided"] = {"bits": str(Fraction(tally.undecided_bits, 1 << max_bits)),
                             "steps": str(Fraction(tally.mass(tally.undecided_steps), 1 << max_bits))}
    manifest["nodes"], manifest["steps"] = tally.nodes, tally.steps
    manifest["certified"] = certify(low, high)
    manifest["seconds"] = round(sum(r.get("seconds", 0) for r in records), 3)
    manifest.pop("sha256", None)
    volatile = {"ceexp_version", "seconds", "workers", "partitions"}
    manifest["sha256"] = _digest("manifest", {k: v for k, v in manifest.items() if k not in volatile}
                                 | {"partitions": [_body(r) for r in records]})
    return manifest


def render_report(manifest: dict[str, Any]) -> str:
    max_bits, max_steps = manifest["max_bits"], manifest["max_steps"]
    low, high = Fraction(manifest["bounds"]["low"]), Fraction(manifest["bounds"]["high"])
    lines = [
        "# Bounds on Tromp's halting probability of binary lambda calculus (#449, section 7)",
        "",
        f"Every input stream explored lazily up to {max_bits} bits read and {max_steps:,} reduction steps per "
        f"branch with `scripts/omega_blc.py` (ceexp {manifest.get('ceexp_version', '?')}), in "
        f"{len(manifest['partitions'])} partitions by the first {manifest['split']} bits: "
        f"{manifest['nodes']:,} nodes, {manifest['steps']:,} steps, {manifest['seconds']:,} s of work.",
        "",
        f"- **Lower bound** `L_T = {low}` = {float(low):.9f}",
        f"- **Upper bound** `U_T = {high}` = {float(high):.9f}",
        f"- Width {float(high - low):.9f}: {float(Fraction(manifest['undecided']['bits'])):.9f} needs more than "
        f"{max_bits} bits, {float(Fraction(manifest['undecided']['steps'])):.9f} more than {max_steps:,} steps.",
        "",
        "Tromp's table bounds it by `.000100011 < Omega_lambda < .0010101` (binary), 0.068359 to 0.164063.",
        "",
        "## The machine",
        "",
        "Tromp's universal machine `U` of binary lambda calculus: a program is the code of a de Bruijn term "
        "(`1^(n+1) 0` for the index `n`, `00` for an abstraction, `01` for an application) followed by the data it "
        "reads, `U` applies the term to the rest of the input, a list of booleans (`0` is `\\x y. x`, `1` is "
        "`\\x y. y`), and a free index diverges when used. A program halts when `U (p : z) = <M, z>`: the result "
        "is a pair whose second component is exactly the input left unread. Each stream is explored lazily, a bit "
        "read only when the head reduction needs it, so a leaf after `d` reads has measure `2^-d`: `HALT` when the "
        "head normal form is `\\f. f X Y` and `Y` reduces to the deepest tail of the input, never applied; `FAIL` "
        "when a free index reaches the head, the shape is any other, `Y` reduces to anything else, or the machine "
        "repeats a state; undecided past the bits or steps above. `L_T` is the measure of `HALT`, `U_T` one minus "
        "that of `FAIL`. `tests/test_omega_blc.py` checks the halting programs of Tromp's table and confirms every "
        "`HALT` and `FAIL` leaf of small explorations with an independent normal-order reducer.",
        "",
        "## Certified expansions of every real in [L_T, U_T]",
        "",
        "| Expansion | Terms |",
        "| :--- | :--- |",
    ]
    lines += [f"| {name} | {manifest['certified'][name] or 'none'} |" for name in EXPANSIONS]
    first, last = int(1 / high), int(1 / low)  # floor(1/U_T) <= a_1 <= floor(1/L_T)
    if first < last:
        between = ", ".join(f"1/{k}" for k in range(first + 1, last + 1))
        lines += ["", f"The first partial quotient lies between {first} and {last}: [L_T, U_T] holds {between}, where "
                  "the first terms of every expansion change."]
    if len(manifest["levels"]) >= 2:
        (_, lo1, hi1), (_, lo2, hi2) = manifest["levels"][-2:]
        lines += [f"From {max_bits - 1} to {max_bits} bits the lower bound rose by {float(Fraction(lo2) - Fraction(lo1)):.2e} "
                  f"and the upper one fell by {float(Fraction(hi1) - Fraction(hi2)):.2e}."]
    lines += ["", "## Bounds by bits read", "", "| Bits | L_T | U_T | Width |", "| ---: | ---: | ---: | ---: |"]
    for level, lo, hi in manifest["levels"]:
        if level >= 4:
            lo_f, hi_f = Fraction(lo), Fraction(hi)
            lines.append(f"| {level} | {float(lo_f):.9f} | {float(hi_f):.9f} | {float(hi_f - lo_f):.9f} |")
    lines += ["", f"Digest of the manifest: `{manifest['sha256']}`."]
    return "\n".join(lines) + "\n"


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--bits", type=int, required=True, help="L, the bits read per branch")
    parser.add_argument("--steps", type=int, default=1000, help="T, the reduction steps per branch")
    parser.add_argument("--split", type=int, default=6, help="partitions by the first SPLIT bits")
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--out", type=Path, help="directory of manifest.json and report.md")
    args = parser.parse_args(argv)
    path = args.out / "manifest.json" if args.out else None
    manifest = run_campaign(args.bits, args.steps, args.split, path, args.workers)
    if args.out is not None:
        write_atomically(path, manifest)  # type: ignore[arg-type]
        (args.out / "report.md").write_text(render_report(manifest), encoding="utf-8")
    print(f"[{manifest['bounds']['low']}, {manifest['bounds']['high']}] certified {manifest['certified']}")


if __name__ == "__main__":
    main()
