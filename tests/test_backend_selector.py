"""Backend selection in ``ceexp._backend``: ``CEEXP_BACKEND``, ``force_backend``, ``force_stdlib``.

None of these tests needs the Rust extension. A stand-in object replaces ``ceexp_core``
where the selection logic is under test, and fresh interpreters check the import-time
behaviour: the environment variable, and missing, broken or incompatible extensions.
"""

from __future__ import annotations

import asyncio
import os
import shutil
import subprocess
import sys
import tempfile
import threading
import unittest
from pathlib import Path
from typing import Any
from unittest import mock

from ceexp import _backend, constant

SRC = Path(__file__).resolve().parents[1] / "src"
PROBE = (
    "from ceexp import _backend as b; "
    "print(b.current_backend(), b.HAS_RUST, b.gmpy2 is None, b.RUST_UNAVAILABLE_REASON)"
)


def _probe(backend: str | None, extra_path: str | None = None) -> subprocess.CompletedProcess[str]:
    """Import ceexp in a fresh interpreter with ``CEEXP_BACKEND`` set to ``backend``."""
    env = {k: v for k, v in os.environ.items() if k not in ("CEEXP_BACKEND", "PYTHONPATH")}
    if backend is not None:
        env["CEEXP_BACKEND"] = backend
    paths = [str(SRC)] if extra_path is None else [extra_path, str(SRC)]
    # The parent's own entries go last: a ceexp-core reached through PYTHONPATH stays
    # importable, and SRC and a stand-in extension still come first.
    paths += [p for p in os.environ.get("PYTHONPATH", "").split(os.pathsep) if p]
    env["PYTHONPATH"] = os.pathsep.join(paths)
    return subprocess.run(
        [sys.executable, "-c", PROBE], env=env, capture_output=True, text=True, timeout=120
    )


class _FakeNative:
    """Stand-in for ``ceexp_core`` whose answers are recognisable markers."""

    CONTRACT_VERSION = _backend.NATIVE_CONTRACT

    def primes_up_to(self, limit: int) -> list[int]:
        return [-1]

    def concatenation_digits(self, n_digits: int, base: int) -> bytes:
        return b"\xff" * n_digits

    def copeland_erdos_digits(self, n_digits: int) -> str:
        return "N" * n_digits

    def champernowne_digits(self, n_digits: int, base: int) -> bytes:
        return b"\xfe" * n_digits


class TestForceBackend(unittest.TestCase):
    def setUp(self) -> None:
        self.fake = _FakeNative()
        patcher = mock.patch.object(_backend, "_NATIVE", self.fake)
        patcher.start()
        self.addCleanup(patcher.stop)

    def test_unknown_names_are_rejected(self) -> None:
        with self.assertRaises(ValueError):
            with _backend.force_backend("fast"):
                pass

    def test_rust_requires_the_extension(self) -> None:
        with mock.patch.object(_backend, "_NATIVE", None):
            with self.assertRaises(RuntimeError):
                with _backend.force_backend("rust"):
                    pass

    def test_auto_and_rust_use_the_native_module(self) -> None:
        for name in ("auto", "rust"):
            with _backend.force_backend(name):
                self.assertIs(_backend.native(), self.fake)
                self.assertEqual(_backend.current_backend(), name)

    def test_stdlib_disables_both_accelerators_and_restores_them(self) -> None:
        saved_gmpy2 = _backend.gmpy2
        with self.assertRaises(KeyError):
            with _backend.force_stdlib():
                self.assertIsNone(_backend.native())
                self.assertIsNone(_backend.gmpy2)
                self.assertFalse(_backend.HAS_GMPY2)
                self.assertEqual(_backend.current_backend(), "stdlib")
                raise KeyError("leave the block with an error")
        self.assertIs(_backend.gmpy2, saved_gmpy2)
        with _backend.force_backend("auto"):
            self.assertIs(_backend.native(), self.fake)

    def test_gmpy2_turns_the_native_module_off(self) -> None:
        if not _backend.HAS_GMPY2:
            with self.assertRaises(RuntimeError):
                with _backend.force_backend("gmpy2"):
                    pass
            return
        with _backend.force_backend("gmpy2"):
            self.assertIsNone(_backend.native())
            self.assertIsNotNone(_backend.gmpy2)
        with _backend.force_stdlib():
            with self.assertRaises(RuntimeError):
                with _backend.force_backend("gmpy2"):
                    pass

    def test_selection_is_local_to_each_thread(self) -> None:
        barrier = threading.Barrier(2, timeout=30)
        seen: dict[str, Any] = {}

        def worker(name: str) -> None:
            with _backend.force_backend(name):
                barrier.wait()
                seen[name] = _backend.native()
                barrier.wait()

        threads = [threading.Thread(target=worker, args=(name,)) for name in ("rust", "stdlib")]
        for thread in threads:
            thread.start()
        for thread in threads:
            thread.join(timeout=60)
        self.assertIs(seen["rust"], self.fake)
        self.assertIsNone(seen["stdlib"])

    def test_selection_is_local_to_each_asyncio_task(self) -> None:
        async def worker(name: str) -> Any:
            with _backend.force_backend(name):
                await asyncio.sleep(0)
                found = _backend.native()
                await asyncio.sleep(0)
                return found

        async def main() -> list[Any]:
            return list(await asyncio.gather(worker("rust"), worker("stdlib")))

        self.assertEqual(asyncio.run(main()), [self.fake, None])

    def test_constant_functions_send_only_exact_ints_to_the_native_module(self) -> None:
        with _backend.force_backend("auto"):
            self.assertEqual(constant.copeland_erdos_digits(5), "NNNNN")
            self.assertEqual(constant.copeland_erdos_digits(0), "")
            self.assertEqual(constant.copeland_erdos_digits(True), "2")
            self.assertEqual(constant.concatenation_digits(3, 10), [255, 255, 255])
            self.assertEqual(constant.concatenation_digits(4, 257), [2, 3, 5, 7])
            self.assertEqual(constant.champernowne_digits(2, 256), [254, 254])
            self.assertEqual(constant.champernowne_digits(3, 300), [1, 2, 3])
            self.assertEqual(constant.primes_up_to(10), [-1])
            self.assertEqual(constant.primes_up_to(1), [])
            self.assertEqual(constant.first_primes(1), [-1])
            with self.assertRaises(ValueError):
                constant.concatenation_digits(3, 1)
            with self.assertRaises(TypeError):
                constant.primes_up_to(10.5)  # type: ignore[arg-type]
        with _backend.force_stdlib():
            self.assertEqual(constant.copeland_erdos_digits(5), "23571")
            self.assertEqual(constant.concatenation_digits(3, 10), [2, 3, 5])
            self.assertEqual(constant.primes_up_to(10), [2, 3, 5, 7])


class TestPerTermFunctionsWithoutTheExtension(unittest.TestCase):
    def test_no_kernel_is_asked_for_without_ceexp_core(self) -> None:
        """Without ceexp-core, the functions that run once per term never call call_native().

        That call would return None, and its cost made the pure-Python loops of rad, power
        residues and base conversion up to a third slower than in v2.5.0 (#264). The
        results stay those of the Python code.
        """
        from ceexp.analyzers import detect_patterns
        from ceexp.operators import (
            extinction_mask,
            format_in_base,
            iter_modular_residue,
            mobius_teichmuller_antiseq,
            modular_power_residue,
            rad,
            rad_sequence,
        )

        calls: dict[str, Any] = {
            "rad": lambda: rad(720_720),
            "rad_sequence": lambda: list(rad_sequence(range(1_000, 1_040))),
            "format_in_base": lambda: format_in_base(10**12 + 7, 7),
            "modular_power_residue": lambda: modular_power_residue(5_003, base=3),
            "mobius_teichmuller_antiseq": lambda: mobius_teichmuller_antiseq(5_003, base=3),
            "iter_modular_residue": lambda: list(iter_modular_residue(range(4_096, 4_136), base=3)),
            "extinction_mask": lambda: list(extinction_mask(range(4_096, 4_136), base=10)),
            "detect_patterns": lambda: detect_patterns(list(range(120, 400))),
        }
        with _backend.force_stdlib():
            expected = {name: call() for name, call in calls.items()}
        refuse = mock.Mock(side_effect=AssertionError("call_native() without ceexp-core"))
        with mock.patch.object(_backend, "_NATIVE", None), mock.patch.object(_backend, "call_native", refuse):
            for name, call in calls.items():
                with self.subTest(name):
                    self.assertEqual(call(), expected[name])
        refuse.assert_not_called()


class TestBackendAtImport(unittest.TestCase):
    def test_default_is_auto(self) -> None:
        result = _probe(None)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertTrue(result.stdout.startswith("auto "), result.stdout)

    def test_stdlib_disables_gmpy2_for_the_whole_process(self) -> None:
        result = _probe(" STDLIB ")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertTrue(result.stdout.startswith("stdlib "), result.stdout)
        self.assertEqual(result.stdout.split()[2], "True", result.stdout)

    def test_unknown_value_fails_the_import(self) -> None:
        result = _probe("fastest")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("CEEXP_BACKEND must be one of", result.stderr)

    def test_rust_and_gmpy2_are_honoured_only_when_installed(self) -> None:
        for name, installed in (("rust", _backend.HAS_RUST), ("gmpy2", "gmpy2" in _backend.available_backends())):
            with self.subTest(backend=name):
                result = _probe(name)
                if installed:
                    self.assertEqual(result.returncode, 0, result.stderr)
                    self.assertTrue(result.stdout.startswith(f"{name} "), result.stdout)
                else:
                    self.assertNotEqual(result.returncode, 0)
                    self.assertIn("cannot be honoured", result.stderr)

    def _fake_extension(self, body: str) -> str:
        root = tempfile.mkdtemp(prefix="ceexp-fake-native-")
        self.addCleanup(shutil.rmtree, root, ignore_errors=True)
        package = Path(root) / "ceexp_core"
        package.mkdir()
        (package / "__init__.py").write_text(body, encoding="utf-8")
        return root

    def test_incompatible_extension_is_ignored_by_auto(self) -> None:
        root = self._fake_extension("CONTRACT_VERSION = 999\n")
        result = _probe(None, root)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertTrue(result.stdout.startswith("auto False "), result.stdout)
        self.assertIn("contract 999", result.stdout)
        self.assertNotEqual(_probe("rust", root).returncode, 0)

    def test_broken_extension_is_ignored_by_auto(self) -> None:
        root = self._fake_extension("raise RuntimeError('broken binary')\n")
        result = _probe(None, root)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertTrue(result.stdout.startswith("auto False "), result.stdout)
        self.assertIn("failed to load", result.stdout)
        self.assertNotEqual(_probe("rust", root).returncode, 0)


if __name__ == "__main__":
    unittest.main()
