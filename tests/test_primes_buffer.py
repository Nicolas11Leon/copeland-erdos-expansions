"""``primes_up_to_buffer`` (#352): the primes of ``primes_up_to`` as a read-only
``memoryview`` of format ``"Q"``, on the pure-Python path and, when ``ceexp-core`` is
installed, on the Rust one."""

from __future__ import annotations

import unittest

from ceexp import _backend, constant, primes_up_to_buffer

LIMITS = (-5, 0, 1, 2, 3, 4, 30, 31, 97, 1_000, 65_536, 999_983)


class TestPrimesBuffer(unittest.TestCase):
    def check(self, limit: int) -> None:
        view = primes_up_to_buffer(limit)
        self.assertIsInstance(view, memoryview)
        self.assertEqual(view.format, "Q")
        self.assertEqual(view.itemsize, 8)
        self.assertTrue(view.readonly)
        self.assertTrue(view.c_contiguous)
        self.assertEqual(view.tolist(), constant.primes_up_to(limit), limit)

    def test_pure_python(self) -> None:
        with _backend.force_stdlib():
            for limit in LIMITS:
                self.check(limit)

    @unittest.skipUnless(_backend.HAS_RUST, "ceexp-core is not installed")
    def test_rust(self) -> None:
        with _backend.force_backend("rust"):
            for limit in LIMITS:
                self.check(limit)

    def test_the_view_cannot_be_written(self) -> None:
        view = primes_up_to_buffer(100)
        with self.assertRaises(TypeError):
            view[0] = 4


if __name__ == "__main__":
    unittest.main()
