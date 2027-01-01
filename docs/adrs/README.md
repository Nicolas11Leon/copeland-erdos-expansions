# Architecture Decision Records (ADRs) — `ceexp`

This directory records the architectural, engineering, and scientific-traceability decisions governing `ceexp` and its companion manuscripts.

| ID | Title | Status | Date |
| :--- | :--- | :--- | :--- |
| [ADR-0001](0001-gitflow-qa-main-y-discovery-prs.md) | Gitflow (`feat/* -> qa -> main`), Discovery-Driven PRs, and Research-to-Code Traceability | Accepted | 2026-12-03 |
| [ADR-0002](0002-arquitectura-modular-stdlib-y-aceleracion-gmp.md) | Zero-Dependency Standard-Library Core with Optional GMP (`gmpy2`) Acceleration | Accepted | 2026-12-03 |
| [ADR-0003](0003-puertas-de-calidad-ci-cd-y-oraculos-exactos.md) | Three-Level Quality Gates, Exact Mathematical Oracles, and Trusted CD | Accepted | 2026-12-03 |
| [ADR-0004](0004-nucleo-rust-opcional-ceexp-core.md) | Optional Rust Kernels in a Separate `ceexp-core` Distribution | Accepted | 2026-12-11 |
| [ADR-0005](0005-aritmetica-de-enteros-grandes-dashu.md) | Big-Integer Arithmetic in `ceexp_core`: `dashu-int` Behind One Internal Module | Accepted; choice of `dashu-int` superseded by ADR-0011 (#303) | 2026-12-11 |
| [ADR-0006](0006-reales-perezosos-en-python-sobre-nucleos-nativos.md) | Lazy Reals Keep Their Python Orchestration over the Native Interval Kernels | Accepted; extended in 4.2.0 by the evaluation without recursion (#440) and the digits on balls (#443) | 2026-12-12 |
| [ADR-0007](0007-generadores-python-sobre-streams-nativos.md) | Generators Keep Their Python Generator Functions over Native Streams | Accepted | 2026-12-13 |
| [ADR-0008](0008-operadores-con-ventanas-nativas-y-rayon-opcional.md) | Operators Read Lists, Tuples and Ranges Ahead in Native Windows, with Optional Rayon Threads | Accepted | 2026-12-14 |
| [ADR-0009](0009-rigor-nativo-propiedades-fuzzing-y-validacion-cruzada.md) | Native Kernels Checked by Properties, Differential Fuzzing and Cross-Validated Verifiers in CI | Accepted | 2026-12-14 |
| [ADR-0010](0010-version-3-0-ruedas-multiplataforma-reproducibles.md) | Release 3.0 Ships `ceexp-core` as Reproducible Wheels for Linux, macOS and Windows | Accepted | 2026-12-14 |
| [ADR-0011](0011-motor-bigint-propio-cero-dependencias.md) | An In-House Big-Integer Engine Replaces `dashu-int` Behind `ceexp_core::bigint` | Accepted; amended 2027-01-01 for the products whose last limbs wrap (#558) | 2026-12-15 |
| [ADR-0012](0012-crate-ceexp-asm-dispatch-runtime.md) | Assembly and SIMD Kernels Live in an Internal `ceexp_asm` Crate, Chosen at Run Time | Accepted; Decision 1 amended by ADR-0015 (#365) | 2026-12-15 |
| [ADR-0013](0013-version-4-0-motor-propio-y-ensamblador.md) | Release 4.0 Ships the In-House Integer Engine and the Assembly Kernels | Accepted | 2026-12-18 |
| [ADR-0014](0014-contenedor-binario-entropico-ceexp-v3.md) | Hybrid Binary Entropic Container `.ceexp` (`schema_version = 3`) | Accepted; wire layout amended 2026-12-20 by phase gate G-E3 (#355); written in pieces since 4.2.0 (#438), in the same format | 2026-12-19 |
| [ADR-0015](0015-extraccion-crate-ceexp-bigint-y-versionado.md) | Extraction of the Big-Integer Engine to `ceexp-bigint` and Independent Crate Versioning | Accepted; amended 2026-12-20 by Phase 2 for the threads, thresholds and refusals of the engine (#365) | 2026-12-20 |
| [ADR-0017](0017-recintos-optimos-de-las-funciones-elementales.md) | The Elementary Functions Return the Optimal Enclosure | Accepted (#553, #554) | 2026-12-30 |
| [ADR-0018](0018-complejos-como-parejas-de-reales-perezosos.md) | A Complex Number Is a Pair of Lazy Reals | Accepted (#559, #560) | 2027-01-01 |
