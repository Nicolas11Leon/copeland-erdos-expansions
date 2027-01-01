## 1. Issue / Hallazgo de Auditoría
<!-- Referencia al issue o hallazgo que resuelve este PR -->
Closes #

## 2. Clasificación de Resultados y Referencias Verificadas
| Resultado | Nuevo o Clásico | Referencia verificada |
| :--- | :--- | :--- |
| <!-- p. ej., Teorema X.Y / Script / Workflow --> | <!-- Nuevo / Clásico / Infraestructura --> | <!-- DOI / arXiv / Archivo / Script verificado --> |

## 3. Jobs de CI y Comandos de Verificación Ejecutados
Marcar y reportar la salida exacta de los comandos ejecutados (incluyendo variantes con y sin `gmpy2`):

- [ ] `PYTHONPATH=src python3 -W error::DeprecationWarning:ceexp -m unittest discover -s tests -v` (`stdlib`, sin `gmpy2`)
- [ ] `PYTHONPATH=src python3 -W error::DeprecationWarning:ceexp -m unittest discover -s tests -v` (con `gmpy2` + `mpmath`)
- [ ] `ruff check --select E,F,W --ignore E501 ...` y `mypy ... src/ceexp`
- [ ] `verify-research` (`stdlib`): `paper3/verify_paper3.py`, `paper4/verify_paper4.py`, `paper6/verify_paper6.py`, `paper7/verify_paper7.py`, `paper/reproduce_joss_table.py --verify`, `paper/reproduce_applications.py --verify`
- [ ] `verify-research` (`gmpy2`): mismos verificadores con `gmpy2` instalado
- [ ] `rust-native`: en `rust/`, `cargo fmt --all --check`, `cargo clippy --workspace --all-targets --locked -- -D warnings` y `cargo test -p ceexp_core --release --locked`; luego la suite completa y los verificadores con `CEEXP_BACKEND=rust`
- [ ] `rigor`: en `rust/`, `PROPTEST_CASES=4096 cargo test -p ceexp_core --release --locked --test properties`; `CEEXP_FUZZ_EXAMPLES=400 PYTHONPATH=src python3 -m unittest discover -s tests -p test_differential_fuzz.py`; y `PYTHONPATH=src python3 scripts/cross_validate_verifiers.py --backends stdlib,gmpy2,rust`
- [ ] `platforms` (Linux, macOS y Windows con Python 3.11 y 3.14, y Windows con 3.15): dos construcciones limpias de la rueda de `ceexp-core` idénticas (`python scripts/check_reproducible.py`), y la suite completa en Python puro y luego con `CEEXP_BACKEND=rust` sobre la rueda instalada
- [ ] `wasm`: en `rust/`, `cargo test -p ceexp_core --release --locked --no-default-features`, y `cargo build`/`cargo clippy -p ceexp_core --no-default-features --target wasm32-unknown-unknown` sin advertencias
- [ ] `python3 scripts/bibcheck.py --offline` y `python3 scripts/bibcheck.py --online`

## 4. Riesgos y Notas de Alcance
- <!-- Cambios fuera de alcance no incluidos, limitaciones conocidas, o impacto en compatibilidad -->
