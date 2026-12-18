# Continuidad de auditorías de ceexp

**Auditoría conjunta de los 21 manuscritos (`qa21`)** · 18 de diciembre de 2026 · corte `qa` `e9f8b5a`, `ceexp 4.0.0`. Compilación LaTeX de 20 manuscritos, paridad en 22 verificadores entre `stdlib`/`gmpy2`/`rust`, re-verificación C++ independiente de los censos de P19 ($10^{10}$) y P20 ($3{,}498{,}301$ y $5{,}791{,}618$ estados), contraejemplos y correcciones integradas en PR `#374` (`P9, P11, P16, P17, P18, P19, P20, P21`). [Informe completo](2026-12-18-qa21/README.md) · [Hallazgos y correcciones](2026-12-18-qa21/HALLAZGOS.md).

**Campaña de rigor del motor v4.0 (A5.1, #308)** · 17 de diciembre de 2026 · rama `feat/v4-a5-1`, motor de `b5a11e4`. Miri, AddressSanitizer en cada nivel, más de 10^7 entradas de fuzzing con páginas de guarda para los núcleos asm y compuerta de fronteras con cuatro backends. [Informe y resultados](2026-12-17-b5a11e4-campana-de-rigor-v4.md).

**Auditoría conjunta más reciente** · 6 de diciembre de 2026 · QA `4e5cc6a`, Papers 8, 9, 10 y Física 1 en sus ramas. Incluye once dictámenes, pruebas de frontera, estado de los PDFs y reproducción del rendimiento. [Informe completo y controles](2026-12-06-4e5cc6a-todos-los-papers.md).

**Corte anterior de los Papers 6 y 7** · 5 de diciembre de 2026 · QA integrada `f872f11` y QA final verificada `4b06791` (1.6.0.dev0), Paper 6 `bf97c62`, Paper 7 `83a341b`. [Informe, calificaciones y feedback](2026-12-05-f872f11-papers-6-7.md) · [Cuaderno reproducible](2026-12-05-f872f11-controles.md).

| Entrega | Resultado y primer pendiente |
|---|---|
| Paper 6 · 9,1 | Confirmados 311.000 acarreos, el coeficiente asintótico de Fibonacci y el medio subbloque. Para la siguiente revisión, corregir «square-free» y las medias por ventana. Antes de publicar la API de QA, reparar las cotas float de fibonacci_triple_residual. El informe incluye identidad de Cassini y mejora de memoria. |
| Paper 7 · 8,9 | Cerrados el criterio CRT y la monotonía por divisibilidad. Revisar potencias perfectas en el resumen, índices de las trazas, población del contraste y cobertura de 778 frente a 2.974. Se comprobaron 4.828 órbitas para el estudio conjunto. |

**Corte anterior de los Papers 3 a 7** · 5 de diciembre de 2026 · QA `6acb693`, Paper 6 `033395d`, Paper 7 `f9b4cd5`. [Auditoría de los Papers 3 a 7](2026-12-05-6acb693-papers-3-7.md) · [Controles ejecutables y resultados](2026-12-05-6acb693-controles.md).

| Entrega | Estado al cierre de la revisión |
|---|---|
| Paper 3 | Igualdad para todo k probada. La construcción compacta contrastada llega a k=100 con último numerador 3.671. |
| Paper 4 | Cerrados los cinco fallos de desfases pequeños. h=512 falla con ventana 1.024 y se certifica con 1.536 y 2.048. |
| Paper 5/JOSS | Conteos y hashes a un millón reproducidos con dos motores. Añadido control de tolerancias asimétricas. Queda por documentar una decisión en un sistema externo. |
| Paper 6 | Regeneradas diez series del modelo B por intervalos. Corregir tablas a 128 bits, explicación de independencia y coeficiente del subbloque. |
| Paper 7 | El criterio de rejilla completa exige mcd por pares 1 o 2. Corregir monotonía del sesgo y alcance de las densidades. Puente con el 6 contrastado en 2.579 pares. |
| ceexp | Control de integración de QA con 167 pruebas por motor y verificadores de las dos ramas con el código de QA. |

**Corte anterior de la librería y los clásicos** · QA `1695438`. Contiene el diagnóstico original del JSON, la verificación de la wheel y los perfiles de rendimiento a diez millones de cifras. [Historial de la auditoría](2026-12-05-1695438.md).

## Cómo retomar

1. Leer este índice y comparar los commits actuales de `qa` y de las ramas de los manuscritos con el último corte. Si coincide, retomar el primer punto pendiente del informe.
2. Si hay cambios, usar el informe anterior como línea base, ejecutar los controles afectados y registrar las diferencias, el entorno y el commit exacto.
3. Para una entrega, contrastar el resultado desde la wheel y el sdist. El informe distingue medición del código de QA y medición de prototipos.
4. Conservar un informe por revisión. Actualizar este índice con resultados confirmados y asuntos pendientes. Los datos necesarios para retomar están en los Markdown aunque desaparezcan los directorios temporales.

## Criterio de evaluación acordado

Puntuar innovación, rigor, reproducibilidad y rendimiento. Calcular el potencial como media de potencial de nicho y potencial verdadero. El global es la media de esas cinco dimensiones. Documentar fortalezas, fallos reproducibles, propuestas de investigación y recomendaciones por entrega. Cerrar cada auditoría con las optimizaciones medidas y sus condiciones de aceptación.
