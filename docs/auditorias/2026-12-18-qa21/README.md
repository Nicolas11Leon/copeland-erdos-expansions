# Auditoría conjunta de los 21 manuscritos de ceexp 4.0.0

18 de diciembre de 2026 · qa local · e9f8b5a05062e6e026bc6ebe9723f0d29ce90021

**Dictamen.** Retendría P18 y P21 por contraejemplos a afirmaciones universales. Corregiría el dominio del censo de P19, el lenguaje de inferencia de P20 y varios enunciados secundarios antes de enviar los textos. La existencia de verificadores satisfactorios no establece la verdad de todos los cuantificadores. Los hallazgos no invalidan en bloque los artículos.

[Demostraciones, contraejemplos y correcciones](HALLAZGOS.md) · [Inventario de fuentes](inventario.txt) · [Resultados propios](contrastes.txt) · [Paridad de verificadores](paridad.txt)

## Alcance y evidencia

Revisión de fuentes, enunciados y pruebas seleccionadas, contraste de tablas y ejecución de programas. Sin arbitraje externo, revisión exhaustiva de todas las demostraciones ni búsqueda de prioridad. Las puntuaciones son juicios de esta auditoría. No se atribuye cambio histórico de nota entre rúbricas distintas. La biblioteca se usó como instrumento de cálculo. No se auditó toda su API ni la cadena de publicación.

- 20 originales LaTeX compilados con latexmk en copia aislada. Cero errores de compilación, referencias pendientes, desbordamientos y nombres informales detectados. P5 es Markdown para JOSS. Se comprobaron sus dos programas y no se generó la maqueta de Inara.
- Bibliografía sin conexión aprobada sobre 24 archivos y 267 apariciones de identificadores. No verifica el contenido de las referencias ni la vigencia de cada DOI. Se regeneró numbers.tex de P1 y se comparó byte a byte.
- Se utilizaron ceexp y ceexp-core 4.0.0 y gmpy2 2.3.2 temporal. Las pruebas propias de [contrastes.py](contrastes.py) produjeron la misma salida en los tres modos. La parte de K corresponde a una aproximación descriptiva. Los cocientes se obtuvieron con intervalos.
- Los 22 programas terminaron satisfactoriamente en los tres modos, con 66 ejecuciones válidas y 22 comparaciones coincidentes. Se ejecutaron por lotes. La comparación descarta tiempos, etiquetas de motor y rutas locales. Algunos programas usan también sus propios oráculos o fuerzan internamente stdlib. La igualdad observada corresponde a salidas normalizadas y no demuestra que cada instrucción haya pasado por tres implementaciones nativas distintas.
- Incidencia de entorno resuelta. En la primera copia temporal faltaba tests/test_paper2_theorems.py. Se incorporó tests del mismo commit y se repitió P2 satisfactoriamente. P5 aparece con verificador nulo en el índice, pero tiene dos programas reproduce. P1 tiene además verify_eta_crossing.py.

## Evaluación por manuscrito

Escala de 1 a 10. I mide aportación aparente dentro del proyecto, R rigor, Re reproducibilidad y D rendimiento de la verificación, teniendo en cuenta el trabajo que cubre. N estima utilidad especializada y V utilidad demostrable más allá del nicho. P es la media de N y V. G pondera I 20 %, R 35 %, Re 20 %, D 10 % y P 15 %. Un contraejemplo bloquea el envío aunque el promedio sea alto. D carece de valor como comparación de velocidad entre máquinas.

| Paper | I | R | Re | D | N | V | P | G |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| P1 | 8,9 | 9,3 | 9,5 | 9,0 | 9,4 | 7,4 | 8,4 | 9,1 |
| P2 | 9,3 | 9,1 | 9,3 | 8,2 | 9,5 | 7,0 | 8,3 | 9,0 |
| P3 | 9,4 | 9,0 | 9,5 | 8,6 | 9,6 | 7,2 | 8,4 | 9,1 |
| P4 | 9,2 | 9,0 | 9,4 | 7,8 | 9,4 | 7,7 | 8,6 | 8,9 |
| P5 | 8,3 | 8,5 | 8,9 | 8,4 | 9,3 | 8,6 | 9,0 | 8,6 |
| P6 | 9,1 | 8,9 | 9,3 | 7,7 | 9,4 | 7,6 | 8,5 | 8,8 |
| P7 | 8,8 | 9,1 | 9,4 | 8,7 | 9,2 | 7,5 | 8,4 | 8,9 |
| P8 | 9,1 | 9,2 | 9,5 | 8,8 | 9,4 | 7,3 | 8,4 | 9,1 |
| P9 | 9,0 | 8,5 | 9,0 | 8,3 | 9,3 | 7,8 | 8,6 | 8,7 |
| P10 | 8,8 | 9,0 | 9,4 | 8,8 | 9,2 | 6,8 | 8,0 | 8,9 |
| P11 | 9,2 | 8,6 | 9,2 | 8,6 | 9,4 | 6,9 | 8,2 | 8,8 |
| P12 | 8,9 | 9,2 | 9,4 | 9,0 | 9,3 | 7,4 | 8,4 | 9,0 |
| P13 | 9,1 | 9,0 | 9,4 | 8,8 | 9,4 | 7,4 | 8,4 | 9,0 |
| P14 | 9,2 | 9,2 | 9,5 | 8,2 | 9,5 | 7,8 | 8,7 | 9,1 |
| P15 | 9,2 | 9,1 | 9,3 | 8,9 | 9,4 | 7,6 | 8,5 | 9,1 |
| P16 | 8,5 | 8,7 | 9,1 | 9,4 | 9,0 | 6,9 | 8,0 | 8,7 |
| P17 | 8,7 | 8,4 | 9,0 | 9,3 | 9,1 | 7,6 | 8,4 | 8,7 |
| P18 | 9,2 | 6,2 | 8,1 | 8,9 | 9,4 | 7,3 | 8,4 | 7,8 |
| P19 | 9,1 | 8,0 | 8,2 | 8,6 | 9,4 | 7,2 | 8,3 | 8,4 |
| P20 | 8,8 | 7,6 | 8,0 | 8,2 | 9,1 | 7,0 | 8,1 | 8,0 |
| P21 | 9,3 | 5,6 | 7,8 | 8,8 | 9,5 | 7,5 | 8,5 | 7,5 |

## Qué conservar y qué haría para subir las notas

| Paper | Hallazgo o mérito | Mejora concreta y prueba de utilidad |
|---|---|---|
| P1 | Se certificó el cambio de signo entre 1279 y 1280 en el barrido 8–2000. El tramo infinito requiere la prueba analítica. | Publicar los dos intervalos frontera y automatizar la regeneración de números en CI. Medir cuántos dígitos necesita el certificado cerca del cruce. |
| P2 | 21 pruebas por pasada. La división en ramas evita atribuir el mismo prefijo a todas las bases. | Exponer en una tabla el módulo, residuo, umbral y primer fallo previo de cada rama. Reutilizar las ramas equivalentes y medir la reducción. |
| P3 | La órbita de la trampa y la dualidad tienen controles independientes, incluidos casos de entrada tardía. | Separar la clasificación probada de los 300 pasos exploratorios. Publicar el menor testigo de ruptura por clase para validar otros sistemas de álgebra. |
| P4 | 14185 ternas CRT, 450 densidades y 444 sesgos bajo la hipótesis indicada. | Separar el verificador algebraico del barrido largo. Registrar casos descartados por el MCD y medir el ahorro del filtro de P19. |
| P5 | Las dos reproducciones concuerdan con los datos deterministas. Los tiempos históricos no están cubiertos. | Actualizar versiones, conteos y archivo de tiempos. Comparar a igual garantía, publicar medianas y memoria en conversión de frecuencias e intervalos de medida. |
| P6 | La suma telescópica de B conserva el término de borde. El oráculo entero comprueba 500 entradas. | Exportar casos de casi cancelación en Lucas y Fibonacci y comparar precisión necesaria y coste frente a racionalización exacta. |
| P7 | Varianza racional comprobada en bases 2 a 120. El caso 6 da 1/9. | Extender la clasificación de potencias al recuento de clases de P19. Comparar cribado por caracteres frente a enumeración. |
| P8 | La extracción de dígitos separa bien las potencias primas de los semiprimos. | Generar pruebas compartidas con P19 para p menor, igual y mayor que b. Medir cuántos falsos positivos evita cada hipótesis. |
| P9 | El telescopaje es incondicional. La fórmula espectral exige H. Hay un error de signo al invertir los estados. | Corregir la orientación, ensayar entradas correlacionadas y publicar el residuo de la predicción por longitud de ventana antes de extrapolar a señales. |
| P10 | El oráculo verificó 605 pares principales y 86 fronterizos. | Conservar contraejemplos justo al bajar el umbral. Parametrizar las pruebas por k y medir la relación entre prefijo obtenido y coste. |
| P11 | El argumento para trascendencia y la aparición de grandes cocientes son cuestiones distintas. La frase sobre convergentes es excesiva. | Añadir la cota inferior del resto y el ejemplo en base 4. Comparar las familias racionales por bits certificados por segundo. |
| P12 | 11725 casos coprimos, 150 divisibles y 2794 valuaciones. | Informar valores p pequeños con desigualdades en lugar de cero redondeado. Separar primos independientes de observaciones agrupadas por base y medir reutilización de potencias. |
| P13 | Se comprobaron 205 pares gemelos y 202 de diferencia cuatro en la muestra del verificador. | Mantener separadas las tasas bajo RH y Cramér. Registrar el primer fallo fuera de la condición sobre h y medir el método exacto en huecos grandes. |
| P14 | El conteo de deslizamientos admite un corolario uniforme desde siete lados. | Reintegrar la prueba corta conservada en la edición local. Añadir el certificado racional de 200 términos como prueba rápida separada de las integrales. |
| P15 | La prueba de irracionalidad distingue complementos finitos e infinitos. La distribución se obtiene por patrones CRT. | Comparar el error de ventanas con P9 y publicar un ensayo determinista de discrepancia a diferentes escalas. |
| P16 | La forma doble primorial conecta con P21. Precisar el menor maximizador en la cota superior. | Compartir un generador de bloques e incluir comprobación exhaustiva pequeña. Medir memoria por récord y separar observaciones finitas de límites. |
| P17 | La cascada lineal verificada coincide con la fórmula. La definición admite el extremo 1. | Excluir la expansión saturada, distinguir los dos significados de M2 y publicar el coste según longitud real de salida. |
| P18 | Se conservan barreras y coalescencias afines comprobadas. Falla la estimación uniforme de longitud. | Reemplazarla por la cota de producto, incluir q fijo y q creciente y devolver el primer cilindro divergente. |
| P19 | Se reprodujeron los tres ceros hasta diez mil millones. Falta restringir el dominio de Wieferich. | Integrar la enumeración completa como prueba lenta y el nuevo filtro como prueba rápida. Comparar candidatos y tiempo total, incluido el coste de criba. |
| P20 | Los dos censos grandes se reproducen exactamente. Un prefijo finito no decide completitud. | Publicar testigos de cobertura y controles con omisiones sintéticas. Separar medias aproximadas de prefijos certificados. |
| P21 | Se reproducen las siete duplicaciones y los cuatro picos de la muestra. Fallan dos extrapolaciones. | Clasificar los factores por MCD, demostrar el límite de las razones y automatizar casos adversarios de denominadores compartidos. |

## Reproducción

Desde la raíz, con Python del entorno y los motores opcionales disponibles. Ejecutar regeneradores en una copia limpia. Las unidades C++ son oráculos de auditoría externos al paquete.

```bash
D=docs/auditorias/2026-12-18-qa21
export PYTHONPATH=src
python scripts/bibcheck.py --offline --strict-no-id
python scripts/audit_all_papers.py --skip-verifiers --json
python scripts/cross_validate_verifiers.py --backends stdlib,gmpy2,rust
for motor in stdlib gmpy2 rust; do
    CEEXP_BACKEND=$motor python "$D/contrastes.py"
done
python "$D/limites.py"
g++ -std=c++17 -O3 "$D/censo19.cpp" -o /tmp/ceexp-censo19
/tmp/ceexp-censo19
g++ -std=c++17 -O3 "$D/orbitas20.cpp" -o /tmp/ceexp-orbitas20
/tmp/ceexp-orbitas20
```

[Censo de P19](censo19.txt) · [Órbitas de P20](orbitas20.txt) · [Límites de P14 y P19](limites.txt) · [Compilación y bibliografía](compilacion.txt)

**Prioridad editorial.** Corregir primero los resultados refutados, después los dominios y las muestras anunciadas. La mejora con mayor rendimiento científico sería incorporar pruebas adversarias que fallen con los enunciados originales y pasen con las versiones corregidas.
