# Auditoría científica de los diez papers de ceexp y el primer paper de física

6 de diciembre de 2026. QA `4e5cc6ab3648f51fdb989315e6d4644657c850bc`. Comparación de los fuentes de los Papers 1–7 con `20260ba` y revisión específica de los ajustes #139, #142 y #144. Primer corte conjunto aquí de cuatro ramas adicionales. Las cabeceras locales coincidían con GitHub por HTTPS. Se usó el código de cada rama para su verificador. Paper 5 designa el manuscrito de software JOSS.

| Manuscrito adicional | Revisión auditada |
|---|---|
| Paper 8 | [69cd683, operadores fraccionarios y matriciales](https://github.com/Nicolas11Leon/copeland-erdos-expansions/tree/69cd68358a85582fd40b19ce6ab17f4811c3ee86/paper8) |
| Paper 9 | [5a4f2ff, jerarquía y diagnóstico multiexpansión](https://github.com/Nicolas11Leon/copeland-erdos-expansions/tree/5a4f2ff026a89714c61cc69c4bfe8180f899cb15/paper9) |
| Paper 10 | [5cb8101, geometría del orden](https://github.com/Nicolas11Leon/copeland-erdos-expansions/tree/5cb810188045044093b9e513e7729ee4cb10bd60/paper10) |
| Física 1 | [35c9aa8, cinemática, MASH e Ising](https://github.com/Nicolas11Leon/copeland-erdos-expansions/tree/35c9aa8d8efda0acce96c66752d1039ffc82d6b9/physics_paper1) |

## Veredicto

Conservaría los nuevos umbrales de P1 y P3, la atribución de P2, la cota de P4 y la prueba exacta del sexto dígito de P6. Detendría la distribución de los PDFs actuales de P1 y P2 hasta regenerarlos. El PDF de P1 comunica un resultado más fuerte que el TeX. Conviene corregir la identificación de sucesiones en P7 y la versión de la dependencia citada en Física. P8, P9 y P10 requieren revisión de enunciados. En Física, conservaría cinemática de dos cuerpos y el ejemplo de Ising como resultados verificables, y precisaría la sección estadística de MASH antes de integrar. El dictamen corresponde a una revisión dirigida de pruebas, contraejemplos y evidencia computacional. La prioridad histórica de cada resultado y la adopción externa siguen pendientes de revisión especializada.

## Lo que verifiqué

- Python 3.12.3, motor de enteros estándar, mpmath 1.2.1 y NumPy 1.26.4. QA limpio con Hypothesis 6.170.29 pasó 219 pruebas en 55,27 s. Bibliografía estructural de QA en modo offline aprobada, 9 archivos y 66 apariciones de identificadores. Se cotejaron referencias puntuales con fuentes primarias. Sin validación online exhaustiva de la bibliografía ni dictamen editorial de JOSS.
- Compilé los diez documentos LaTeX con `latexmk -g -pdf -interaction=nonstopmode -halt-on-error`. Los diez logs finales dieron cero avisos Overfull y cero referencias indefinidas. Para P5 revisé Markdown, bibliografía y los dos reproductores. En P1 y P2 comparé el texto del PDF almacenado en Git con el de la compilación nueva.
- Pasaron los ocho verificadores. Tiempo de pared, con trabajos simultáneos, en segundos: P3 13,16 · P4 108,76 · P6 244,47 · P7 20,69 · P8 6,41 · P9 121,88 con `--full-42` · P10 3,80 · Física 15,14. El reproductor JOSS de tablas pasó en 137,58 s y el de aplicaciones en 0,22 s. Cada tiempo corresponde a su propio alcance. El orden de velocidad entre papers carece de interpretación científica.
- El primer intento de ejecutar la batería de QA en un directorio que contenía también fuentes de las cuatro ramas activó su detector bibliográfico. Las 219 pruebas y el resultado bibliográfico anteriores proceden de una exportación limpia de QA. Los cuatro verificadores de las ramas usaron exportaciones completas de sus respectivos commits.
- En el millón de cifras de Copeland–Erdős se reprodujeron hashes, divergencias y los conteos de 2.155 Pierce, 2.136 Engel, 969.344 CF y 1.125.611 Lüroth. También se reprodujeron las decisiones de audio y CODATA. La prueba actual de software cubre el motor estándar. La cifra de diez millones y el motor gmpy2 no se midieron en este corte.

## Hallazgos por manuscrito

### Paper 1 · Geometría de los primeros dígitos

**Conservar el nuevo umbral; reemplazar el PDF antes de distribuirlo.** El PDF versionado llama a la no convergencia de residuos cuadráticos «Theorem 24 (Unconditional non-convergence…)». El nuevo TeX lo presenta como «Proposition 25 (Conditional non-convergence…)» y exige una hipótesis uniforme de pares consecutivos de primos. Ambos identifican su versión como 1.0.11. La diferencia altera lo que un lector puede citar. El PDF tampoco contiene la nueva proposición del primer denominador geométrico. [Proposición condicional](../../paper/expansions-copeland-erdos.tex#L1447)

Para el umbral de Pierce de las potencias de c, reconstruí la concatenación con enteros y acoté la cola con una unidad en la última posición. En 750 pares distintos con 3≤c≤60, concentrados alrededor de c²−c−1 e incluyendo bases pequeñas, la equivalencia acertó 750 veces. Revisé el paso de necesidad por concavidad y las dos identidades polinómicas de frontera. La prueba del manuscrito alcanza todos los c≥3. El control finito detecta regresiones en los bordes. Para aumentar innovación buscaría una caracterización de umbrales óptimos en otra familia con demostración y casos de fallo anteriores. Para rigor y reproducción, publicar el PDF generado desde el SHA y un cuadro de hipótesis enlazado al resultado. Para rendimiento y alcance externo, ofrecer una muestra pequeña de fronteras reproducible por un evaluador ajeno. [Prueba del umbral](../../paper/expansions-copeland-erdos.tex#L676)

### Paper 2 · Dicotomía y distribución de Lüroth

**La atribución mejora la contribución propia.** La ley de bloque del denominador posterior a la racha corresponde a la clásica ley del primer dígito desplazada en uno. El aporte aquí es realizar esa ley mediante las bases de la concatenación y controlar sus excepciones y umbrales. En 49 bases b≡3 módulo 6, entre 15 y 303, recalculé el tercer denominador a partir de 40 primos, sin usar la fórmula del texto. En las 38 bases de esa muestra desde 81 comprobé además el cuarto. En 75 obtuve [36,49,475,68450] y en 81 [39,53,510,549]. El PDF en Git carece de la nueva observación de atribución pese a conservar la versión 1.0.17. [Observación](../../paper2/luroth-mbonacci-concatenations.tex#L817) · [Umbrales](../../paper2/luroth-mbonacci-concatenations.tex#L1028)

Para subir innovación y potencial de nicho, investigaría qué otras familias inducen el mismo desplazamiento con diferentes excepciones. Para rigor y reproducción separaría la prueba por bloques, la densidad logarítmica y la densidad ordinaria en la tabla de resultados y probaría los contraejemplos junto con cada fórmula. Para rendimiento y utilidad externa, entregar un evaluador de los umbrales que devuelva junto al dígito el intervalo certificante; medir su coste frente a construir el prefijo entero.

### Paper 3 · Trampas de Lüroth y dualidad formal

**La extensión a tanh está justificada.** El cociente de magnitudes de Taylor es menor que 4t²/π². Las cotas alternantes de grados 5 y 7 enmarcan el valor y permiten decidir el dígito con desigualdades racionales. Recalculé los valores 12.824 y 1.883.770 de los polinomios desplazados y −168.080 en el caso excepcional. En b=4, 1/9 < 126923/1032192 < x₃ < 63/512 < 1/8 obliga a a₃=9. El verificador regeneró las tablas. Cambiaron cifras de tiempo y memoria. La frase que mete todos los *benchmarks* dentro de «zero floating-point arithmetic» debe limitarse a las decisiones matemáticas exactas. [Demostración](../../paper3/luroth-traps-laurent-duality.tex#L1451) · [Alcance declarado del verificador](../../paper3/luroth-traps-laurent-duality.tex#L1585)

La mejora de investigación sería dar condiciones sobre el término cúbico y la cola que produzcan el mismo umbral para una clase de funciones. Para rigor, probar también un miembro que falle una de esas condiciones. Para reproducción y rendimiento, separar tablas deterministas y mediciones de pared, informar mediana, dispersión y memoria para idénticos ciclos. Como referencia externa, contrastar los intervalos de frontera con aritmética de bolas independiente.

### Paper 4 · Residuos, correlaciones y extinción

**Mantendría el cambio de la cota explícita.** La pareja c=0,84 y d=101 aparece en la tabla original de Rosser–Schoenfeld. Permite justificar la cola geométrica para la base 2. El verificador examina además 101≤n≤600 por desigualdades enteras y pasó. Los resultados para b≥3 conservan la condición de equidistribución donde corresponde. El verificador también reprodujo 14.185 casos admisibles del control Fermat–CRT según el inventario del artículo y el caso excepcional del cofactor 1.255. [Demostración](../../paper4/residues-resonances-extinction.tex#L611) · [Rosser y Schoenfeld, tabla de cotas](https://denisevellachemla.eu/Rosser-Schoenfeld-1962.pdf#page=8)

Para subir innovación, buscaría cotas efectivas de correlación para una base adicional conservando explícita la hipótesis que se emplee. Para rigor y reproducción, registrar el primer índice que satisface cada tolerancia y el intervalo certificado correspondiente. Para rendimiento y potencial, medir hasta qué tamaño el certificado evita simulación directa, por retardo y por tolerancia. Ese cruce es más informativo para un tercero que un único tiempo agregado.

### Paper 5 · Artículo de software JOSS

**Es la entrega que mejor permite verificar una decisión de principio a fin.** Los cuatro hashes completos concordaron después de un millón de dígitos. El reproductor de aplicaciones verificó el desacuerdo a 20 ppm entre el modelo de una razón y el de dos relojes, además de los dos intervalos CODATA. Las cifras de un millón del manuscrito merecen conservarse como resultados etiquetados por equipo y versión. El tiempo completo llamado «end-to-end» se obtiene sumando generación y certificación precargada; el de los primeros 20 sí cronometra una llamada completa. Recomiendo identificar las dos metodologías en la tabla, incluyendo dispersión. [Artículo](../../paper/paper.md) · [Medición](../../paper/reproduce_joss_table.py#L135)

Para innovación y rigor, hacer visible el comportamiento ante empate exacto y ante dos tolerancias asimétricas. Para reproducibilidad, contrastar el ejemplo de usuario desde la distribución que cita JOSS. Para potencial verdadero, el siguiente resultado valioso es un caso en que una herramienta independiente cambie o justifique una decisión con el certificado. La cantidad de artículos internos por sí misma aporta poca evidencia adicional de adopción.

### Paper 6 · Cadenas de raíces

**El paso del desarrollo asintótico a las dos desigualdades exactas es correcto y merece conservarse.** Sustituí C=u+1/u en la expresión publicada de x₅. Al expandir simbólicamente se recuperan término a término los dos polinomios del manuscrito. Al acotar u≤2−√3 se fija el signo y se encierra 1/x₅ justo por debajo de A(C), a menos de 1/144. Con el numerador impar de A(C), eso decide el techo para toda la rama C≡1 módulo 3, C≥4. Así queda resuelto el salto lógico de un residuo pequeño a un dígito exacto. El verificador completo, incluido el modelo B con intervalos, pasó en 244,47 s. [Identidades](../../paper6/prime-root-remainder-chains.tex#L277)

Para innovación y rigor, la concentración k-bonacci de Física ofrece una continuación mejor que acumular ejemplos: caracterizar qué cancelaciones fijan el signo y en cuáles solo se conoce la velocidad de aproximación. Para reproducibilidad y rendimiento, medir tiempo por familia y por precisión y registrar discrepancias al duplicarla conservando los mismos intervalos certificados. Para potencial externo, la familia de Källén ya da referencias exactas para evaluar una implementación independiente.

### Paper 7 · Operadores modulares

**Corregir la frase sobre el rango de aparición de V.** Para C=3 y p=11, las raíces de T²−3T+1 son 5 y 9, de orden 5. La traza Vₙ recorre 2,3,7,7,3 y vuelve a 2, sin alcanzar 0. La divisibilidad del orden por p−1 está bien. El rango de aparición clásico de la sucesión U y el primer cero de V son objetos diferentes. Para Δ no nulo, Uₙ=0 equivale a t²ⁿ=1, mientras Vₙ=0 exige t²ⁿ=−1. Es suficiente precisar qué objeto y qué orden se recuperan. [Frase auditada](../../paper7/modular-residue-operators.tex#L422)

Para innovación, estudiar el período conjunto de las acciones cuadrática y cúbica sobre una misma traza. Para rigor y reproducción, añadir la tabla de U, V y orden con un caso de orden impar y otro divisible por cuatro. Para rendimiento y potencial, medir cuántas iteraciones ahorra predecir el período en comparación con recorrer toda la órbita, publicando los parámetros que determinan el ahorro.

### Paper 8 · Órdenes fraccionarios y matrices

**Corregir la proposición de mezcla a orden no entero.** Su primer apartado prueba que, para N fijo y 0<α<ln(2)/ln(N), todos los exponentes son 1. Su tercer apartado atribuye mezcla genérica, media cercana a 1/2 y varianza cercana a 1/12 al caso no entero. La segunda afirmación no se deduce de la primera ni del teorema entero citado. La tabla del propio texto da media 0,01013 para primos a α=0,2. A N finito hay contraejemplos arbitrariamente próximos a cada orden entero por la derecha, pues un número finito de partes enteras permanece constante para perturbaciones suficientemente pequeñas. Si se propone un límite al fijar α y crecer N, exige argumento diferente y orden de límites explícito. La reflexión exacta y la distinción split/inert de la matriz sí tienen demostraciones algebraicas. [Proposición](https://github.com/Nicolas11Leon/copeland-erdos-expansions/blob/69cd68358a85582fd40b19ce6ab17f4811c3ee86/paper8/fractional-matrix-nicolian.tex#L431)

Precisaría también el alcance de «≤1/20 para Q≥5». Si describe toda malla racional, (α,β)=(1/6,1/6) en bases (2,3) da B=6 y densidad 1/12. La extensión real de raíz sexta tiene grado 6 por Eisenstein en 2 y no contiene el cuerpo cuadrático imaginario de las raíces sextas de la unidad; el compuesto tiene grado 12. Si la frase describe únicamente la malla decimal de la tabla, nombrarla allí resuelve esa objeción. Para innovación y potencial, medir la frontera entre persistencia de los suelos y resonancia a N creciente. Para rigor, ensayar racionales de denominador 6 y separar conjetura de observación. Para reproducibilidad y rendimiento, ofrecer recuentos exactos por Q y tiempo por primo con una implementación independiente. [Teorema bivariado](https://github.com/Nicolas11Leon/copeland-erdos-expansions/blob/69cd68358a85582fd40b19ce6ab17f4811c3ee86/paper8/fractional-matrix-nicolian.tex#L365)

### Paper 9 · Jerarquía y atlas de constantes

**El problema principal está en las entradas certificadas.** El verificador pasó 42 secuencias y 160 verificaciones de certificados. En 28 de las 32 filas, el constructor usa mpmath, multiplica por 10^1600 y toma el suelo. La exactitud racional posterior certifica el intervalo suministrado. Para garantizar la constante también hace falta acotar el error del valor inicial. Lo comprobé con la constante de Liouville. Sea S la suma exacta hasta 6!, alineada con la malla decimal. El siguiente sumando 10⁻⁵⁰⁴⁰ es positivo. Con mpmath 1.2.1 a las 1.800 cifras de trabajo del paper el intervalo elegido comienza en S y es correcto en este caso. Al cambiar únicamente a 2.000 cifras, el mismo código termina el intervalo en S y excluye la constante. Además, la fila binaria de 5.200 bits equivale a unas 1.565 cifras de ancho y la de Legendre de 2.000 bits a unas 602. La afirmación del resumen de 1.600 cifras en todas las filas requiere precisarse. [Constructor](https://github.com/Nicolas11Leon/copeland-erdos-expansions/blob/5a4f2ff026a89714c61cc69c4bfe8180f899cb15/paper9/verify_paper9.py#L70)

Otras tres correcciones importan al interpretar la evidencia.

1. La monotonía de los denominadores Engel y un salto grande en un prefijo finito no excluyen crecimiento lineal posterior. Se puede completar cualquier prefijo no decreciente continuando con aₖ=aₘ+k−m. Esto refuta la inferencia usada; la tasa verdadera de 3−e es una cuestión distinta. Las identidades factoriales y los conteos finitos son resultados aprovechables. [Teorema de reflexión](https://github.com/Nicolas11Leon/copeland-erdos-expansions/blob/5a4f2ff026a89714c61cc69c4bfe8180f899cb15/paper9/leonian-hierarchy-multimap.tex#L124)
2. La correlación de Pearson de X₂ constante es indefinida por varianza cero. La información mutua sí vale cero. En el caso (6,9) la tabla conjunta da la afirmación más interesante: ρ=1/3 e I=5/3−log₂3. [Proposición CRT](https://github.com/Nicolas11Leon/copeland-erdos-expansions/blob/5a4f2ff026a89714c61cc69c4bfe8180f899cb15/paper9/leonian-hierarchy-multimap.tex#L398)
3. La prueba de progresiones compara cuatro numeradores y usa `any(b.terminated for b in pb)` y el perfil de la primera rama. La conclusión sobre todas las progresiones y ramas exige un invariante o reducir el dominio al realmente probado. Asimismo, para el cociente métrico de longitudes hay que justificar inclusión en cilindros, además de su anchura típica. Los teoremas generalizados de Lochs proporcionan una vía. [Comprobación de ramas](https://github.com/Nicolas11Leon/copeland-erdos-expansions/blob/5a4f2ff026a89714c61cc69c4bfe8180f899cb15/paper9/verify_paper9.py#L1003) · [Cocientes de entropía y dígitos correctos](https://arxiv.org/abs/math/0608243)

Para innovación priorizaría las identidades factoriales y la ley de información mutua. Para rigor y reproducción, publicar por constante un oráculo de entrada con cotas dirigidas o cola analítica. Para rendimiento, comparar precisión adaptativa y fija manteniendo signos y prefijos. Para potencial de nicho y verdadero, evaluar generadores reservados y controlar comparaciones múltiples antes de medir ganancia sobre la batería de referencia. Los nueve tests usados son un subconjunto de SP 800-22. [Publicación NIST](https://csrc.nist.gov/pubs/sp/800/22/r1/upd1/final)

### Paper 10 · Geometría del orden

**El lema de convergencia L² requiere centrar la serie para órdenes negativos.** Tomar Xᵢ=1+εᵢ con εᵢ independientes, media cero y varianza uno satisface las hipótesis publicadas. Para α=−1/4 los pesos son positivos y la esperanza de la suma truncada hasta M vale Γ(M+5/4)/(Γ(5/4)Γ(M+1)), que crece como M^(1/4)/Γ(5/4). Para M=10,100,1000 obtuve 1,9920, 3,4943 y 6,2051. La convergencia de la suma de cuadrados controla la varianza pero no esa media. Añadir media cero o definir el filtro sobre X−E[X] recupera el argumento L². En la afirmación de crecimiento de Hadamard también hay un borde sencillo: d=1 da 1^α x=x constante. [Lema de varianza](https://github.com/Nicolas11Leon/copeland-erdos-expansions/blob/5cb810188045044093b9e513e7729ee4cb10bd60/paper10/order-space-geometry-fractional.tex#L407)

**La referencia La13 apunta a otra obra.** arXiv:1303.1856 es un artículo de Lagarias sobre la constante de Euler. Barbeau ya estudia la derivada aritmética en 1961. Corregir la referencia de la definición y revisar su atribución en título de sección, tablas y verificador. [Registro real de arXiv](https://arxiv.org/abs/1303.1856) · [Barbeau, 1961](https://doi.org/10.4153/CMB-1961-013-0)

**Resultado que fortalecería el paper.** El criterio de repunits tiene una consecuencia más informativa: si n≥2 y mcd(b−1,n)=1, es imposible que bⁿ≡1 módulo n. Sea p el menor primo que divide n. De la supuesta congruencia se sigue p∤b y el orden de b módulo p divide n y p−1. Estos dos enteros son coprimos por la minimalidad de p, por lo que el orden es 1. Entonces p divide b−1, contradicción. Control exhaustivo en 47.981 pares que cumplen la hipótesis, con 2≤b≤40 y 2≤n≤2.000, dio cero excepciones. El argumento prueba la exclusión completa y sugiere investigar el caso complementario. No se evaluó prioridad bibliográfica de esta observación elemental. [Corolario de repunits](https://github.com/Nicolas11Leon/copeland-erdos-expansions/blob/5cb810188045044093b9e513e7729ee4cb10bd60/paper10/order-space-geometry-fractional.tex#L254)

Para rendimiento y reproducción, comparar los espectros con señal centrada, mismo tratamiento del borde, varias longitudes y un control con media añadida. Para potencial, medir si el rango aritmético anticipado reduce evaluaciones sin cambiar la superficie reconstruida. El teorema de factorización UVᵀ y la duplicación de columnas por periodicidad son buenas referencias exactas; la prioridad de un método nuevo exige compararlas con factorización estándar.

### Física 1 · Cinemática, acarreos y espines

**El bloque cinemático tiene valor como referencia de software.** Se reprodujeron 4.000 identidades de Lucas y el piloto de 200 canales con dos referencias. Hubo 81 cambios de lado introducidos por redondeo de las entradas, cero desacuerdos del discriminante con sus bits recibidos y 163 ceros distintos del signo exacto por resta directa. También se reprodujeron los prefijos de reinicio de 7 y 6.252 ciclos. En Ising, los ocho estados de paridad par de K₄ dan pesos 1/4 y 3/4 para energías −6 y +2. La regla de selección de correlaciones en la ecuación publicada es la media uniforme sobre primos, equivalente a β=0; las correlaciones térmicas a β distinto de cero requieren pesos de Gibbs. [Manuscrito](https://github.com/Nicolas11Leon/copeland-erdos-expansions/blob/35c9aa8d8efda0acce96c66752d1039ffc82d6b9/physics_paper1/nicolian-mathematical-physics-1.tex#L81)

**Precisar la hipótesis MASH.** En la varianza y en cada retardo aparecen covarianzas cruzadas entre uᵢ y fⱼ. La frase «uncorrelated with the input uₖ» debe especificar todos los pares de índices requeridos. La covarianza contemporánea por sí sola es insuficiente. Por ejemplo, con uᵢ iid uniforme y fⱼ=uⱼ₋₁−1/2 se tienen blancura y covarianza contemporánea nula, pero Cov(uᵢ,fᵢ₊₁)=1/12. Es un contraejemplo al paso probabilístico bajo la lectura débil, no un contraejemplo construido para la dinámica particular del circuito. Los datos Fibonacci estiman correlaciones; en ρ₁, −0,71408 y −5/7 redondean a valores distintos a cuatro cifras significativas. Para la rama k-bonacci el teorema de decaimiento demuestra cercanía a cero. Una ley de signos cuasiperiódicos requiere argumento adicional sobre amplitud, frecuencia y raíces dominantes. [Hipótesis y tabla](https://github.com/Nicolas11Leon/copeland-erdos-expansions/blob/35c9aa8d8efda0acce96c66752d1039ffc82d6b9/physics_paper1/nicolian-mathematical-physics-1.tex#L180)

Para reproducción, citar el SHA o versión que exporta `fibonacci_triple_residual` y `hypercube_corner_rank`. El tag v1.5.0 citado carece de los módulos correspondientes. Para rendimiento, comparar signo y momento con detección adaptativa de proximidad al umbral, midiendo coste por evento. Para innovación y verdadero impacto, probar la referencia de Lucas en un motor físico independiente y medir cuánto añade frente a controles convencionales espaciados por un último bit. Hacer pública una incidencia reproducible o una validación independiente aumentaría más el potencial que incorporar otro sistema físico por analogía.

## Calificaciones

Nicho y verdadero pesan por igual dentro de potencial. Global = (innovación + rigor + reproducibilidad + rendimiento + potencial)/5, redondeado al décimo al final. Rendimiento valora el coste de obtener una respuesta válida y la calidad de su medición. Potencial verdadero estima la utilidad transferible sustentada por las pruebas actuales. La escala expresa juicio editorial y técnico, sin pretensión de precisión estadística. Una nota global alta puede coexistir con una razón suficiente para aplazar la publicación.

| Paper | Innovación | Rigor | Reproducibilidad | Rendimiento | Nicho | Verdadero | Potencial medio | Global | Motivo dominante |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 1 | 9,5 | 9,4 | 7,7 | 9,0 | 9,6 | 7,6 | 8,6 | 8,8 | PDF presenta una conclusión distinta |
| 2 | 9,6 | 9,5 | 8,5 | 9,1 | 9,6 | 7,8 | 8,7 | 9,1 | Ley desplazada y umbrales de frontera |
| 3 | 9,7 | 9,8 | 9,7 | 9,4 | 9,7 | 7,9 | 8,8 | 9,5 | La excepción en base 4 queda certificada |
| 4 | 9,7 | 9,7 | 9,7 | 9,4 | 9,7 | 8,3 | 9,0 | 9,5 | Cota efectiva y control de excepciones |
| 5 / JOSS | 9,1 | 9,4 | 9,7 | 9,5 | 9,4 | 8,2 | 8,8 | 9,3 | Hashes y aplicaciones reproducidos |
| 6 | 9,4 | 9,6 | 9,6 | 8,9 | 9,5 | 7,7 | 8,6 | 9,2 | Prueba uniforme de la rama y referencia física |
| 7 | 8,9 | 8,9 | 9,4 | 9,0 | 9,3 | 7,1 | 8,2 | 8,9 | Distinguir orden, traza y rango de aparición |
| 8 | 8,9 | 7,7 | 8,9 | 9,0 | 9,0 | 6,7 | 7,9 | 8,5 | Enunciado de mezcla supera la evidencia |
| 9 | 8,8 | 6,6 | 7,3 | 8,4 | 9,0 | 6,8 | 7,9 | 7,8 | Oráculos de entrada y afirmaciones asintóticas |
| 10 | 7,8 | 6,9 | 8,4 | 8,8 | 8,5 | 6,3 | 7,4 | 7,9 | Corregir el lema y la referencia |
| Física 1 | 9,0 | 8,0 | 8,8 | 8,8 | 9,3 | 7,7 | 8,5 | 8,6 | Referencia cinemática fuerte, validación externa pendiente |

En la valoración anterior P3 y P4 tenían 9,5, JOSS 9,3, P6 9,1 y P7 8,9. P6 mejora por una prueba más fuerte y un caso reproducible de uso en física. La observación sobre V afecta al rigor de P7 aunque su nota global redondeada se mantenga. La bajada en reproducibilidad de P1 responde al artefacto que puede descargar el lector. No hay comparación histórica homogénea para los cuatro borradores de rama.

## Rendimiento y criterio de publicación

Repetí el reproductor de un millón de dígitos desde QA limpio y sin otros trabajos de esta auditoría en paralelo. Para los prefijos completos precargados obtuve Pierce 6,557 s, Engel 6,451 s, CF 22,285 s y Lüroth 8,062 s. Para 20 términos, 1,34 ms, 1,10 ms, 0,92 ms y 0,91 ms respectivamente. La primera ejecución concurrente dio 23,145 s, 18,535 s, 53,658 s y 17,257 s para los completos con los mismos hashes. El contraste cuantifica la sensibilidad a la carga. No es evidencia de una regresión respecto de otro commit. Para decidir una optimización de Python, perfilaría CF completo con los datos precargados y mediría por separado la generación de cifras para las consultas cortas. Aceptaría un cambio de motor al reproducir conteos, hashes y empates de frontera en condiciones pareadas, con memoria máxima y varias repeticiones.

Para pasar a publicación, primero sincronizar PDFs de P1 y P2 y versiones de software. Después corregir mezcla en P8, entradas y límites en P9, lema y bibliografía en P10, identificación de sucesiones en P7 y condiciones estadísticas de Física. La prueba externa con más retorno por esfuerzo es medir si Lucas–Källén descubre una clase de error que los casos de umbral habituales pasan por alto. Publicar por manuscrito permite avanzar con los resultados cerrados mientras maduran los demás.

## Cómo reproducir los controles decisivos

Desde un checkout limpio de cada SHA, usar Python 3.12 en el entorno de la rama. Para QA, añadir Hypothesis y ejecutar `PYTHONPATH=src python3 -m unittest discover -s tests -q`, `python3 scripts/bibcheck.py --offline`, los dos reproductores `paper/reproduce_*.py --verify` individualmente y los verificadores de P3, P4, P6 y P7 con `PYTHONPATH=src`. Para los borradores, ejecutar su verificador homónimo desde su propia revisión, con `--full-42` en P9. Compilar cada TeX desde su carpeta. Regenerar las tablas de P3 en una copia independiente, pues el verificador escribe rendimientos medidos en el archivo de tablas.

**Control Liouville.** Desde la rama de P9 ejecutar con `PYTHONPATH=src:paper9`. El segundo booleano detecta que el extremo superior excluye la constante, ya que su cola es estrictamente positiva.

```python
from fractions import Fraction
from math import factorial
import mpmath as mp
from verify_paper9 import mpf_to_unit_interval

partial = sum(Fraction(1, 10**factorial(k)) for k in range(1, 7))
for precision in (1800, 2000):
    mp.mp.dps = precision
    value = sum(mp.mpf(10)**(-factorial(k)) for k in range(1, 8))
    lo, hi = mpf_to_unit_interval(value, 1600)
    print(precision, lo == partial, hi <= partial)
# 1800 True False
# 2000 False True
```

**Control del PDF.** Extraer texto con `pdftotext -layout` del PDF que devuelve `git show 4e5cc6a:paper/expansions-copeland-erdos.pdf` y del nuevo PDF generado por latexmk en una carpeta temporal. Buscar «Unconditional non-convergence», «Conditional non-convergence» y «Optimal geometric-power first-digit threshold». En P2 buscar «Shifted Jager». Este control de contenido evita depender de fechas internas, marcas de compilación o diferencias de bytes.

**Control P8.** En cualquier base b=2, N≥3, elegir α=ln(2)/(2 ln N). Para cada n≤N, n^α≤√2. El valor medio sobre primos impares es entonces la media de 2/p y tiende a cero al ampliar el corte con esa elección de α. La familia prueba la falta de uniformidad en α y explica por qué un experimento con α fijo necesita una afirmación separada.

**Control P10.** Para α=−1/4 arrancar con w₀=1, aplicar wⱼ=wⱼ₋₁(j−3/4)/j y sumar los pesos. Para el corolario de repunits basta `pow(b,n,n)` en los pares admisibles y la prueba por el menor primo divisor de n. En P7, `(pow(5,n,11)+pow(9,n,11)) % 11` para n entre 0 y 5 reproduce un período de V sin cero.

### Seguimiento del Paper 1 · v1.1.0 en QA d22142f

El 8,8 de la tabla corresponde a 4e5cc6a. El TeX ya condicionaba la proposición 25 y el PDF de esa revisión aún enunciaba un teorema incondicional. En d22142f el único cambio del TeX del Paper 1 es la línea de fecha y versión. El PDF regenerado contiene tanto la hipótesis de la proposición 25 como el umbral de la proposición 8. Recompilé desde una exportación limpia de ese commit con latexmk y comparé las 1.620 líneas extraídas con pdftotext -layout. El texto completo coincidió exactamente con el PDF registrado.

Para este seguimiento subo reproducibilidad de 7,7 a 9,8 por la coincidencia integral del texto distribuido y el recompilado. Mantengo innovación 9,5, rigor 9,4, rendimiento 9,0 y potencial medio 8,6. La media pasa de 8,84 a 9,26, es decir **8,8 → 9,3**. El 9,3 previo mencionado por el autor carece de desglose por dimensión en el historial Markdown consultado. La comparación numérica trazable es la de estos dos commits consecutivos.
