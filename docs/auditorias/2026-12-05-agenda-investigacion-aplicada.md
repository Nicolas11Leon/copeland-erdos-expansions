# De ceexp a una decisión científica comprobable

5 de diciembre de 2026. Cuaderno de investigación sobre el árbol de trabajo local, con base Git `20260ba` y cambios locales en los Papers 6 y 7. Cálculos con Python 3.12.3. Se usaron los manuscritos locales, el certificador del artículo de software y fuentes primarias externas. El objetivo es elegir experimentos con un usuario, una decisión observable y una comparación que pueda refutar la utilidad propuesta.

## 1. Física computacional. Un patrón exacto para el umbral de dos cuerpos

Para masas en unidades naturales, sean el cuadrado de la masa inicial s y los cuadrados de las dos masas finales a y b. El decaimiento es cinemáticamente accesible si √s ≥ √a + √b. El momento de cada producto en reposo del progenitor es √λ/(2√s), con λ=(s−a−b)²−4ab, en la rama física. En la construcción siguiente s−a−b es positivo, de modo que el signo de λ decide la accesibilidad. [Particle Data Group, cinemática](https://pdg.lbl.gov/2025/reviews/rpp2025-rev-kinematics.pdf)

La proposición del [Paper 6](../../paper6/prime-root-remainder-chains.tex) identifica exactamente el signo de √Fₙ₊₄−√Fₙ₊₂−√Fₙ. Tomando s=Fₙ₊₄, a=Fₙ y b=Fₙ₊₂, la recurrencia da s−a−b=2Fₙ₊₁ y Cassini da λ=4(−1)ⁿ. En índices pares el momento es exactamente 1/√s. Al normalizar la masa inicial a uno, λ normalizada vale ±4/s² y el momento normalizado vale 1/s en el lado permitido. La dificultad aumenta sin cambiar la escala global y nunca se alcanza la igualdad para un índice finito. La identidad usa resultados clásicos. La propuesta aplicada es un conjunto de pruebas con signo y momento conocidos.

### Experimento con dos referencias

En 200 casos consecutivos se evaluaron x=a/s e y=b/s, primero como racionales, después redondeados a binary64. La referencia A usa las razones originales. La referencia B convierte ambos valores binary64 de nuevo a racionales exactos y calcula el signo que corresponde a esos bits. Aquí 1−x−y es positivo, por lo que la decisión física y el signo del discriminante de B siguen siendo equivalentes. La función de ceexp `fibonacci_triple_residual` encerró el residuo original en el semieje correcto en los 200 casos, con `prec_bits=64`.

| Expresión en binary64 | Signos correctos frente a A | Ceros frente a A | Signos opuestos frente a A | Discrepancias frente a B |
| --- | ---: | ---: | ---: | ---: |
| (1−x−y)²−4xy | 119 | 0 | 81 | 0 |
| 1−√x−√y | 37 | 163 | 0 | 163 |

El redondeo inicial de x e y cambió de lado 81 casos. En esas entradas el polinomio acertó la decisión que correspondía a los bits. En la resta se perdió además información durante la evaluación. Los conteos corresponden a esta familia deliberadamente difícil y al orden de operaciones indicado. Una API que recibe masas ya redondeadas necesita su propia referencia B construida en el punto exacto donde recibe las masas. Dos familias de entradas distintas pueden convertirse en los mismos bits.

### Extensión vinculada al Paper 7

Para U₀=0, U₁=1, Uₙ₊₁=C Uₙ−d Uₙ₋₁, toma a=Uₙ₋₁, b=Uₙ₊₁ y s=a+b+2Uₙ. La cantidad Hₙ=Uₙ²−Uₙ₋₁Uₙ₊₁ satisface H₁=1 y Hₙ₊₁=dHₙ por sustitución. Entonces λ=4dⁿ⁻¹. Para d=1 y C≥3 se obtiene una familia siempre permitida con las raíces de T²−CT+1 que aparecen en el [Paper 7](../../paper7/nicolian-operator-family.tex). Para d=−1 y C≥1 se alterna de lado. El cociente de masas √(b/a) tiende a la raíz dominante de T²−CT+d. El parámetro C regula la asimetría y n la cercanía normalizada al umbral. Se comprobó la igualdad con enteros en 3.582 configuraciones. La conexión concierne a la recurrencia de traza, sin asignar una interpretación física al operador modular del manuscrito.

**Prueba externa propuesta.** Usar una rutina concreta de cinemática, registrar versión, unidades y contrato de entrada, y comparar su decisión y momento con ambas referencias. Incluir un control sencillo de distancias en unidades de último lugar a cada lado y casos ordinarios de fase espacial. Medir falsos canales abiertos, falsos cierres, momento relativo en canales abiertos y coste por evento. Evaluar una ruta rápida que recurra a intervalos o precisión adicional solo cerca de la frontera. Si ambos conjuntos detectan lo mismo al mismo coste, el resultado defendible es un patrón de validación analítico. La tasa de impacto práctico exige además una muestra representativa de un flujo científico concreto. En esta investigación se ensayaron expresiones de Python. ROOT queda como comparador externo. [Implementación de TGenPhaseSpace](https://root.cern/doc/v624/TGenPhaseSpace_8cxx_source.html)

## 2. Ingeniería. Cuántos pulsos puede garantizar un acumulador

El modelo A del Paper 6 suma una entrada al resto y emite un bit de acarreo. En un acumulador digital ideal de primer orden, con fase inicial r₀ e incrementos en [u−ε,u+ε] dentro de [0,1), el total de pulsos al ciclo k es la parte entera de la fase acumulada. Los dos extremos constantes son admisibles y dan el mínimo y el máximo. Por tanto, la palabra de N bits es idéntica para toda entrada admisible si y solo si para cada k≤N coinciden floor(r₀+k(u−ε)) y floor(r₀+k(u+ε)). El argumento admite variación ciclo a ciclo dentro de la banda. Una política distinta para los empates exige ajustar el verificador.

Para u=3/8 y ε=1/100000 de escala completa, r₀=0 garantiza 7 ciclos y el primero ambiguo es el 8. Con r₀=1/16 se garantizan 6.252 y el primero ambiguo es el 6.253. Para u=p/q reducido, las fases ideales ocupan q puntos equiespaciados. Situar el umbral entre dos puntos maximiza la distancia mínima a 1/(2q), lo que garantiza cualquier N con Nε<1/(2q). Esto da una regla de diseño y explica el cambio. No implica mejora de ruido ni de espectro y requiere que la fase y su reinicio sean controlables.

**Validación propuesta.** Elegir un modulador de densidad de pulsos con entrada cuantizada o estimada, comparar fase de fábrica y fase centrada frente a emulación bit a bit, e inyectar perturbaciones admisibles en los extremos y en el interior. Registrar la primera divergencia y la duración del prefijo garantizado, incluidos los efectos de la cuantización del registro de fase. Buscar una aplicación que realmente requiera un prefijo determinista, como autocomprobación tras un reinicio. Los tonos por patrones de bits ya están descritos en la literatura de convertidores. Esta prueba midió el prefijo, sin adquirir señales de hardware. [Analog Devices, MT-023](https://www.analog.com/media/en/training-seminars/tutorials/mt-023.pdf)

## 3. Astronomía. Sensibilidad de la etiqueta de conmensurabilidad

Períodos de Kepler-223 b, c, d, e en días tomados de la solución Mills et al. de 2016 en el archivo de NASA. Para cada par calculé el cociente exterior/interior, con extremos opuestos para numerador y denominador. El rectángulo usa los límites marginales reportados. Su cobertura conjunta depende de la correlación y no se ha estimado. El [certificador del artículo de software](../../paper/reproduce_applications.py) identifica el racional estrictamente más próximo en todo el intervalo, entre denominadores hasta Q. [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/overview/Kepler-223) · [Mills et al.](https://doi.org/10.1038/nature17445)

| Par | Intervalo del cociente, aproximado | Etiqueta para Q=10 | ¿Contiene el racional? | Primer Q≥10 sin garantía de esa etiqueta |
| --- | --- | --- | --- | ---: |
| c/b | 1,333178–1,333397 | 4/3 | Sí | 1072 |
| d/c | 1,501948–1,502163 | 3/2 | No | 117 |
| e/d | 1,333771–1,333896 | 4/3 | No | 299 |

Los cálculos usan fracciones exactas antes de redondear la tabla. Es un control positivo en una cadena conocida. La libración de ángulos resonantes requiere información dinámica. El primer Q de pérdida caracteriza sensibilidad de la clasificación al conjunto de fracciones candidatas. No mide por sí solo fuerza de resonancia. Para validar el filtro, fijar previamente el orden de las resonancias físicamente relevantes, incorporar muestras conjuntas de parámetros orbitales y comparar selección por razón central, selección por distancia normalizada y selección certificada. Medir sistemas dinámicamente confirmados recuperados con el mismo presupuesto de integraciones, incluyendo controles negativos y sistemas ajenos al ajuste.

## 4. Economía. Robustez de una infracción bajo redondeo

Precios exactos p₁=(2,1), p₂=(1,2). Elecciones registradas x₁=(1,01; 1), x₂=(1; 1,01). En cada fecha el presupuesto es el gasto de la cesta elegida. Ambas cestas alternativas son estrictamente asequibles en la fecha de la otra: los dos márgenes son 0,01. Hay un ciclo que viola el axioma generalizado de preferencia revelada (GARP). Si cada cantidad admite ±ε independiente, cada margen puede caer como máximo 6ε. Para ε<1/600 la violación es forzosa. En ε=1/600 basta que un margen se anule para perder la garantía de estricta positividad de ambos, pero un empate con la otra desigualdad estricta todavía viola GARP. Para ε>1/600 existen cestas próximas con un margen negativo, y el centro sigue violando GARP. A ε=0,002 se exhiben x₁=(1,008; 0,998), x₂=(1,002; 1,012) con márgenes −0,002 y +0,022. Esas dos elecciones sí son compatibles con GARP.

**Investigación propuesta.** Estimar el menor radio que vuelve ambigua una conclusión y producir dos configuraciones de datos que atestigüen ambos resultados. Varian ya estudió el error de medición. Una contribución exigiría datos reales con precisión original recuperable, un control con optimización convencional y un certificado verificable para varias observaciones que respete presupuestos y dependencias compartidas. El certificador escalar de ceexp no implementa ese problema multivariante. Si las cantidades son fichas discretas exactas, el supuesto de incertidumbre requiere otra justificación. [Varian, Journal of Econometrics](https://doi.org/10.1016/0304-4076(85)90150-2)

## Reproducción

Desde la raíz del proyecto, copiar el bloque en un archivo y ejecutar `PYTHONPATH=src:paper python3 archivo.py`. El algoritmo usa la librería local para los intervalos astronómicos y para el residuo de Fibonacci. Las demás cuentas usan la biblioteca estándar. El ámbito de esta revisión comprende contrastes numéricos locales y ejemplos analíticos. Quedan pendientes confrontación con software científico externo, medición sobre hardware, validación poblacional y búsqueda sistemática de prioridad bibliográfica.

```python
from fractions import Fraction as F
from math import floor
from reproduce_applications import make_best_rational_certifier

periods = [tuple(map(F, row.split())) for row in (
    "7.38449 .00022 .00022", "9.84564 .00051 .00052",
    "14.78869 .00027 .00030", "19.72567 .00054 .00055")]
for (a, am, ap), (b, bm, bp), target in zip(
        periods, periods[1:], [F(4, 3), F(3, 2), F(4, 3)]):
    lo, hi = (b-bm)/(a+ap), (b+bp)/(a-am)
    pair = [target.numerator, target.denominator]
    assert make_best_rational_certifier(10)(lo, hi, None) == pair
    first = next(q for q in range(10, 20000)
                 if make_best_rational_certifier(q)(lo, hi, None) != pair)
    print(target, round(float(lo), 9), round(float(hi), 9),
          lo <= target <= hi, first, round(float((b/a/target-1)*10**6), 2))
for phase in [F(0), F(1,16)]:
    u, e = F(3,8), F(1,100000)
    print(phase, next(k for k in range(1,10001)
                      if floor(phase+k*(u-e)) != floor(phase+k*(u+e))))
def margins(x, y):
    dx, dy = x[0]-y[0], x[1]-y[1]
    return 2*dx+dy, -dx-2*dy
print(margins((F("1.01"), F(1)), (F(1), F("1.01"))))
print(margins((F("1.008"), F(".998")), (F("1.002"), F("1.012"))))
from math import sqrt
from collections import Counter
from ceexp import fibonacci_triple_residual
fib = [0, 1]
for _ in range(204):
    fib.append(fib[-1] + fib[-2])
counts = Counter()
for n in range(1, 201):
    a, b, s = fib[n], fib[n+2], fib[n+4]
    exact = 4*(-1)**n
    assert (s-a-b)**2 - 4*a*b == exact
    cert = fibonacci_triple_residual(n, prec_bits=64)
    assert (cert.lower_bound > 0 if exact > 0 else cert.upper_bound < 0)
    x, y = float(F(a,s)), float(F(b,s))
    for name, estimate in [
            ("polynomial", (1-x-y)**2-4*x*y),
            ("mass subtraction", 1-sqrt(x)-sqrt(y))]:
        kind = "zero" if estimate == 0 else "correct" if (estimate>0) == (exact>0) else "opposite"
        counts[name, kind] += 1
print(sorted(counts.items()))
def sign(x):
    return (x > 0) - (x < 0)
separation = Counter()
for n in range(1, 201):
    s = fib[n+4]
    x, y = float(F(fib[n], s)), float(F(fib[n+2], s))
    X, Y = F(x), F(y)
    rounded = sign((1-X-Y)**2 - 4*X*Y)
    separation["sign change on input conversion"] += rounded != (-1)**n
    separation["polynomial differs from exact rounded inputs"] += sign((1-x-y)**2-4*x*y) != rounded
    separation["mass subtraction differs from exact rounded inputs"] += sign(1-sqrt(x)-sqrt(y)) != rounded
print(separation)
cases = 0
for d, first_c in [(1, 3), (-1, 1)]:
    for c in range(first_c, 11):
        a, mid = 0, 1
        for n in range(1, 201):
            b = c*mid - d*a
            if n >= 2:
                s = a+b+2*mid
                assert (s-a-b)**2 - 4*a*b == 4*d**(n-1)
                cases += 1
            a, mid = mid, b
print("Lucas", cases)
```
