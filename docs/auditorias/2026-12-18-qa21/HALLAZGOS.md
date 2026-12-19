# Correcciones matemáticas y resultados reproducibles

Corte local de qa en e9f8b5a. Las líneas se refieren a los originales del [inventario](inventario.txt). Los resultados propuestos se deducen aquí. No se ha establecido prioridad bibliográfica.

## P18 — La longitud de coincidencia no tiene el orden anunciado

**Proposición 5.2, líneas 324–332.** La predicción uniforme $L(b)=Θ(π(q)\log b)$ es falsa. La propia familia siguiente mantiene fijo el menor factor primo impar y hace crecer la base sin límite.

Tómese $b=10·4^j$, $j≥1$. Cumple $b≡4$ módulo 6, $q=5$, $m=(b-1)/3$. Escribamos $X=bC_b-2$ y $Z=Z_b$. Los primeros cuatro bloques de X son 3,5,7,11. Los de Z son 3,7,11,13. Todos son dígitos individuales. El resto tras cuatro dígitos es menor que $b^{-4}$. Si $U=mX-1$ y $V=mZ-1$, al multiplicar los extremos racionales se obtiene

$$
2/b+2/b^2 < 3U < 2/b+2/b^2+5/b^3,\qquad
4/b+4/b^2 < 3V < 4/b+4/b^2+3/b^3.
$$

Para $b≥40$ esto implica $0<U<1/(2m-1)$, $0<V<1/(m-1)$ y $0<X<4/b$. Por tanto el primer dígito de C es $b/2$ (pues $(b/2-1)C<1$), su resto es $X/2$, y los siguientes dígitos son $e_2(C)=2m$ y $e_1(Z)=m$. Por inversión de los intervalos anteriores,

$$
3b/2-2 < 1/U < 3b/2-1,\qquad 3b/4-1 < 1/V < 3b/4.
$$

Así, **$e_3(C)=3b/2-1$ y $e_2(Z)=3b/4$**. La coincidencia después de alinear los restos tiene longitud cero para toda esta familia. Los pares son (59,30), (239,120), (959,480), (3839,1920), (15359,7680). Aumentar la precisión no elimina esta divergencia.

**Reemplazo defendible.** Si los restos alineados son $u≠v$ y comparten dígitos de Engel $a_1,…,a_L$, entonces $|u-v|\prod_{j=1}^L a_j<1$. Cada paso multiplica su diferencia por el dígito común y ambos restos permanecen en [0,1). Es una cota necesaria. La posición de la primera frontera entre ambos restos también importa. Para obtener una condición suficiente, exigir que el intervalo entero de restos quede en el mismo cilindro en cada paso.

**Base 2818.** Los cortes de Python [2:60] y [1:59] verifican $e_3(C),…,e_{60}(C)$ frente a $e_2(Z),…,e_{59}(Z)$. Los números impresos corresponden a $e_{61}(C)=21192366276388572416284$ y $e_{60}(Z)=21192366076587959144814$. Cambiar índices y conservar las 58 coincidencias. Una búsqueda finita sin coincidencias posteriores no demuestra exclusión universal.

**Teorema 5.1, prueba (1), alrededor de L308.** La división correcta es $b^2/(3b+5)=m-2/9+25/[9(3b+5)]$, en lugar de 10 en el numerador residual. La cota estricta sigue siendo válida. El paso de $0<Z<1$ a $e_1(C)=b/2$ requiere la cota posterior $Z<3/b+6/b^2<4/(b-2)$. Moverla al inicio. La identidad de restos en bases $4^r$ se conserva.

## P21 — La fracción reducida determina el factor

**Teorema de escalamiento, L216–226.** La identidad de desplazamiento de dígitos es correcta. La generalización a solo dos factores falla incluso con traslación entera. Para $β=bα-r/s$, $s>0$, y convergente reducido $p/q$ de α, definir

$$
h=\gcd(bsp-rq,sq),\qquad Q=sq/h.
$$

La matriz entera natural tiene determinante $bs^2$. Se tiene $h\mid bs^2$ por la adjunta y la coprimalidad de p y q. Por ejemplo $b=2,r=1,s=3,p/q=2/3$ da $h=9$, que no divide 6. Si A es el cociente siguiente, $1/(q^2|α-p/q|)=A+θ$ con $0<θ<2$ para α irracional. El error transformado se multiplica por b. Si $A>2bs^2$, el criterio de Legendre garantiza que la imagen reducida es convergente. Su cociente siguiente B cumple

$$
B=\frac{h^2}{bs^2}(A+θ)-θ',\qquad 0<θ'<2.
$$

En base 10 con s=1 hay cuatro factores posibles, **1/10, 2/5, 5/2 y 10**, según el MCD sea 1,2,5 o 10. Para una sola irracional $α=[0;2,A_1,10,A_2,10,…]$ con $A_j=10^{j+2}$, todos los denominadores inmediatamente anteriores a cada $A_j$ son congruentes con 2 módulo 10 por recurrencia. Con $β=10α-4$ el factor tiende a 2/5 en esa subsecuencia. Esto descarta que baste elevar el umbral. El ensayo independiente con $α=[0;2,A+t]$ en la notación de cociente completo, $1/3≤t≤2/3$, certifica pares (1000,399), (10000,3999), (100000,39999), (1000000,399999).

**L233–255.** Una equivalencia de orden no da multiplicación exacta. Para $x=0.101$ decimal y separaciones 1,2,3,4, los cocientes tras 1/10 son 999, 99999, 9999999, 999999999. En este ejemplo $B_{g+1}=100B_g+99$. Para $x=0.011$ se obtiene 990, 9990, 99990, 999990. La fórmula de cero inicial daría 1000 en el primer caso de esta segunda serie. El término posterior importa al aplicar el piso. Incluso 49825 por 100 da 4982500, distinto de 4998250 impreso. Sustituir la igualdad por un límite del cociente y una cota de error. Para m fijo, el MCD del numerador truncado con la potencia de b se estabiliza en la parte de $d_m$ soportada por los primos de b, pues los otros términos son múltiplos de $b^{g+1}$. Esto permite justificar el factor asintótico. Un máximo grande en una muestra de números metálicos tampoco prueba que la sucesión de cocientes sea no acotada.

## P19 — El censo se sostiene, el dominio importa

**L60 y L188.** Para $2≤b≤500$ y $p≤10^5$, el barrido directo arroja los siguientes recuentos, usando literalmente las congruencias.

| Dominio | Módulo p² | Módulo p³ |
|---|---:|---:|
| Todos los primos | 1116 | 133 |
| Solo primos impares | 992 | 71 |
| p > b | 387 | 1 |

Solo la última fila reproduce el resultado escrito, con (68,113). Por ejemplo $26^2=676≡1$ módulo 27. Además para $b=4,p=3$ se obtiene $f_4(9)=f_4(3)=1$, aunque $4^2$ no es 1 módulo 9. Añadir $p>b$ a la equivalencia con Wieferich y al barrido, como ya hace P8. L130 llama infinito a un conjunto de dos elementos. L176 incluye $m=50000$ y entonces $4m^2+1=10000000001$.

**L116–135.** El verificador estándar reenumera hasta $10^7$. El [censo independiente](censo19.cpp) cubre todos los pares $2<p<q$, $pq≤10^{10}$ con orden impar de 2 módulo p y $q≡2$ módulo ese orden. Comprueba la segunda congruencia antes de verificar primalidad por división exacta. Los 2797 primos elegibles dan 326544180 candidatos impares. El filtro adicional $q≡±1$ módulo 8 reproduce exactamente 163272121. Conviene explicitarlo. Se recuperan solo 20737, 228727 y 3543720833.

### Propuesta de corolario para P7, P8 y P19

Sean $p,q>b$ primos distintos y $d=\gcd(p-1,q-1)$. Si $g_b(pq)=0$, entonces

$$
2^{(p-1)/d}≡1\pmod p,\qquad 2^{(q-1)/d}≡1\pmod q.
$$

En efecto, elevar la primera congruencia recíproca $b^{q-1}≡2$ módulo p a $(p-1)/d$ hace el exponente múltiplo de $p-1$. Intercambiar p y q. Se deduce que **los órdenes de 2 módulo p y q son coprimos**, pues dividen respectivamente dos enteros coprimos. Más aún, en cada grupo cíclico la ecuación correspondiente tiene d raíces si pasa el filtro y cero en otro caso. Por el teorema chino del resto hay exactamente $d^2$ clases de bases módulo pq que satisfacen ambas ecuaciones cuando pasa el filtro. Solo las bases $2≤b<\min(p,q)$ dan automáticamente la equivalencia con el cero en cuestión.

[emp] 4371 pares de primos impares hasta 500. El filtro módulo 8 deja 990 y el reforzado 555, una reducción adicional de 435/990. En 76491 ternas con bases 2 a 20 y $b<p<q$ sobreviven los cinco ceros encontrados por barrido directo. Las 21 filas numéricas del manuscrito pasan el filtro. También se enumeraron todas las clases módulo pq para los 276 pares de primos impares menores que 100. El recuento fue siempre cero o d², según el criterio. No se infiere una densidad asintótica.

## P20 — Qué prueba la comparación de empaquetamientos

**L46, L61–74 y L93–105.** Distinguir admisibilidad módulo 24, aparición efectiva y completitud global. El filtro por sí mismo solo descarta clases. Un primo racional $p≡1$ módulo 3 se descompone en los enteros de Eisenstein. Llamarlo primo de Eisenstein como elemento del anillo es incorrecto. Por ejemplo $7=(3+ω)(3+\bar ω)$ con $ω^2+ω+1=0$. La identificación con esferas de Ford necesita explicitar la normalización y la sobreyectividad para pasar de 277 valores a una igualdad infinita.

El recorrido modular independiente con cuádruplas gaussianas ordenadas cierra en 960 estados módulo 24 y confirma exactamente los residuos 0,1,4,9,12,16. El verificador rápido usa norma 15000 en la órbita completa y 2000000 en el subárbol, frente a 250000 y 5000000 descritos. Da 337 casos de frontera y el texto 530. Son cortes distintos. La ejecución 3D llega a 500 y no reproduce por sí sola los topes 2500 y 10000.

**Tabla 1, L109–127.** Tomar 120 elementos y cortar a 350 deja solo 333 dígitos 2D y 288 dígitos 3D. Al extender a 350 efectivos, se mantienen 249 y 56 cocientes positivos certificados respectivamente con el tope actual. Las medias geométricas aproximadas son 2,754430 y 191,991608. El pico de 106 dígitos se reproduce. No demuestra convergencia a la constante de Khinchin ni completitud. Cualquier cambio después del prefijo conserva todos sus cocientes certificados. Probar omisiones inyectadas antes y después del pico, fijar el tamaño de muestra y medir falsos positivos.

**Repetición independiente de los dos cortes grandes.** [orbitas20.cpp](orbitas20.cpp) enumera por reflexiones ascendentes y elimina duplicados por igualdad de tuplas ordenadas. Se recuperaron 3498301 quíntuplas y 1667 valores admisibles hasta 2500, y 5791618 cuádruplas con esfera fija de curvatura 1 y 6667 valores admisibles hasta 10000. Cero ausencias en ambos. Para la cobertura basta construir testigos para cada valor y aplicar la restricción módulo 3. No hace falta suponer que el recorrido ascendente agota la órbita infinita.

## Observaciones adicionales

- **P5, paper.md L36–51.** El texto cita seis acompañantes y 326 pruebas. Delimitar la versión histórica de los tiempos y del conteo. El índice actual contiene otros veinte manuscritos. El comando de reproducción verifica conteos, índices y hashes. No valida los cocientes de velocidad publicados.
- **P9, L142 aproximadamente, teorema de inyectividad.** Para b=1 se define $δ=|r'_0-r_0|$ pero se emplea diferencia orientada. Tomar $r_0=3/4,r'_0=1/2$. La diferencia módulo 1 es 3/4 y δ es 1/4. Ordenar los estados o escribir $(r'_k-r_k)\bmod1=(r'_0-r_0)\bmod1$. La cota de divergencia para b≥2 queda intacta.
- **P11, L132–144.** Matizar «can never … certify continued-fraction convergents». Que el exponente asintótico no alcance 2 excluye la garantía por esa estimación. Si se desea excluir convergentes para todo n suficientemente grande, añadir la cota inferior del primer sumando omitido y comparar con $1/B_n^2$. No excluir términos iniciales. Como contraejemplo literal, tomar $m_1=2,m_2=2,b=4$. La expansión empieza por $0.2210…_4$, en $[41/64,165/256]$, lo que da $[0;1,1,…]$ y por tanto el convergente $1/2$.
- **P14, teorema de polígonos.** Recuperar el umbral de la edición local previa. Para $u=2π/n$, el déficit $1-\sin(u)/u$ aumenta con u en (0,π), por la derivada de $\sin u-u\cos u$. Para n de 7 a 200, usar $π<355/113$ y los tres primeros términos alternados del déficit. Añadir $2(355/113)^2/(3·200)$ por la cola. Se obtiene una cota superior de 0,994993. Desde n=6 hasta 200, $π>333/106$ y dos términos dan una cota inferior de 1,134579. Por positividad toda subsucesión infinita estrictamente creciente que empieza en 7 o más tiene exactamente un deslizamiento, y 6 no lo garantiza. [Cálculo racional](limites.py).
- **P16, L172.** Elegir el menor maximizador del conteo de divisores con multiplicidad r. Un maximizador arbitrario puede tener exponentes mayores que r. En r=1 y x=12, tanto 6 como 12 tienen dos factores primos distintos. La cota superior por multisets tampoco requiere limitar los exponentes.
- **P17, L67–76 y L94.** Si todos los bloques son el dígito b−1 y todos los huecos son cero, la serie vale 1. Permitir ese extremo o excluir la cadena saturada. En la cascada, para justificar la desigualdad estricta frente a la serie geométrica usar que algún incremento supera 1 por $G_k→∞$. Comparar la segunda contribución con la primera no demuestra ese punto. La etiqueta M2 significa hueco lineal $g(k)=k$ en P17 y dos ceros fijos en la notación de P21. Usar $M_{g(k)=k}$ y $M_{g≡2}$ al relacionarlos.
