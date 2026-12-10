# Informe OEIS
Creados (solo docs/oeis/): README.md, engel_copeland_erdos.md, pierce_copeland_erdos.md, pierce_champernowne.md, engel_champernowne.md, luroth_trap_family.md.
Nuevas: Engel y Pierce de CE (5,6,15,15,20,360.. / 4,17,35,133..), Pierce de Champernowne (8,80,81,18868..; 11 terminos), Luroth de sqrt(m^2-1)-(m-1) para m=2,3,5,9.
Ya en OEIS: Engel de Champernowne = A096166; D_m(m) = A191690. R(b)=b-3 trivial. L_max=M+5 y lcm(1..M): no se redactan (derivadas/enormes).
Verificacion: programas stdlib reproducen ceexp certified_interval (CE Engel/Pierce, Champernowne) y un oraculo exacto en Q(sqrt D) (Luroth, 17 terminos, coincide con tabla del paper3). A-numeros citados (A033308, A096166, A001601, A000051, A191690, A030168) comprobados. Los A033307 se cita via A096166 (no verificado directamente).
HALLAZGOS: curl/urllib a oeis.org dio 403; use WebFetch (no se falsifico user-agent). Pierce de Champernowne: a(11)=a(10)+1 y despues terminos de 140+ digitos. Sin gates de CI (solo docs).
IDEAS: comentario en A096166 con la racha b-3; comentario en A191690 sobre Pierce maximo M+5.
