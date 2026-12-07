# Tres frecuencias en el catálogo de homometría cosmológica

Simulación de fondos FLRW prescritos, m=3, epsilon=1, acoplamiento
conforme, pulsos simétricos del catálogo publicado. No hay
observaciones cosmológicas ni dinámica gravitatoria en esta prueba.

Fuente del modelo y del segundo integrador:
https://github.com/sgarcia87/cosmological-homometry
(ruta archive/05-nonconformal/code/check_nonconformal.py).
Para repetir, indicar la raíz de la copia pública del repositorio
con ese archivo. No se incluye la copia del repositorio.

    OPENBLAS_NUM_THREADS=1 python test.py /ruta/cosmological-homometry
    OPENBLAS_NUM_THREADS=1 python full_blocks.py

Se probaron 1.324 pares de extremos espectrales por familia, con
paso 1/4 de unidades del modelo, y espaciamientos 1:1, 1:2 y 2:1.
Para cada par de extremos, el modo central corresponde a la razón
analizada. Cada combinación se evaluó sobre todos los pares de
historias, con etiquetas originales (sin cocientar por inversión).
Se elige el máximo del contraste para el par más difícil de cada
catálogo. Se optimiza una rejilla, no un continuo.

## Métrica

Se promedian completamente una fase común y un retardo. En el sector
de u+v pares sobrevive una única coherencia no diagonal entre
(v,0,u) y (0,u+v,0) para espaciados u:v coprimos. Su contribución
a la distancia de traza equivale al módulo de la diferencia de ese
elemento entre historias. Se verificó que las ocupaciones de las
historias coinciden a precisión numérica, como exige la identidad
analítica del catálogo. La matriz de transferencia se refina para
repetir los ganadores. Para 4, 8 y 16 historias, en el mejor plan
equiespaciado se recalculó el par más difícil con la ODE completa
por vía independiente. En 32 historias se hizo la refinación, no
la comprobación con el otro integrador completo.

Como control, se suman los bloques completos de número y frecuencia
hasta 8 pares. Cuando ambas historias tienen las mismas ocupaciones,
cada bloque es la diferencia de dos operadores de rango uno
con la misma traza; su aporte es la norma del producto exterior
de los vectores, evitando cancelar dos números cercanos. Al usar
secciones numéricas, se impone la igualdad teórica de magnitudes,
en vez de contar errores numéricos de la diagonal. La cola se acota
mediante los coeficientes binomiales en la ocupación numérica máxima;
eso no convierte la integración en aritmética de intervalos.

## Resultado

1:1 produjo la mejor separación para el peor par en los 4 tamaños.
El contraste estimado del primer sector para 4, 8, 16, 32 historias
fue aproximadamente 5,7e-7, 1,7e-10, 1,8e-13 y 1,9e-16.
Para las mejores ternas equiespaciadas, incluir sectores restantes
hasta 8 pares aumentó la peor separación menos del 1% en cada tamaño.
Eso no justifica uso experimental: en el modelo, la ventaja de
elegir modos equiespaciados no basta para sostener una separación
medible al crecer el catálogo. Las cifras no son cotas rigurosas
del error de integración, generalización asintótica ni planos
experimentales. El envío del plan de 16 historias al catálogo de 32
dio el mismo trío ganador en esta rejilla, no un test científico ciego.

## Difracción: control separado de búsqueda de datos

https://doi.org/10.1021/acs.chemmater.0c04352.s002
Se descargó e inventarió la colección de Schlem et al.: contiene 8
estructuras CIF de Li3YCl6 (dos preparaciones, 150 a 300 K), además
de estructuras de bromuro. No contiene el perfil medido de Sebti
ni las entradas FAULTS de su figura a 303 K. Puede servir para
un control separado con estructuras medias, no para validar
con datos brutos la prueba de Observa Lab. No se enviaron correos
ni se publicaron archivos.
