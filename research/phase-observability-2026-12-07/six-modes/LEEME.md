# Más modos en la homometría cosmológica: prueba numérica y control exacto

Modelo FLRW prescrito de https://github.com/sgarcia87/cosmological-homometry.
Pulsos simétricos, m=3, amplitud 1, acoplamiento conforme. Dos promedios
ideales: fase común y retardo ilimitado. No son datos observados.
Se conserva la terna ganadora 3,25 / 7,25 / 11,25 del trabajo anterior.
Se enumeran las 42 extensiones posibles con 0–3 modos añadidos en la
rejilla omega=3,25+j, j=0..8: 1+6+15+20. Para cada presupuesto
se maximiza el contraste del peor par en el sector de dos pares
en las 16 historias. Se congelan los cuatro planes y se evalúan
en las 32 historias sin elegir de nuevo. Los catálogos comparten
familia de construcción; no es una validación de transferencia
a otro modelo ni una búsqueda continua o de óptimo universal.

## Medición

Dentro de un sector de N pares, se agrupan las ocupaciones n por
la suma ponderada n·j. Se calcula la distancia de traza de las
diferencias rango uno por norma del producto exterior (misma traza,
como exige igualdad de las ocupaciones). Se suman sectores hasta N=5
y se estima una cota para la cola usando el q máximo numérico.
Se repite la integración con mayor resolución para cada plan.
No es una garantía de error numérico por aritmética de intervalos.

Peor contraste de los 496 pares en la evaluación con 32 historias:
aproximadamente 1,87e-16, 3,42e-16, 4,94e-16 y 8,29e-16 con 3, 4, 5 y
6 modos, respectivamente. El mejor plan de seis modos observado
supera por un factor 4,43 la terna y por un factor 1,48 un plan fijo
de seis canales elegido sin usar fases. Esa ganancia no vuelve
medible el contraste. Se requiere un número mayor de modos por
preparación; no son comparaciones a igual hardware.

Si dos ternas se preparan y promedian independientemente, dos veces
la distancia de una sola terna acota la distancia del producto.
Esa cota en el peor par de la terna es ~3,75e-16; el plan de seis modos
la supera en este caso. La probabilidad media total de pares del plan
de seis modos es 2,014 veces la terna y no exactamente el doble.
Las copias con la misma fase/retardo ocultos corresponden a otro
modelo y no están cubiertas por el control de repeticiones.

## Importa qué relaciones se añaden: control entero

Para fases en un toro, un vector entero k corresponde al carácter
exp(i k·phi). La igualdad de caracteres en generadores equivale
a la igualdad en el retículo que generan, no sólo en un espacio de
filas de rango real dado. Las relaciones seleccionadas tienen rango
máximo y, a dos pares, índice uno en el núcleo entero de las
restricciones de suma y frecuencia (forma normal de Smith).
Esto presupone ocupaciones no nulas y comparaciones exactas; no es
una afirmación de estabilidad frente a ruido.

Contraejemplo separado, sintético y no atribuido a los fondos FLRW:
offsets 0,8,13,18,21,25,27,36,41,42 más un desplazamiento positivo.
A dos pares, el rango ya es 8 (el máximo) pero el índice es 2.
Todas las relaciones a dos pares tienen coeficiente par en 25,
así que una inversión de fase por pi allí no se distingue, incluso
con el conjunto completo de coherencias de ese orden. A tres pares
8+8+25=0+0+41 rompe esa ambigüedad, y la forma de Smith verifica
índice 1 al incluir las relaciones hasta dicho sector. La
comprobación es entera. No se afirma que esas fases sintéticas se
realicen en nuestro catálogo FLRW ni prioridad bibliográfica.

## Reproducción
Python 3.12; NumPy, SciPy, SymPy. Unidad BLAS opcional.

    sha256sum -c SHA256SUMS
    OPENBLAS_NUM_THREADS=1 python mas_modos.py
    OPENBLAS_NUM_THREADS=1 python lattice.py

test.py conserva la implementación del experimento anterior
y proporciona la función de cálculo de modos. El ZIP no cambia
el repositorio ni se ha depositado en Zenodo.
