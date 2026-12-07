# Homometría cosmológica: coste de la primera coherencia de tres modos

Nota de cálculo, no afirmación de prioridad. Punto de partida:
https://github.com/sgarcia87/cosmological-homometry/blob/main/docs/NOTE.md
(sección 5.1). En su modelo de pares comprimidos independientes,
z_j -> z_j exp(i theta + 2 i omega_j t). Se promedian completamente
una fase común y un retardo. Las coherencias entre números n,m
sobreviven si simultáneamente sum(n-m)=0 y omega.(n-m)=0.

Sean tres frecuencias distintas ordenadas y sean sus dos separaciones
a,b>0. Si a/b no es racional, no existe coherencia no diagonal que
sobreviva. Si (a,b)=h(u,v), con u,v coprimos positivos, los vectores
enteros que satisfacen ambas condiciones son los múltiplos de
(v,-u-v,u). La primera coherencia posible está, por tanto, en el sector
de **u+v pares** (u+v conteos totales por cada lado) entre los estados
(v,0,u) y (0,u+v,0). Es única como pareja no ordenada en ese sector.
Es prueba directa: se resta omega_1 de las tres frecuencias con la
ecuación de suma cero, quedando u*k2+(u+v)*k3=0. Coprimalidad da el
generador; sus partes positiva y negativa pesan u+v. Igualar los dos
lados antes exigiría una parte positiva más pequeña, imposible.

En este sector, para dos historias con las mismas ocupaciones por
modo, el aporte a la distancia de traza de dos estados promediados
es

    prod(1-q_j) * |z_1|^v |z_2|^(u+v) |z_3|^u
        * |exp(i Phi_A)-exp(i Phi_B)|,

donde q_j=|z_j|^2 y Phi=v phi_1-(u+v) phi_2+u phi_3. Los bloques
diagonales se cancelan al restar; queda una matriz hermítica con
dos valores propios +/- el módulo del único elemento no diagonal.
Si q_j=q, el prefactor se reduce a (1-q)^3 q^(u+v). A igualdad de
ocupación, 1:1 es el diseño de orden mínimo. No garantiza distinguir
una pareja, porque Phi_A y Phi_B pueden coincidir. Tampoco es una
cota de la distancia de traza total, ni una observación cosmológica
real. Retardo finito, copias con reloj compartido y preparación
diferente son otros modelos.

fase_cosmo.py verifica por enumeración los sectores de una muestra
de razones enteras. Esta comprobación finita no sustituye la prueba.
