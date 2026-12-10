**Proyecto de Fenómenos de Transporte (IIQ2003) acerca de Almacenamiento de Hidrógeno en adsorbentes porosos**
*Pedro de la Barra, José Ignacio Moreno y Lucas Olate - Grupo 8*

**Descripción general breve del proyecto y su relevancia sustentable:**
El hidrógeno verde ($H_2$) se perfila como una de las opciones más prometedoras para descarbonizar sectores \textit{hard to abate} como la siderurgía, el transporte pesado y la aviación [1]. Principalmente, por su alta densidad energética gravimétrica (120 MJ/kg) [2, 3]. No obstante, su baja densidad gravimétrica a condiciones ambientales dificulta su almacenamiento de forma eficiente y segura [2, 4].

Para atender dicho desafío, recientemente se propone la alternativa de la fisisorción sobre carbón activado (AX-21) que logra densidades volumétricas comparables a alternativas, como la compresión y la licuefacción criogénica, a presiones menores y con menor riesgo de fugas [4]. Sin embargo, esta nueva solución se enfrenta a la problemática de los *hot spots* en el núcleo del tanque que se producen por la pobre conducción de calor del lecho poroso y la natureleza exotérmica de la adsorción y que provocan una pérdida de la capacidad útil (20 - 25\%) [4, 5, 6].

Chile ha tomado la bandera de la carbono neutralidad para el 2050 y uno de sus pilares para lograrlo se concentra en el ($H_2$) [7, 8], con una demanda estimada de 331.200 toneladas para el año 2030 y concentrada principalmente en la Región de Antofagasta en la minería y en la producción de amoníaco verde. Lamentablemente la incertidumbre de la demanda ha ralentizado iniciativas en aquella zona (HyEx y proyecto INNA) [9, 10], por lo que un modelo capaz de optimizar tiempos de recarga, dimensionar tanques y evaluar sistemas de refrigeración antes de invertir en la construcción es fundamental.

A continuación, el presente repositorio estudia la extensión del modelo 1D realizado por Conradie et al. [2] a un modelo 2D transiente que incorpora la conducción axial. Este se resuelve en Python con el método de diferencias finitas en su versión Forward Time - Central Space (FTCS).

**Explicación del sistema físico modelado, con diagrama o esquema descriptivo:**
El modelo contempla un estanque cilíndrico de largo L, radio interior R_i y paredes de acero con espesor reducido, junto con un lecho poroso uniforme de carbón activado (AX-21) [2]. Este modelo opera 3 etapas distintas: (i) Carga y adsorción de $H_2$, (ii) Almacenamiento y (iii) Desorción de $H_2$.

A continuación esta el esquema del tanque con su fluxes respectivos:
\# Foto

**Justificación de un modelo 2D transiente:** un modelo que considere la conducción axial permite ubicar el *hot spot* al interior del tanque y los gradientes térmicos cerca de los extremos, con un costo menor que un CFD 3D. Se justifica el análisis al interior del tanque por el valor $Bi \approx 3.9 \gg Bi_w$ que significa que la resistencia interna domina por sobre la externa y un valor de $Fo \approx 0.76$ que justifica un estado no estacionario en la operación de recarga.

**Supuestos adoptados para la modelación:**
- **Simetría axial:** se considera que las propiedades no varían en la dirección angular $\theta$, debido a la geometría cilíndrica del estanque, empaquetamiento uniforme del lecho poroso y entrada de gas alineada con eje central, por lo que el sistema queda en función de las componentes r y z.
- **Presión espacialmente uniforme:** la presión en el sistema depende únicamente del tiempo P(t) acorde a la caracterización experimental realizada por Xiao et al. [6].
- **Equilibrio térmico local:** el hidrógeno gaseoso y el carbón activado se encuentran a una misma temperatura local, por el reducido tamaño de los pellets y la elevada área superficial [4].
- **Equilibrio de adsorción:** la cantidad de hidrógeno adsorbido se determina mediante una isoterma dependiente de la presión y la temperatura, esto es porque se cumple que $\tau_{LDF} \ll \tau_{cond}$ con $\tau_{LDF} \sim 10^{-1} s$, el tiempo característico de la cinética intrapellet y $\tau_{cond} \sim 10^3 s$, el tiempo característico de la conducción térmica para el modelo original \cite{1}. De esta manera se confirma que la dinámina del modelo esta dominada por la transferencia de calor y no por la cinética de adsorción.
- **Gas ideal:** se considera que el hidrógeno sigue un comportamiento de gas ideal por el rango de temperaturas (280 - 340 K) y las presiones moderadas ($<20$ MPa) que contempla el modelo [6].
- **Propiedades térmicas constantes:** para el rango de estudio del modelo (280 - 340 K), se consideran estas propiedades como constantes, pues las variaciones son del orden del 3\% [2].
- **Advección simplificada:** No se resuelve el campo de velocidades del hidrógeno. La contribución energética de la entrada de gas se representa mediante una fuente volumétrica equivalente, siguiendo el modelo original [2].
- **Submodelo térmico para las paredes del tanque:** considerando las dimensiones del modelo original, la pared de acero tiene un espesor reducido, lo que se traduce en un número de Biot bajo ($Bi_w \ll 0.1$), por lo que se puede asumir temperatura uniforme en todo el espesor metálico y que sólo presenta variación en el tiempo [2].

**Ecuación gobernante y balances relevantes:** 

$$
C \frac{\partial T}{\partial t} = k_{eff}\left[\frac{1}{r}\frac{\partial}{\partial r}\left(r\frac{\partial T}{\partial r}\right) + \frac{\partial^2 T}{\partial z^2}\right] + \rho_s (1-\epsilon_b)\Delta H\frac{\partial n_a}{\partial t} + \frac{\max(\dot{m},0)}{V}\hat{c}_{pg} (T_{H_{2}}-T) + \epsilon_b \frac{dP}{dt}
$$

$$
C = \rho_s(1-\epsilon_b)\hat{C}_{ps} +\rho_g \epsilon_b \hat{C}_{pg} + n_{a} \rho_s (1-\epsilon_b)M_{H_2}\hat{C}_{vg}
$$

$$
k_{eff} = (1-\epsilon_b)k_s + \epsilon_bk_g
$$

**Balances de masa para la fase adsorbida y continuidad [2]**

$$
\frac{dm_{\text{ads}}}{dt} = (1 - \epsilon_b)\rho_s V M_{H_2} \frac{d\overline{n}_a}{dt}
$$

$$
\overline{n}_a(t) = \frac{1}{V} \int_V n_a(r,z,t)\, dV = \frac{2}{R_i^2 L} \int_0^L \int_0^{R_i} n_a(r,z,t)\, r\, dr\, dz
$$

$$
\epsilon_b V \frac{d\overline{\rho}_g}{dt} = \dot{m} - (1 - \epsilon_b)\rho_s V M_{H_2} \frac{d\overline{n}_a}{dt}
$$

**Presión en base a la ley de los Gases Ideales [2]**

$$
P(t) = \frac{\overline{\rho}_g(t) R T_H(t)}{M_{H_2}}
$$

**Temperatura media armónica volumétrica [2]**

$$
T_H(t) = \left[ \frac{1}{V} \int_V \frac{dV}{T(r,z,t)} \right]^{-1} = \left[ \frac{2}{R_i^2 L} \int_0^L \int_0^{R_i} \frac{r}{T(r,z,t)}\, dr\, dz \right]^{-1}
$$

**Sub-modelo dinámico para la pared [2]**

$$
m_w \hat{c}_{pw} \frac{d\overline{T}_w}{dt} = \frac{k_w A_i \left(\overline{T}(R_i^+, t) - \overline{T}_w\right)}{e/2} - A_o \left(\frac{e/2}{k_w} + \frac{1}{h}\right)^{-1} \left(\overline{T}_w - T_\infty\right)
$$

Para calcular $n_a$ se probarán dos ecuaciones de equilibrio de adsorción:

**Dubinin-Astakhov Modificada [2, 3]**

$$
n_a(T,P) = n_{0}\cdot \exp\left[-\left[\frac{RT}{\alpha+\beta T}\right]^{m} \ln^{m}\left(\frac{P_{ref}}{P}\right)\right], \quad \Delta H = \alpha \left[\ln\left(\frac{n_0}{n_a}\right)\right]^{1/m}
$$

### Condiciones iniciales

Asumiendo que el sistema está en equilibrio térmico y mecánico inicialmente, se tiene que:

**Temperatura uniforme al interior del tanque [2]**

$$
T(r,z,t = 0) = T_0
$$

**Temperatura de la pared [2]**

$$
T(z,t = 0) = T_{w0} = T_0
$$

**Presión inicial conocida [2]**

$$
P(t=0) = P_0
$$

### Condiciones de borde

**Simetría axial en eje central [2]**

$$
\left. \frac{\partial T}{\partial r} \right|_{r=0, z, t} = 0
$$

**Continuidad del flujo de calor en la interfaz lecho-pared [2]**

$$
{- k_{eff} \left. \frac{\partial T}{\partial r} \right|_{r=R^-, z, t} = k_w \frac{T(R^+, z, t) - \overline{T}_w(t)}{e/2}}
$$

**Tapas del tanque no adiabáticas**

$$
\left. k_{eff}\frac{\partial T}{\partial z} \right|_{r, z = 0, t} = h (T(r,0,t)-T_{\infty})
$$

$$
\left. -k_{eff}\frac{\partial T}{\partial z} \right|_{r, z = L, t} = h (T(r,L,t)-T_{\infty})
$$

**Descripción del método numérico utilizado en profundidad:**






**Análisis de independencia de grilla que justifique la discretización utilizada:**
.

**Instrucciones para ejecutar el código (dependencias, librerías, orden de ejecución):** 

Ejecutar el código es simple y sólo se necesita copiar el repositorio localmente a la computadora. Para probar un test, primero se debe colocar el número del test que se quiere estudiar en la sección de "parámetros y constantes". Luego, se debe correr todas las celdas con el botón "Run All" en el caso de usar VS code o correr cada celda manualmente en el orden del notebook.

**Indicar gráficos o tablas que resuman los perfiles obtenidos y sus implicancias físicas:**
.  

**Referencias bibliográficas utilizadas en el código:**

[1] IRENA. (2023). Creating a global hydrogen market: Certification to enable trade. International Renewable Energy Agency, Abu Dhabi.

[2] Conradie, K., Blanco, E., \& Huerta, F. (2027). A realistic one-dimensional heat transfer model of hydrogen charge-discharge cycles in storage tanks with porous adsorbents. Journal of Energy Storage, 183, Artículo 125171. \url{https://doi.org/10.1016/j.est.2026.125171} 

[3] Ministerio de Energía. (2020). Estrategia Nacional de Hidrógeno Verde: Chile, fuente energética para un planeta cero emisiones. Gobierno de Chile.

[4] Haddad, Z., \& Chibani, A. (2026). Conjugate heat and mass transfer in activated-carbon hydrogen storage reactors with liquid. Energy Storage, 8(5), e70095, \url{https://doi.org/10.1002/est2.70504} 

[5] Sdanghi, G., Schaefer, S., Maranzana, G., Celzard, A., \& Fierro, V. (2019). Application of the modified Dubinin-Astakhov equation for a better understanding of high-pressure hydrogen adsorption on activated carbons. International Journal of Hydrogen Energy, 44(50), 27442–27452. \url{https://doi.org/10.1016/j.ijhydene.2019.09.240}

[6] Xiao, J., Zhou, Z., Cossement, D., Bénard, P., \& Chahine, R. (2013). Lumped parameter model for charge–discharge cycle of adsorptive hydrogen storage system. International Journal of Heat and Mass Transfer, 64, 245–253.  \url{http://dx.doi.org/10.1016/j.ijhydene.2012.06.074}

[7]  CORFO. (2026). La relevancia de impulsar la industria del hidrógeno verde y sus derivados en Chile. Corporación de Fomento de la Producción, Gobierno de Chile.

[8] Ministerio del Medio Ambiente. (2022). Ley 21455: Ley marco de cambio climático. Diario Oficial de la República de Chile, N.º 43.277, 13 de junio de 2022. \url{https://www.bcn.cl/leychile/navegar?idNorma=1177286}

[9] CPI. (2026). Hidrógeno verde en Chile 2026: Proyectos, cuántos hay, inversión y cuáles avanzan. \url{https://cpichile.org/hidrogeno-verde-en-chile-2026-proyectos-cuantos-hay-inversion-y-cuales-avanzan/} 

[10] Diario Financiero. (2022). Engie obtiene aprobación ambiental para piloto industrial de hidrógeno verde en Antofagasta. Diario Financiero. \url{https://www.df.cl engie-obtiene-aprobacion-ambiental-para-piloto-industrial-de-hidrogeno}

Declaración de uso de la IA:
