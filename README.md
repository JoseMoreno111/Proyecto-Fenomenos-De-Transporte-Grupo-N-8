**Proyecto de Fenómenos de Transporte (IIQ2003) acerca de Almacenamiento de Hidrógeno en adsorbentes porosos**
*Pedro de la Barra, José Ignacio Moreno y Lucas Olate - Grupo 8*

**1. Descripción general breve del proyecto y su relevancia sustentable:**
El hidrógeno verde ($H_2$) se perfila como una de las opciones más prometedoras para descarbonizar sectores *hard to abate* como la siderurgía, el transporte pesado y la aviación [1]. Principalmente, por su alta densidad energética gravimétrica (120 MJ/kg) [2, 3]. No obstante, su baja densidad gravimétrica a condiciones ambientales dificulta su almacenamiento de forma eficiente y segura [2, 4].

Para atender dicho desafío, recientemente se propone la alternativa de la fisisorción sobre carbón activado (AX-21) que logra densidades volumétricas comparables a alternativas, como la compresión y la licuefacción criogénica, a presiones menores y con menor riesgo de fugas [4]. Sin embargo, esta nueva solución se enfrenta a la problemática de los *hot spots* en el núcleo del tanque que se producen por la pobre conducción de calor del lecho poroso y la natureleza exotérmica de la adsorción y que provocan una pérdida de la capacidad útil (20 - 25\%) [4, 5, 6].

Chile ha tomado la bandera de la carbono neutralidad para el 2050 y uno de sus pilares para lograrlo se concentra en el ($H_2$) [7, 8], con una demanda estimada de 331.200 toneladas para el año 2030 y concentrada principalmente en la Región de Antofagasta en la minería y en la producción de amoníaco verde. Lamentablemente la incertidumbre de la demanda ha ralentizado iniciativas en aquella zona (HyEx y proyecto INNA) [9, 10], por lo que un modelo capaz de optimizar tiempos de recarga, dimensionar tanques y evaluar sistemas de refrigeración antes de invertir en la construcción es fundamental.

A continuación, el presente repositorio estudia la extensión del modelo 1D realizado por Conradie et al. [2] a un modelo 2D transiente que incorpora la conducción axial. Este se resuelve en Python con el método de diferencias finitas en su versión Forward Time - Central Space (FTCS).

**2. Modelo trabajado**

**2.1. Explicación del sistema físico modelado, con diagrama o esquema descriptivo:**
El modelo contempla un estanque cilíndrico de largo L, radio interior R_i y paredes de acero con espesor reducido, junto con un lecho poroso uniforme de carbón activado (AX-21) [2]. Este modelo opera 3 etapas distintas: (i) Carga y adsorción de $H_2$, (ii) Almacenamiento y (iii) Desorción de $H_2$.

A continuación esta el esquema del tanque con su fluxes respectivos:
\# Foto

**2.2. Justificación de un modelo 2D transiente:** un modelo que considere la conducción axial permite ubicar el *hot spot* al interior del tanque y los gradientes térmicos cerca de los extremos, con un costo menor que un CFD 3D. Se justifica el análisis al interior del tanque por el valor $Bi \approx 3.9 \gg Bi_w$ que significa que la resistencia interna domina por sobre la externa y un valor de $Fo \approx 0.76$ que justifica un estado no estacionario en la operación de recarga.

**2.3. Supuestos adoptados para la modelación:**
- **Simetría axial:** se considera que las propiedades no varían en la dirección angular $\theta$, debido a la geometría cilíndrica del estanque, empaquetamiento uniforme del lecho poroso y entrada de gas alineada con eje central, por lo que el sistema queda en función de las componentes r y z.
- **Presión espacialmente uniforme:** la presión en el sistema depende únicamente del tiempo P(t) acorde a la caracterización experimental realizada por Xiao et al. [6].
- **Equilibrio térmico local:** el hidrógeno gaseoso y el carbón activado se encuentran a una misma temperatura local, por el reducido tamaño de los pellets y la elevada área superficial [4].
- **Equilibrio de adsorción:** la cantidad de hidrógeno adsorbido se determina mediante una isoterma dependiente de la presión y la temperatura, esto es porque se cumple que $\tau_{LDF} \ll \tau_{cond}$ con $\tau_{LDF} \sim 10^{-1} s$, el tiempo característico de la cinética intrapellet y $\tau_{cond} \sim 10^3 s$, el tiempo característico de la conducción térmica para el modelo original \cite{1}. De esta manera se confirma que la dinámina del modelo esta dominada por la transferencia de calor y no por la cinética de adsorción.
- **Gas ideal:** se considera que el hidrógeno sigue un comportamiento de gas ideal por el rango de temperaturas (280 - 340 K) y las presiones moderadas ($<20$ MPa) que contempla el modelo [6].
- **Propiedades térmicas constantes:** para el rango de estudio del modelo (280 - 340 K), se consideran estas propiedades como constantes, pues las variaciones son del orden del 3\% [2].
- **Advección simplificada:** No se resuelve el campo de velocidades del hidrógeno. La contribución energética de la entrada de gas se representa mediante una fuente volumétrica equivalente, siguiendo el modelo original [2].
- **Submodelo térmico para las paredes del tanque:** considerando las dimensiones del modelo original, la pared de acero tiene un espesor reducido, lo que se traduce en un número de Biot bajo ($Bi_w \ll 0.1$), por lo que se puede asumir temperatura uniforme en todo el espesor metálico y que sólo presenta variación en el tiempo [2].

**2.4. Ecuación gobernante y balances relevantes:** 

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

**Condiciones iniciales**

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

**Condiciones de borde**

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

**3. Descripción del método numérico utilizado en profundidad:**
Para resolver el sistema se empleo diferencias finitas explícitas FTCS (Forward Time - Central Space), se prefirió utilizar este método por su practicidad y por entregar de forma explícita $T_{i,j}^{n+1}$ para la conducción axial y radial.

Cabe destacar que perfectamente se puede utilizar un método más sofisticado como BDF o variantes de euler implícito para mejorar el ratio convergencia/costo computacional y evitar la limitación de paso de FTCS.

**3.1. Malla utilizada**
Se utilizó una malla con $N = 625$, con $N_r = 25$ y $N_z = 25$. Los pasos utilizados fueron de la forma $\Delta r = R_i/N_r - 1$ y $\Delta z = L/N_z - 1$.

**3.2. Discretización de la ecuación gobernante**
La ecuación gobernante de Conradie et al. [2] fue modificada, agregando la conducción axial y su discretización es la siguiente:

$$
\begin{aligned}
C_{i,j}^{n}
\frac{T_{i,j}^{n+1}-T_{i,j}^{n}}{\Delta t}
={}&
k_{\mathrm{eff}}
\left[
\frac{T_{i+1,j}^{n}-2T_{i,j}^{n}+T_{i-1,j}^{n}}
{\Delta r^2}
\right.\\
&\left.
+\frac{T_{i+1,j}^{n}-T_{i-1,j}^{n}}
{2r_i\Delta r}
+\frac{T_{i,j+1}^{n}-2T_{i,j}^{n}+T_{i,j-1}^{n}}
{\Delta z^2}
\right]\\
&+\rho_s(1-\epsilon_b)\Delta H_{i,j}^{n}
\frac{n_{a,i,j}^{n+1}-n_{a,i,j}^{n}}{\Delta t}\\
&+\frac{\max(\dot{m}^{n},0)}{V}
\hat{C}_{pg}(T_{H_2}-T_{i,j}^{n})\\
&+\epsilon_b
\frac{P^{n+1}-P^{n}}{\Delta t}.
\end{aligned}
$$

Para obtener la ecuación explicíta para $T_{i,j}^{n+1}$ se desarrolla la regla de la cadena considerando que $n_a$ depende de la T y P. Entonces, $\frac{\partial n_a}{\partial t} = \frac{\partial n_a}{\partial T}\frac{\partial T}{\partial t}+ \frac{\partial n_a}{\partial P}\frac{dP}{dt}$

```math
\begin{aligned}
T_{i,j}^{n+1}
={}&T_{i,j}^{n}
+\frac{\Delta t}{C_{i,j}^{*,n}}
\lbrace
k_{\mathrm{eff}}
\Bigg[
\frac{T_{i+1,j}^{n}-2T_{i,j}^{n}+T_{i-1,j}^{n}}
{\Delta r^2}\\
&+\frac{T_{i+1,j}^{n}-T_{i-1,j}^{n}}
{2r_i\Delta r}
+\frac{T_{i,j+1}^{n}-2T_{i,j}^{n}+T_{i,j-1}^{n}}
{\Delta z^2}
\Bigg]\\
&+\rho_s(1-\epsilon_b)\Delta H_{i,j}^{n}
\left.
\frac{\partial n_a}{\partial P}
\right|_{T_{i,j}^{n},P^n}
\frac{P^{n+1}-P^n}{\Delta t}\\
&+\frac{\max(\dot{m}^{n},0)}{V}
\hat{C}_{pg}
(T_{H_2}-T_{i,j}^{n})\\
&+\epsilon_b
\frac{P^{n+1}-P^n}{\Delta t}
\rbrace.
\end{aligned}
```

Su forma ya despejada como corresponde es de la forma:

$$
\begin{aligned}
T_{i,j}^{n+1}={}&
\frac{k_{\mathrm{eff}}\Delta t}{C_{i,j}^{*,n}}
\left(\frac{1}{\Delta r^2}
+\frac{1}{2r_i\Delta r}\right)T_{i+1,j}^{n}\\
&+\frac{k_{\mathrm{eff}}\Delta t}{C_{i,j}^{*,n}}
\left(\frac{1}{\Delta r^2}
-\frac{1}{2r_i\Delta r}\right)T_{i-1,j}^{n}\\
&+\frac{k_{\mathrm{eff}}\Delta t}
{C_{i,j}^{*,n}\Delta z^2}T_{i,j+1}^{n}\\
&+\frac{k_{\mathrm{eff}}\Delta t}
{C_{i,j}^{*,n}\Delta z^2}T_{i,j-1}^{n}\\
&+\left[
1-\frac{2k_{\mathrm{eff}}\Delta t}{C_{i,j}^{*,n}}
\left(\frac{1}{\Delta r^2}
+\frac{1}{\Delta z^2}\right)
-\frac{\Delta t\,\max(\dot m^n,0)\hat C_{pg}}
{C_{i,j}^{*,n}V}
\right]T_{i,j}^{n}\\
&+\frac{\Delta t}{C_{i,j}^{*,n}}
\left[
\frac{\max(\dot m^n,0)}{V}
\hat C_{pg}T_{H_2}
+\left(
\rho_s(1-\epsilon_b)\Delta H_{i,j}^{n}
\left.\frac{\partial n_a}{\partial P}
\right|_{i,j}^{n}
+\epsilon_b
\right)
\frac{P^{n+1}-P^n}{\Delta t}
\right].
\end{aligned}
$$

Con $C_{i,j}^{*,n}$ de la forma:

$$
C^{*,n}_{i,j}=C^{n}_{i,j}-\rho_s(1-\epsilon_b)\,\Delta H^{n}_{i,j}
\left.\frac{\partial n_a}{\partial T}\right|_{T^n_{i,j},P^n}.
$$

Y las siguientes propiedades:

$$
\begin{aligned}
C_{i,j}^{n}
={}&\rho_s(1-\epsilon_b)\hat{C}_{ps}
+\rho_{g,i,j}^{n}\epsilon_b\hat{C}_{pg}\\
&+n_{a,i,j}^{n}\rho_s(1-\epsilon_b)
M_{H_2}\hat{C}_{vg}.
\end{aligned}
$$

$$
k_{\mathrm{eff}}
=(1-\epsilon_b)k_s+\epsilon_b k_g.
$$

$$
\rho_{g,i,j}^{n}
=\frac{P^n M_{H_2}}{RT_{i,j}^{n}}.
$$

Debido a la naturaleza de la ecuación gobernante, se tiene que la presión esta acoplada, generando un loop de dependencia. Para resolverlo, se utiliza el balance global de masa del sistema y se reescribe la ecuación gobernante de forma conveniente $\partial T/ \partial t = a + b dP/dt$.

Donde a y b son:

$$
    a = \frac{1}{C^*}\left[k_{eff} \left(\frac{1}{r} \frac{\partial}{\partial r} \left(r\frac{\partial T}{\partial r}\right) +\frac{\partial^2 T}{\partial z^2}          \right) +\frac{\max(\dot{m},0)}{V} \hat{c}_{pg} (T_{H_2}-T)        \right]
$$

$$
    b = \frac{1}{C^*} \left[\rho_s(1-\epsilon_b) \Delta H \frac{\partial n_a}{\partial P} +\epsilon_b     \right]
$$

Luego, se sustituye aquella $\partial T / \partial t$ en la siguiente expresión del balance global de masa:

$$
\frac{\epsilon_b M_{H_2}}{R} \left(\frac{1}{T_H}\frac{dP}{dt}-       P\left\langle\frac{1}{T^2}\frac{dT}{dt} \right\rangle           \right)
+(1-\epsilon_b)\rho_s M_{H_2} \left[\left\langle\frac{\partial n_a}{\partial T}\frac{\partial T}{\partial t}\right\rangle_V
+\left\langle\frac{\partial n_a}{\partial P}\right\rangle_V\frac{dP}{dt} \right]=\frac{\dot m}{V},
$$

Y se despeja $dP/dt$, para después llegar a un ajuste de la presión por paso de la forma:

$$
    P^{n+1} = P^{n} + \Delta t \left(\frac{\partial P}{\partial t} \right)^n
$$

**3.3. Condiciones de borde e iniciales discretizadas**

**Simetría axial en eje central**

```math
\frac{-3T_{0,j}^{n}+4T_{1,j}^{n}-T_{2,j}^{n}}{2\Delta r}=0
```

```math
T_{0,j}^{n}=\frac{4T_{1,j}^{n}-T_{2,j}^{n}}{3}
```

**Continuidad del flujo de calor en la interfaz lecho-pared**

```math
-k_{\mathrm{eff}}
\frac{3T_{N,j}^{n}-4T_{N-1,j}^{n}+T_{N-2,j}^{n}}{2\Delta r}
=
\frac{2k_w}{e}(T_{N,j}^{n}-T_w^n)
```

```math
T_{N,j}^{n}=
\frac{
4T_{N-1,j}^{n}-T_{N-2,j}^{n}
+\frac{4k_w\Delta r}{e\,k_{\mathrm{eff}}}T_w^n
}{
3+\frac{4k_w\Delta r}{e\,k_{\mathrm{eff}}}
}
```

**Tapa inferior**

```math
k_{\mathrm{eff}}
\frac{-3T_{i,0}^{n}+4T_{i,1}^{n}-T_{i,2}^{n}}{2\Delta z}
=
h(T_{i,0}^{n}-T_\infty)
```

```math
T_{i,0}^{n}=
\frac{
4T_{i,1}^{n}-T_{i,2}^{n}
+\frac{2h\Delta z}{k_{\mathrm{eff}}}T_\infty
}{
3+\frac{2h\Delta z}{k_{\mathrm{eff}}}
}
```

**Tapa superior**

```math
-k_{\mathrm{eff}}
\frac{3T_{i,M}^{n}-4T_{i,M-1}^{n}+T_{i,M-2}^{n}}{2\Delta z}
=
h(T_{i,M}^{n}-T_\infty)
```

```math
T_{i,M}^{n}=
\frac{
4T_{i,M-1}^{n}-T_{i,M-2}^{n}
+\frac{2h\Delta z}{k_{\mathrm{eff}}}T_\infty
}{
3+\frac{2h\Delta z}{k_{\mathrm{eff}}}
}
```

**3.4. Estabilidad**
Como FTCS es un método explícito, la selección de $\Delta t$ esta condicionada al criterio de estabilidad del número de Fourier que para este caso es $Fo_r + Fo_z \leq 0.5$, entonces:

```math
Fo_r=\frac{\alpha_{\mathrm{eff}}\Delta t}{\Delta r^2},
\qquad
Fo_z=\frac{\alpha_{\mathrm{eff}}\Delta t}{\Delta z^2},
```

```math
\alpha_{\mathrm{eff}}
=\frac{k_{\mathrm{eff}}}{C^*}.
```

Por lo tanto, el paso temporal debe satisfacer:

```math
\Delta t\leq
\frac{1}{
2\alpha_{\mathrm{eff}}
\left(
\frac{1}{\Delta r^2}
+\frac{1}{\Delta z^2}
\right)
+\frac{\max(\dot{m},0)\hat{c}_{pg}}{C^{*}V}
}
```

**3.5. Análisis de independencia de grilla que justifique la discretización utilizada:**

Para determinar si la grilla utilizada es suficientemente fina, se simuló el Test 20 con tres resoluciones distintas: 13 × 13, 25 × 25 y 49 × 49 nodos. En los tres casos se utilizó un paso temporal de 0,0125 s para estudiar únicamente el efecto de la discretización espacial.

| Variable | 13 × 13 | 25 × 25 | 49 × 49 |
| :--- | :---: | :---: | :---: |
| Número de nodos | 169 | 625 | 2401 |
| Temperatura máxima [K] | 320,065 | 320,098 | 320,110 |
| Temperatura mínima [K] | 272,741 | 272,716 | 272,706 |
| Presión máxima registrada [MPa] | 9,09107 | 9,09656 | 9,09837 |

Para comparar las grillas se calculó la diferencia máxima de temperatura en los nodos coincidentes y el error relativo máximo de presión. Se fijó como criterio de convergencia que estas diferencias fueran inferiores a 0,5 K y 1 %, respectivamente.

| Indicador | 13 × 13 vs. 25 × 25 | 25 × 25 vs. 49 × 49 |
| :--- | :---: | :---: |
| Diferencia máxima de temperatura [K] | 1,0450 | 0,4500 |
| RMSE de temperatura [K] | 0,1648 | 0,0408 |
| Error relativo de presión [%] | 0,0603 | 0,0199 |
| Cumple criterio de convergencia | No | Sí |

Como se puede observar, al pasar de 625 a 2401 nodos las diferencias en temperatura y presión son pequeñas y se encuentran dentro de las tolerancias establecidas. Por esta razón, se optó por utilizar la grilla de 25 × 25 nodos, pues aumentar la resolución supone un mayor costo computacional sin mejorar significativamente los resultados del modelo para el caso estudiado.

**4. Instrucciones para ejecutar el código (dependencias, librerías, orden de ejecución):** 

Para ejecutar el código, se requiere:
- Jupyter o VS Code 
- Python 3.13.9
- Instalar las librerías: numpy, matplotlib, pandas. En caso de ser necesario.
- Copiar localmente el repositorio a tu computadora

Para probar un test, primero se debe colocar el número del test que se quiere estudiar en la sección de "**Parámetros y constantes**". Luego, se debe correr todas las celdas con el botón "Run All" en el caso de usar VS code o correr cada celda manualmente en el orden del notebook. El notebook esta estructurado con las notaciones necesarios para entender a que corresponde cada parte.

**5. Gráficos o tablas que resuman los perfiles obtenidos y sus implicancias físicas:**
Todas las figuras obtenidas se pueden encontrar en la carpeta figs del repositorio y están clasificadas según el Test ejecutado.

En cada carpeta, se podrán encontrar 6 tipos de figuras que se detallan a continuación:

Usando de ejemplo al Test 13:

- **evol_axial**: gráfico que muestra la evolución de la temperatura a distintos z con r fijado en 0.

![1](<figs/Test 13/evol_axial.png>) 

- **evol_radial**:gráfico que muestra la evolución de la temperatura a distintos r con z fijado en L/2.

![2](<figs/Test 13/evol_radial.png>) 

- **mapeo_en_x**: mapa de temperatura de todo el tanque en un instante de tiempo x, además incluye adjunto el gráfico de la presión con una recta que indica la presión en ese mismo instante de tiempo x.

![3](<figs/Test 13/mapeo_en_500.png>) 

- **perfil axial_r0**: gráfico que muestra el desglose de temperatura completo para z en r fijado en 0, considere que cada curva corresponde a un instante de tiempo de la simulación.

![4](<figs/Test 13/perfil_axial_r0.png>) 

- **perfil_radial_z2**: gráfico que muestra el desglose de temperatura completo para r en z fijado en L/2, considere que cada curva corresponde a un instante de tiempo de la simulación.

![5](<figs/Test 13/perfil_radial_z2.png>) 

- **perfil_presion**: gráfico que muestra la evolución de la presión en todo el tiempo de operación de la simulación.

![6](<figs/Test 13/perfil_presion.png>) 


**Resultados generales**
Se identifica el comportamiento general del sistema en su operación completa (carga --> almacenamiento --> descarga).
- Carga: presión sube y lecho se calienta por el carácter exotérmico de la adsorción y el ingreso del $H_2$ a menor temperatura. Se observa en el gráfico de mapeo como el centro es la zona donde se registra la mayor temperatura (*hot spot*).
- Almacenamiento: la presión tiende a bajar levemente, así como la temperatura, por lo que se favorece la adsorción.
- Descarga: presión cae y el lecho se enfría por desorción endotérmica. Se identifica al centro como la zona más fría generando un *cold spot*. 

Además, con los gráficos anteriores se puede identificar como una carga rápida (Test 17 y 18) genera mayores aumentos de temperatura en el centro que una carga lenta (Test 13 y 20). Lo anterior muestra que el calor de adsorción se libera más rápido de lo que tarda en disiparse.

**6. Referencias bibliográficas utilizadas en el código:**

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

**7. Declaración de uso de la IA:**
Para la realización de este proyecto se utilizó Claude Sonnet 5.5., Gemini y ChatGPT para la revisión de diferentes apartados como: la redacción del presente informe, la corrección del código, la estructuración del guión del video y la búsqueda de referencias.
Para más información, la tabla correspondiente, con prompts y reflexiones, se encuentra en el informe del proyecto.
