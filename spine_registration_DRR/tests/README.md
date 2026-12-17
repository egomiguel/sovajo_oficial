# Registro biplanar experimental (no clínico)

Las pruebas están desactivadas por defecto. Para compilarlas, activá
`SOVAJO_BUILD_TESTS` en la configuración de CMake y generá el destino
`BiplanarDicomTest`. En Windows usá una configuración compatible con ITK
(por ejemplo, Release para una instalación exclusivamente Release).
El proyecto no modifica el runtime de MSVC.

En PowerShell, desde el directorio del ejecutable, con las DLL disponibles:

```powershell
.\BiplanarDicomTest.exe --method classic
.\BiplanarDicomTest.exe --method hybrid
.\BiplanarDicomTest.exe --method compare
```

Sin argumentos se ejecuta la regresión histórica. La prueba original no lee archivos
DICOM ni requiere rutas: usa etiquetas 0018|1110 y 0018|1164 en memoria y dos
detectores sintéticos de 32 × 24. El modo compare no selecciona un ganador.
Guarda classic_AP, classic_lateral, hybrid_AP y hybrid_lateral en el directorio
actual (.mha flotante en coordenadas de píxel, .ppm rojo = RX, cian = DRR).
Repetir el mismo método reemplaza sus archivos. CTest aísla los directorios por modo.

```cpp
using Reg = SPINE::REGISTRATION_DRR::BiplanarRegistration;
using Method = Reg::RefinementMethod;
Reg::Options options;
options.apMask = Reg::CreateRegistrationMask(apSegmentation);
options.lateralMask = Reg::CreateRegistrationMask(latSegmentation);
options.hybrid.requireMasks = true;
options.hybrid.seconds = 0; // solo para pruebas con presupuesto por evaluaciones
const Reg registration(options);
const auto seed = registration.ComputeInitialPose(ap, lateral, a, b, points, left, right);
const auto classic = registration.RegisterBiplanar(ct, ap, lateral, a, b, seed.ctToBone, Method::Classic);
const auto hybrid = registration.RegisterBiplanar(ct, ap, lateral, a, b, seed.ctToBone, Method::Hybrid);
// Alternativa independiente: recibe segmentaciones originales, no options.apMask.
const auto example = Reg::RunExample(ct, ap, lateral, a, b, points, left, right,
                                     apSegmentation, latSegmentation, Method::Hybrid);
```

**Cambio de API:** ambas variantes de RegisterBiplanar reciben CT → Bone.
Si una pose externa está en AP, componer primero apToBone ∘ ctToAP.
El tipo C++ no distingue los marcos: las llamadas antiguas pueden compilar sin avisar.

## Protocolo

- Classic conserva las rejillas 8/4/2 y su NCC original. La tabla usa otra evaluación
  común a paso 1 para inicio y final. Se cuentan ambas y el renderizado, no la carga
  ni la triangulación. Una evaluación son dos proyecciones, incluso submuestreadas.
- Hybrid usa seis incrementos en los ejes del marco óseo, traslación en mm y giros
  X,Y,Z en radianes alrededor del centro físico transformado del CT. Límites por eje.
  CMA-ES de covarianza completa, población 9, cuatro padres, pasos 4/2, reinicios
  desde el incumbente con dispersión mayor. Implementación local basada en
  [Hansen](https://arxiv.org/abs/1604.00772), diagonalización VNL de ITK 4.13.
  La etapa local usa itk::LBFGSBOptimizer (memoria 5, límites por eje) e
  itk::PowellOptimizer mediante itk::SingleValuedCostFunction. Powell no admite
  límites nativos: se penalizan propuestas fuera del dominio sin proyectarlas.
- Para cada vista se usa la intersección fija de centros y cuatro vecinos válidos
  a distancia s; cero excluye. No se interpola ni filtra la RX, se proyectan rayos
  directamente (interpolación lineal solo en CT). Sin antialiasing puede haber aliasing.
  Cobertura = centros válidos / píxeles del detector a resolución completa.
  NCC = suma de productos centrados / raíz del producto de sumas cuadráticas centradas.
  GC = (NCC(Dx RX,Dx DRR)+NCC(Dy RX,Dy DRR))/2 con diferencias centrales;
  el factor 1/(2s) se cancela. Se maximiza el promedio firmado de ambas vistas.
  Se presupone polaridad positiva de atenuación, sin inversión automática.
  Menos de 16 muestras o suma cuadrática centrada <= 1e-12 invalida el canal
  (-2, NA); no se reemplaza una vista por la otra.
- Se reevalúan semilla y finalistas en la rejilla completa. El nivel fino usa paso 1
  o 2. Se minimiza el negativo de la similitud: derivadas de pose por diferencias
  centrales de paso 0.002 en unidades escaladas, contrastadas en dos direcciones
  a pasos 0.001 y 0.004 (tolerancia numérica 1e-4 + 10% relativo).
  Automatic cambia a Powell si falla el control o L-BFGS-B no converge y queda presupuesto.
  LBFGSB forzado informa fallo sin ejecutar Powell. LBFGS sigue disponible como alias.
  El reloj es cooperativo entre evaluaciones; las proyecciones en curso y la salida
  obligatoria pueden exceder el plazo. La reproducibilidad requiere reloj desactivado
  y la misma implementación de la biblioteca estándar.
- levelOffsetMm permite sondear ± un desplazamiento CT conocido, no identifica vértebras.
  Se avisa si un candidato a más de una unidad escalada queda dentro de
  alternativeScoreGap del mejor. Es una heurística exploratoria, no descarta otros máximos.
  La discrepancia se mide en el centro del CT y con el ángulo de la rotación relativa.
  Nunca se utiliza como TRE ni como criterio de aceptación.

## Pruebas sintéticas

--self-test escribe synthetic-results.txt. Variantes: 0 Classic (un barrido por nivel),
1 CMA+Powell GC, 2 CMA+L-BFGS-B GC, 3 CMA+Powell NCC sobre el mismo soporte.
Hybrid tiene 120 evaluaciones. Estados: 0 candidato, 1 presupuesto, 2 señal insuficiente,
3 fallo local. Los presupuestos no son equivalentes. Se usa una transformación
conocida y una diana distinta de los puntos de arranque; la simulación comparte
proyector con el registro y no constituye validación independiente del modelo.
Ruido determinista, línea intensa, distancia fuente-detector alterada y bloques
repetidos con desplazamiento conocido son aproximaciones, no instrumental ni vértebras
reales. No hay fantomas físicos, pacientes, distribución de errores representativa
ni umbrales de aceptación validados. Todos los resultados son **no verificados**.
