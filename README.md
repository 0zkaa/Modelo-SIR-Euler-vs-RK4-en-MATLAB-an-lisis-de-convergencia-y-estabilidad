# Modelo SIR: Euler explícito vs Runge–Kutta 4

Trabajo de Cálculo Numérico (Grado en Matemáticas). Se resuelve el
modelo epidemiológico SIR con Euler explícito y RK4 clásico, y se
compara la precisión y el orden de convergencia de ambos métodos.

## Qué hace
- Implementa Euler explícito y RK4 para sistemas de EDOs en MATLAB.
- Obtiene una solución de referencia reduciendo el SIR a una EDO
  escalar para R(t) y resolviéndola con `ode45` (tolerancias 1e-11).
- Calcula el error máximo absoluto para S, I y R con N = 100, 200, 400, 800.
- Estima el orden observado de cada método.
- Analiza la estabilidad absoluta y la linealización del modelo.

## Resultados
| Método | Orden teórico | Orden observado |
|--------|---------------|-----------------|
| Euler  | 1             | ≈ 1.00          |
| RK4    | 4             | ≈ 3.9–3.97      |

Con h = 0.25 días, el error máximo de Euler es del orden de 10 personas
y el de RK4 del orden de 10⁻⁶.

![Comparación](figuras/comparacion_SIR.png)

## Cómo ejecutarlo
1. Abre MATLAB en la carpeta del repo.
2. Ejecuta `main_SIR.m`.

## Contenido
- `src/`: métodos numéricos y estimación del orden.
- `docs/Seminario_CN.pdf`: presentación con la teoría y los resultados.

## Autoría
Trabajo en grupo. Mi parte: (describe aquí qué hiciste tú).
