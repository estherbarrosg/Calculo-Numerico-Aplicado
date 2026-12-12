# Extras

Códigos feitos por iniciativa própria, **além do que o Plano de Ensino exige** (extracurriculares). Não fazem parte de nenhuma atividade prática nem de nenhum PPC.

A pasta tem duas partes, as duas organizadas segundo o Manual de Boas Práticas (código comentado, saídas em `outputs/` e validação documentada):

- [`Fortran/`](Fortran): 10 programas em Fortran 90, da otimização às equações diferenciais parciais, um por pasta, cada um com README interno. A lista completa está em [`Fortran/README.md`](Fortran/README.md).
- [`Python/`](Python): programas de estudo em Python (a seleção de uma bomba centrífuga, o Bairstow genérico com fractal, a otimização 1D genérica e a placa retangular por Gauss-Seidel), documentados em [`Python/README.md`](Python/README.md).

## Programas em Fortran

| Pasta | Métodos |
|---|---|
| [`01_Razao_Aurea_Isolamento`](Fortran/01_Razao_Aurea_Isolamento) | Razão áurea (mesmo problema da Atividade 07) |
| [`02_Gradiente_Conjugado_Molas`](Fortran/02_Gradiente_Conjugado_Molas) | Aclive máximo e gradiente conjugado |
| [`03_Simplex_Producao`](Fortran/03_Simplex_Producao) | Programação linear pelo SIMPLEX |
| [`04_Regressao_Minimos_Quadrados`](Fortran/04_Regressao_Minimos_Quadrados) | Regressão linear e exponencial linearizada |
| [`05_Interpolacao_Newton_Spline`](Fortran/05_Interpolacao_Newton_Spline) | Polinômio de Newton e spline cúbica natural |
| [`06_Integracao_Trapezio_Simpson`](Fortran/06_Integracao_Trapezio_Simpson) | Regras do trapézio e de Simpson 1/3 |
| [`07_Euler_RK4_Resfriamento`](Fortran/07_Euler_RK4_Resfriamento) | Euler e Runge-Kutta de 4ª ordem |
| [`08_RK4_Sistema_Massa_Mola`](Fortran/08_RK4_Sistema_Massa_Mola) | RK4 para sistemas de EDOs |
| [`09_Liebmann_Placa_Laplace`](Fortran/09_Liebmann_Placa_Laplace) | Liebmann (Laplace 2D), contornos de Dirichlet e Neumann |
| [`10_Resfriamento_Transformador`](Fortran/10_Resfriamento_Transformador) | Regressão + RK4 + trapézio e Simpson num só problema |

## Programas em Python

| Programa | O que resolve | Métodos |
|---|---|---|
| [`bomba_centrifuga/`](Python/bomba_centrifuga) | Seleção e operação de uma bomba centrífuga (seis questões em sequência) | Eliminação gaussiana com pivoteamento parcial, razão áurea, falsa posição, Bairstow, Newton-Raphson, secante e interpolação quadrática |
| [`bairstow_generico.py`](Python/bairstow_generico.py) | Fatores quadráticos de $`x^5 - 1`$ e mapa de convergência no plano $`(r_0, s_0)`$ | Bairstow e fractal de Bairstow. A versão do PPC2 está em [`PPC_02_Bairstow_Fractal`](../PPC_02_Bairstow_Fractal) |
| [`razao_aurea_interpolacao_quadratica.py`](Python/razao_aurea_interpolacao_quadratica.py) | Mínimo de funções de teste com mínimo conhecido | Razão áurea e interpolação quadrática. A aplicação organizada está em [`Atividades_Praticas/07_Otimizacao_Isolamento_Termico`](../Atividades_Praticas/07_Otimizacao_Isolamento_Termico) |
| [`placa_retangular_gauss_seidel.py`](Python/placa_retangular_gauss_seidel.py) | Placa retangular 2 m x 1 m com quatro temperaturas de borda | Gauss-Seidel na malha, validado pela série de Fourier. A versão organizada, com a placa quadrada, é o PPC surpresa: [`PPC_Surpresa_Gauss_Seidel_Placa`](../PPC_Surpresa_Gauss_Seidel_Placa) |
