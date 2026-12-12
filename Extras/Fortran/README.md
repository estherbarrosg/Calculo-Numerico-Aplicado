# Extras em Fortran

Programas em **Fortran 90** feitos por iniciativa própria, além do que o Plano de Ensino exige: não são PPCs nem atividades práticas da disciplina. Cobrem os temas do plano da otimização às equações diferenciais parciais, e vários deles resolvem em Fortran problemas que o repositório já resolve em Python, o que serve de validação cruzada entre as duas linguagens.

Diferente dos códigos originais da pasta [`Extras`](../), estes programas seguem o Manual de Boas Práticas: cada pasta tem o código comentado, um `README.md` interno (problema, matemática, algoritmo, dicionário de variáveis, I/O, execução, resultados e validação), a pasta `outputs/` com os resultados e as figuras e, quando há dados de entrada, a pasta `inputs/`.

## Programas

| Pasta | Tema do Plano de Ensino | Problema físico | Métodos | Resultado principal |
|---|---|---|---|---|
| [`01_Razao_Aurea_Isolamento`](01_Razao_Aurea_Isolamento) | 4.3 Otimização 1D | Espessura de isolante de custo mínimo (mesmo problema da Atividade 07) | Razão áurea | $`e^* = 72{,}06`$ mm e R\$ 21 827,17, idênticos ao Python |
| [`02_Gradiente_Conjugado_Molas`](02_Gradiente_Conjugado_Molas) | 4.8 a 4.12 Otimização multidimensional | Equilíbrio de três molas como mínimo da energia potencial | Aclive máximo e gradiente conjugado (Fletcher-Reeves) | 3 iterações no conjugado contra 229 no aclive |
| [`03_Simplex_Producao`](03_Simplex_Producao) | 4.14 a 4.17 Programação linear | Plano de produção de lucro máximo de uma refinaria | SIMPLEX (tableau) | $`x_1 = 4{,}889`$ t, $`x_2 = 3{,}889`$ t e $`Z = 1413{,}89`$ em 3 iterações |
| [`04_Regressao_Minimos_Quadrados`](04_Regressao_Minimos_Quadrados) | 5.2 a 5.5 Regressão | Ensaio térmico de um transformador e resfriamento de um motor | Mínimos quadrados (reta e exponencial linearizada) | $`hA = 29{,}9268`$ W/K ($`r^2 = 0{,}999275`$); $`k = 0{,}059855`$ 1/min |
| [`05_Interpolacao_Newton_Spline`](05_Interpolacao_Newton_Spline) | 5.6 a 5.9 Interpolação | Estimar $`\ln 2`$ por uma tabela; curva suave por quatro pontos | Newton (diferenças divididas) e spline cúbica natural com Thomas | $`p_3(2) = 0{,}62877`$ (erro de 9,3 %); $`s(5) = 1{,}10289`$ |
| [`06_Integracao_Trapezio_Simpson`](06_Integracao_Trapezio_Simpson) | 6.3 e 6.4 Integração numérica | Energia gerada por um painel solar num dia | Trapézio e Simpson 1/3 compostos | ordens observadas 2 e 4; $`E = 2296{,}47`$ Wh |
| [`07_Euler_RK4_Resfriamento`](07_Euler_RK4_Resfriamento) | 7.3 EDOs: passo único | Resfriamento de Newton com solução exata | Euler e Runge-Kutta de 4ª ordem | ordens observadas 1,01 e 4,06 |
| [`08_RK4_Sistema_Massa_Mola`](08_RK4_Sistema_Massa_Mola) | 7.6 Sistemas de EDOs | Oscilador massa-mola-amortecedor | RK4 para sistemas | ordem observada 3,98; erro de $`1{,}8\times10^{-6}`$ m com $`h = 0{,}1`$ s |
| [`09_Liebmann_Placa_Laplace`](09_Liebmann_Placa_Laplace) | 8.4 a 8.6 EDPs elípticas | Temperatura numa placa com borda fria ou isolada | Liebmann (Gauss-Seidel com sobre-relaxação), Dirichlet e Neumann | $`\lambda^* = 1{,}73`$: 72 varreduras contra 563; centro a 25 °C (exato) |
| [`10_Resfriamento_Transformador`](10_Resfriamento_Transformador) | 5, 6 e 7 juntos | Transformador desligado: ensaio, resfriamento e energia | Regressão + RK4 + trapézio e Simpson | Simpson a 0,1 J do balanço de energia (2,86 MJ) |

## Onde está cada método

| Método | Arquivo | Rotina |
|---|---|---|
| Razão áurea | `01_Razao_Aurea_Isolamento/razao_aurea.f90` | programa principal (funções `perda`, `custo`) |
| Aclive máximo e gradiente conjugado | `02_Gradiente_Conjugado_Molas/gradiente_conjugado.f90` | `minimizar(metodo, x, contador)` |
| SIMPLEX | `03_Simplex_Producao/simplex.f90` | `coluna_que_entra`, `linha_que_sai`, `pivotear` |
| Regressão linear | `04_Regressao_Minimos_Quadrados/regressao.f90` | `regressao_linear(np, x, y, a0, a1, r2)` |
| Polinômio de Newton | `05_Interpolacao_Newton_Spline/newton_diferencas.f90` | `polinomio_newton(g, x)` |
| Spline cúbica natural | `05_Interpolacao_Newton_Spline/spline_cubica.f90` | `spline(x)`, `derivada_spline(k, x)` |
| Algoritmo de Thomas | `05_Interpolacao_Newton_Spline/spline_cubica.f90` | `thomas(m, a, b, c, d, x)` |
| Trapézio e Simpson 1/3 | `06_Integracao_Trapezio_Simpson/integracao.f90` | `trapezio(n, dx, v)`, `simpson(n, dx, v)` |
| Euler e RK4 (uma EDO) | `07_Euler_RK4_Resfriamento/rk4_resfriamento.f90` | `passo_euler(y, dt)`, `passo_rk4(y, dt)` |
| RK4 para sistemas de EDOs | `08_RK4_Sistema_Massa_Mola/rk4_massa_mola.f90` | `passo_rk4(y, h)` com `derivadas(y, dy)` |
| Liebmann (Laplace 2D) | `09_Liebmann_Placa_Laplace/liebmann.f90` | `resolver(caso, lambda, contador)` |

## Requisitos

- **Compilador Fortran 90**, testado com o `gfortran`. No Windows, o `gfortran` vem com o MinGW-w64 ou com o MSYS2; no Linux, `sudo apt install gfortran`. Os programas não usam nenhuma biblioteca externa.
- **Python 3 com matplotlib**, só para os `graficos.py` (`pip install matplotlib`).

## Como compilar e executar

Cada programa é executado **de dentro da sua pasta**, porque os caminhos `inputs/` e `outputs/` são relativos a ela. A pasta `outputs/` já vem no repositório; se ela for apagada, crie-a de novo antes de rodar.

Linux:

```bash
cd Extras/Fortran/07_Euler_RK4_Resfriamento
gfortran -Wall rk4_resfriamento.f90 -o rk4_resfriamento
./rk4_resfriamento
python3 graficos.py
```

Windows (PowerShell):

```powershell
cd Extras\Fortran\07_Euler_RK4_Resfriamento
gfortran -Wall rk4_resfriamento.f90 -o rk4_resfriamento.exe
.\rk4_resfriamento.exe
python graficos.py
```

O comando de cada programa está na seção "Procedimentos de execução" do README da pasta.

## Convenções de código

- `implicit none` em todos os programas: toda variável precisa ser declarada, e um nome digitado errado vira erro de compilação, em vez de uma variável nova silenciosa.
- Reais em dupla precisão (`real*8`), com literais `d0` (`2.0d0`, e não `2.0`) e sem divisões entre inteiros nas fórmulas (`h/6.0d0`, e não `1/6*h`).
- Constantes do problema como `parameter`, no início do programa, com unidade em comentário.
- Rotinas depois do `contains`; o método numérico fica separado do modelo físico (por exemplo, `derivadas` e `passo_rk4`), para trocar de problema sem mexer no método.
- Acumuladores e condições iniciais **antes** dos laços; arquivos abertos uma vez, antes do laço de escrita, e fechados depois dele.
- Número de passos com `nint(tf/h)`, que arredonda, em vez de `int`, que trunca; instantes calculados como `i*h`, sem somar `h` a cada passo.
- Todo resultado é conferido com uma referência (solução exata, outro método ou o programa equivalente em Python), na seção de validação de cada README.

## Bibliografia geral

- CHAPMAN, Stephen J. *Fortran 95/2003 for scientists and engineers*. 3. ed. Boston: McGraw-Hill, 2008.
- CHAPRA, Steven C.; CANALE, Raymond P. *Métodos numéricos para engenharia*. 5. ed. São Paulo: McGraw-Hill, 2008.
- FREE SOFTWARE FOUNDATION. *Using GNU Fortran*. Disponível em: <https://gcc.gnu.org/onlinedocs/gfortran/>. Acesso em: 10 dez. 2026.
