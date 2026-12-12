# Fortran 01 - Razão Áurea: Espessura Ótima de Isolamento Térmico

> Versão em Fortran do método da razão áurea, aplicada **ao mesmo problema** da [Atividade Prática 07](../../../Atividades_Praticas/07_Otimizacao_Isolamento_Termico/) (Python). Serve de validação cruzada: duas linguagens, o mesmo algoritmo, os mesmos números.

## 1. Resumo operacional

Uma tubulação a $`T_i = 180`$ °C perde calor para o ambiente a $`T_\infty = 40`$ °C. Mais isolante reduz a perda (custo da energia, $`C_E`$), mas custa mais ($`C_I`$). O programa encontra a espessura $`e`$ que minimiza $`C(e) = C_E(e) + C_I(e)`$ em $`[0;\ 0{,}12]`$ m pela razão áurea, sem usar derivadas. Os dados (raio, condutividade, preços etc.) são os da Tabela 1 da Atividade 07.

## 2. Fundamentação matemática

Perda de calor por metro de tubo (resistências de condução no isolante e de convecção em série) e custo total:

```math
q'(e) = \frac{T_i - T_\infty}{\dfrac{\ln[(r_1+e)/r_1]}{2\pi k} + \dfrac{1}{2\pi h (r_1+e)}}, \qquad
C(e) = p_E\,\frac{L\,q'(e)\,t}{1000} + c_I\,\pi L\left[(r_1+e)^2 - r_1^2\right]
```

**Razão áurea.** Dois pontos internos $`x_1 = b - \tau(b-a)`$ e $`x_2 = a + \tau(b-a)`$, com $`\tau = (\sqrt5 - 1)/2 \approx 0{,}618034`$. Como $`\tau^2 = 1 - \tau`$, depois de descartar um pedaço do intervalo, um dos pontos antigos cai exatamente na posição de um dos novos. Assim, **cada iteração custa uma única avaliação de $`C`$** e reduz o intervalo pelo fator $`\tau`$: depois de $`m`$ iterações, $`b - a = 0{,}12\,\tau^m`$.

## 3. Algoritmo implementado

1. $`a = 0`$, $`b = 0{,}12`$; calcula $`x_1, x_2`$, $`f_1 = C(x_1)`$ e $`f_2 = C(x_2)`$ (2 avaliações).
2. Enquanto $`b - a > 10^{-6}`$ m e iterações < 200:
   - se $`f_1 > f_2`$, o mínimo está em $`[x_1, b]`$: `a = x1`, `x1 = x2`, `f1 = f2`, novo `x2` e `f2`;
   - senão, o mínimo está em $`[a, x_2]`$: `b = x2`, `x2 = x1`, `f2 = f1`, novo `x1` e `f1`.
3. Resultado: $`e^* = (a+b)/2`$ e $`C(e^*)`$ (mais 1 avaliação). Se parar pelo limite de iterações, o programa avisa que **não** convergiu.

A ordem das atribuições importa: `x2 = x1` precisa vir **antes** de recalcular `x1`; senão, o ponto reaproveitado se perde.

## 4. Organização da pasta

```
01_Razao_Aurea_Isolamento/
├── README.md               Este arquivo
├── razao_aurea.f90         Programa principal (Fortran 90)
├── graficos.py             Figura a partir das saídas (Python + matplotlib)
└── outputs/
    ├── resultados.txt      Conferência de q'(0) e tabela iteração a iteração
    ├── convergencia.dat    iteração, largura b - a [m]
    └── convergencia.png    Figura da seção 9
```

## 5. Dicionário de variáveis

| Variável no código | Significado | Unidade | Tipo |
|---|---|---|---|
| `r1`, `comp` | raio externo do tubo $`r_1`$ e comprimento $`L`$ | m | `real*8, parameter` |
| `ti`, `tinf` | temperatura na interface e ambiente | °C | `real*8, parameter` |
| `kiso`, `hconv` | condutividade do isolante e coeficiente de convecção | W/(m·K), W/(m²·K) | `real*8, parameter` |
| `tempo`, `pe`, `ci` | tempo de operação, preço da energia e custo do isolante | h, R\$/kWh, R\$/m³ | `real*8, parameter` |
| `emin`, `emax`, `tol`, `maxit` | intervalo inicial, largura final e limite de iterações | m, m, m, - | `real*8`/`integer, parameter` |
| `tau` | razão áurea $`(\sqrt5-1)/2`$ | - | `real*8` |
| `a`, `b` | extremos do intervalo de busca | m | `real*8` |
| `x1`, `x2`, `f1`, `f2` | pontos internos e valores de $`C`$ neles | m, R\$ | `real*8` |
| `eotimo`, `cotimo` | espessura ótima e custo mínimo | m, R\$ | `real*8` |
| `it`, `naval` | iterações e avaliações de $`C`$ | - | `integer` |
| `perda(e)`, `custo(e)` | $`q'(e)`$ e $`C(e)`$ | W/m, R\$ | funções `real*8` |

## 6. Dependências e bibliotecas

- `razao_aurea.f90`: compilador Fortran 90 (testado com o `gfortran`). Só funções intrínsecas (`log`, `sqrt`, `atan`).
- `graficos.py`: Python 3 e **matplotlib** (`pip install matplotlib`), só para a figura.

## 7. Entradas e saídas (I/O)

- **Entradas:** nenhuma; os dados da Tabela 1 estão nas constantes do início do programa.
- **Saídas:** os arquivos de `outputs/` listados na seção 4. Na tela, $`e^*`$, $`C(e^*)`$, iterações e avaliações.

## 8. Procedimentos de execução

```bash
cd Extras/Fortran/01_Razao_Aurea_Isolamento
gfortran -Wall razao_aurea.f90 -o razao_aurea
./razao_aurea                  # Windows (PowerShell): .\razao_aurea.exe
python graficos.py             # gera outputs/convergencia.png
```

## 9. Resultados

Espessura ótima $`e^* = 0{,}07206441`$ m (72,06 mm), custo mínimo R\$ 21 827,17, em 25 iterações e 28 avaliações de $`C`$. Em escala logarítmica, a largura $`b - a`$ cai em linha reta, com o mesmo fator $`\tau`$ por iteração:

![Convergência da razão áurea](outputs/convergencia.png)

## 10. Validação metodológica

| Grandeza | Fortran | Python (Atividade 07) |
|---|---|---|
| $`q'(0)`$ (conferência sem isolante) | 422,2301 W/m | 422,2301 W/m |
| $`e^*`$ | 0,07206441 m | 0,07206441 m |
| $`C(e^*)`$ | R\$ 21 827,17 | R\$ 21 827,17 |
| iterações / avaliações de $`C`$ | 25 / 28 | 25 / 28 |

- **Conferência física:** sem isolante, $`q'(0) = (T_i - T_\infty)\,2\pi h\,r_1 = 422{,}2301`$ W/m, valor impresso no início de `resultados.txt`.
- **Validação cruzada:** a tabela de iterações de `outputs/resultados.txt` coincide linha a linha com a da Atividade 07, em Python.
- **Teoria de convergência:** os pontos de `convergencia.dat` caem sobre a reta $`0{,}12\,\tau^k`$ (figura).

## 11. Bibliografia específica

- CHAPMAN, Stephen J. *Fortran 95/2003 for scientists and engineers*. 3. ed. Boston: McGraw-Hill, 2008.
- CHAPRA, Steven C.; CANALE, Raymond P. *Métodos numéricos para engenharia*. 5. ed. São Paulo: McGraw-Hill, 2008. (Otimização unidimensional: busca da razão áurea.)
- INCROPERA, Frank P. et al. *Fundamentos de transferência de calor e de massa*. 6. ed. Rio de Janeiro: LTC, 2008. (Resistências térmicas em geometria cilíndrica.)
