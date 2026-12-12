# Fortran 02 - Gradiente Conjugado x Aclive Máximo: Equilíbrio de um Sistema de Molas

> Complementa o [PPC 4](../../../PPC_04_Aclive_Maximo_Barra/) (aclive máximo em Python) com o método dos **gradientes conjugados**, que resolve a mesma classe de problemas em muito menos iterações. O problema físico é o de molas da [Atividade Prática 06](../../../Atividades_Praticas/06_Inversao_Matricial_LU/), visto agora como otimização.

## 1. Resumo operacional

Três blocos estão ligados em série a uma parede por três molas ($`k_1 = 50`$, $`k_2 = 5`$ e $`k_3 = 2`$ N/mm), e uma força $`F = 10`$ N puxa o último bloco. A posição de equilíbrio é a que **minimiza a energia potencial total**

```math
\Pi(\mathbf{x}) = \tfrac12\,\mathbf{x}^T K\,\mathbf{x} - \mathbf{f}^T\mathbf{x},
```

em que $`\mathbf{x}`$ são os deslocamentos dos blocos, $`K`$ é a matriz de rigidez e $`\mathbf{f}`$ é o vetor de forças. O programa minimiza $`\Pi`$ por dois métodos, o aclive máximo e o gradiente conjugado de Fletcher-Reeves, e compara o número de iterações de cada um até o gradiente ficar menor que $`10^{-8}`$ N.

## 2. Fundamentação matemática

**Otimização e sistemas lineares.** O gradiente de $`\Pi`$ é $`\mathbf{g} = K\mathbf{x} - \mathbf{f}`$. No mínimo, $`\mathbf{g} = 0`$, ou seja, $`K\mathbf{x} = \mathbf{f}`$: minimizar $`\Pi`$ é resolver o sistema de equilíbrio. Como $`K`$ é simétrica e positiva definida, o mínimo existe e é único.

```math
K = \begin{bmatrix} k_1 + k_2 & -k_2 & 0 \\ -k_2 & k_2 + k_3 & -k_3 \\ 0 & -k_3 & k_3 \end{bmatrix}
  = \begin{bmatrix} 55 & -5 & 0 \\ -5 & 7 & -2 \\ 0 & -2 & 2 \end{bmatrix}\ \text{N/mm},
\qquad \mathbf{f} = \begin{bmatrix} 0 \\ 0 \\ 10 \end{bmatrix}\ \text{N}
```

**Solução exata.** Em série, cada mola transmite a mesma força $`F`$ e alonga $`F/k_i`$. Então $`x_1 = F/k_1 = 0{,}2`$ mm, $`x_2 = x_1 + F/k_2 = 2{,}2`$ mm e $`x_3 = x_2 + F/k_3 = 7{,}2`$ mm, com $`\Pi^* = -\tfrac12\,\mathbf{f}^T\mathbf{x} = -36`$ N·mm.

**Busca em linha com passo ótimo.** A partir de $`\mathbf{x}`$, anda-se na direção $`\mathbf{d}`$: $`\mathbf{x} \leftarrow \mathbf{x} + \alpha\,\mathbf{d}`$. Para uma função quadrática, o $`\alpha`$ que minimiza $`\Pi`$ ao longo de $`\mathbf{d}`$ tem fórmula fechada:

```math
\alpha = \frac{\mathbf{g}^T\mathbf{g}}{\mathbf{d}^T K\,\mathbf{d}}, \qquad \mathbf{g} \leftarrow \mathbf{g} + \alpha\,K\mathbf{d}.
```

**A diferença entre os métodos está na direção seguinte:** $`\mathbf{d} \leftarrow -\mathbf{g} + \beta\,\mathbf{d}`$.

- **Aclive máximo:** $`\beta = 0`$. A direção é sempre $`-\mathbf{g}`$, e duas direções seguidas são perpendiculares, o que gera o "zigue-zague". O número de iterações cresce com o número de condição de $`K`$ (aqui, $`\lambda_{max}/\lambda_{min} = 55{,}5/1{,}24 \approx 45`$).
- **Gradiente conjugado (Fletcher-Reeves):** $`\beta = \mathbf{g}_{novo}^T\mathbf{g}_{novo} / \mathbf{g}^T\mathbf{g}`$. As direções ficam conjugadas em relação a $`K`$ ($`\mathbf{d}_i^T K\,\mathbf{d}_j = 0`$), e cada passo não desfaz o progresso dos anteriores. Em aritmética exata, o método chega ao mínimo em no máximo $`n`$ iterações ($`n = 3`$ aqui).

## 3. Algoritmo implementado

O código usa **uma única rotina** para os dois métodos (`minimizar`), que só muda o valor de $`\beta`$:

1. $`\mathbf{x} = 0`$ (blocos em repouso), $`\mathbf{g} = -\mathbf{f}`$, $`\mathbf{d} = -\mathbf{g}`$.
2. Enquanto $`\|\mathbf{g}\| > 10^{-8}`$ N (e iterações < 10 000):
   1. $`K\mathbf{d}`$ e $`\alpha = \mathbf{g}^T\mathbf{g} / \mathbf{d}^T K\mathbf{d}`$;
   2. $`\mathbf{x} \leftarrow \mathbf{x} + \alpha\mathbf{d}`$ e $`\mathbf{g} \leftarrow \mathbf{g} + \alpha K\mathbf{d}`$ (o gradiente é atualizado sem recalcular $`K\mathbf{x} - \mathbf{f}`$);
   3. $`\beta = 0`$ (aclive) ou $`\beta = \mathbf{g}_{novo}^T\mathbf{g}_{novo} / \mathbf{g}^T\mathbf{g}`$ (conjugado);
   4. $`\mathbf{d} \leftarrow -\mathbf{g} + \beta\mathbf{d}`$.
3. Grava a cada iteração $`\|\mathbf{g}\|`$ e $`x_3`$, para os gráficos.

## 4. Organização da pasta

```
02_Gradiente_Conjugado_Molas/
├── README.md                     Este arquivo
├── gradiente_conjugado.f90       Programa principal (Fortran 90)
├── graficos.py                   Figura a partir das saídas (Python + matplotlib)
└── outputs/
    ├── resultados.txt            Matriz, solução exata e resultado de cada método
    ├── historico_aclive.dat      iteração, ‖g‖ [N], x3 [mm] (aclive máximo)
    ├── historico_conjugado.dat   iteração, ‖g‖ [N], x3 [mm] (gradiente conjugado)
    └── convergencia.png          Figura da seção 9
```

## 5. Dicionário de variáveis

| Variável no código | Significado | Unidade | Tipo |
|---|---|---|---|
| `n_blocos` | número de incógnitas (blocos) | - | `integer, parameter` |
| `k_mola1`, `k_mola2`, `k_mola3` | rigidez das molas $`k_1, k_2, k_3`$ | N/mm | `real*8, parameter` |
| `forca_externa` | força $`F`$ no bloco 3 | N | `real*8, parameter` |
| `tolerancia`, `max_iteracoes` | critério de parada em $`\|\mathbf{g}\|`$ e limite de iterações | N, - | `real*8`/`integer, parameter` |
| `rigidez(i,j)` | matriz de rigidez $`K`$ | N/mm | `real*8`, matriz 3×3 |
| `forcas(i)` | vetor de forças $`\mathbf{f}`$ | N | `real*8`, vetor(3) |
| `deslocamento(i)`, `deslocamento_exato(i)` | $`\mathbf{x}`$ obtido e exato | mm | `real*8`, vetor(3) |
| `erro_maximo` | $`\max_i \lvert x_i - x_i^{exato}\rvert`$ | mm | `real*8` |
| `iteracoes(m)`, `contador` | iterações de cada método e do método atual | - | `integer` |
| `gradiente`, `direcao`, `k_vezes_direcao` | $`\mathbf{g}`$, $`\mathbf{d}`$ e $`K\mathbf{d}`$ (em `minimizar`) | N, mm, N | `real*8`, vetor(3) |
| `alfa`, `beta` | passo ótimo e peso da direção anterior | mm/N, - | `real*8` |
| `g_quadrado`, `g_quadrado_novo` | $`\mathbf{g}^T\mathbf{g}`$ antes e depois do passo | N² | `real*8` |
| `produto_matriz_vetor`, `produto_escalar` | $`K\mathbf{v}`$ e $`\mathbf{u}\cdot\mathbf{v}`$ | - | sub-rotina, função `real*8` |
| `energia_potencial(x)` | $`\Pi(\mathbf{x})`$ | N·mm | função `real*8` |

## 6. Dependências e bibliotecas

- `gradiente_conjugado.f90`: compilador Fortran 90 (testado com o `gfortran`). Nenhuma biblioteca externa; produtos de matriz e vetor estão escritos no próprio código.
- `graficos.py`: Python 3 e **matplotlib** (`pip install matplotlib`), só para a figura.

## 7. Entradas e saídas (I/O)

- **Entradas:** nenhuma; os dados estão nas constantes do início do programa.
- **Saídas:** os arquivos de `outputs/` listados na seção 4. Na tela, o número de iterações de cada método.

## 8. Procedimentos de execução

```bash
cd Extras/Fortran/02_Gradiente_Conjugado_Molas
gfortran -Wall gradiente_conjugado.f90 -o gradiente_conjugado
./gradiente_conjugado          # Windows (PowerShell): .\gradiente_conjugado.exe
python graficos.py             # gera outputs/convergencia.png
```

Rode de dentro da pasta: os caminhos `outputs/...` são relativos a ela.

## 9. Resultados

| Método | Iterações | $`\mathbf{x}`$ [mm] | $`\max\lvert\mathbf{x} - \mathbf{x}^{exato}\rvert`$ [mm] | $`\Pi`$ [N·mm] |
|---|---|---|---|---|
| Aclive máximo | 229 | (0,200000; 2,200000; 7,200000) | $`6{,}8\times10^{-9}`$ | −36,000000 |
| Gradiente conjugado | **3** | (0,200000; 2,200000; 7,200000) | 0 (no arredondamento) | −36,000000 |

O gradiente conjugado chega à solução em $`n = 3`$ iterações, como a teoria prevê, e é 76 vezes mais rápido que o aclive máximo aqui. O aclive faz o zigue-zague típico: a norma do gradiente oscila de uma iteração para a outra e cai devagar (painel a). Na curva do bloco 3 (painel b), o aclive se aproxima de 7,2 mm aos poucos; o conjugado chega na terceira iteração.

![Convergência dos dois métodos](outputs/convergencia.png)

No gradiente conjugado, $`\|\mathbf{g}\|`$ não diminui a cada iteração (fica em 10 N nas duas primeiras). O que diminui de forma garantida é o erro medido na "norma da energia", $`\sqrt{\mathbf{e}^T K\,\mathbf{e}}`$. Por isso o critério de parada não pode exigir que $`\|\mathbf{g}\|`$ caia a cada passo.

## 10. Validação metodológica

- **Solução exata:** os dois métodos reproduzem $`\mathbf{x} = (0{,}2;\ 2{,}2;\ 7{,}2)`$ mm, deduzidos à mão pelo equilíbrio de molas em série, com erro menor que $`10^{-8}`$ mm.
- **Conferência independente:** `numpy.linalg.solve(K, f)` dá o mesmo $`\mathbf{x}`$, e $`\Pi^* = -36`$ N·mm, como na teoria.
- **Teoria de convergência:** o gradiente conjugado terminou em exatamente $`n = 3`$ iterações. O número de condição de $`K`$ ($`\approx 45`$, pelos autovalores 1,24; 7,24 e 55,52) explica as 229 iterações do aclive.

## 11. Bibliografia específica

- CHAPMAN, Stephen J. *Fortran 95/2003 for scientists and engineers*. 3. ed. Boston: McGraw-Hill, 2008.
- CHAPRA, Steven C.; CANALE, Raymond P. *Métodos numéricos para engenharia*. 5. ed. São Paulo: McGraw-Hill, 2008. (Otimização multidimensional sem restrições: aclive máximo, gradientes conjugados e método de Fletcher-Reeves.)
- SHEWCHUK, Jonathan R. *An introduction to the conjugate gradient method without the agonizing pain*. Pittsburgh: Carnegie Mellon University, 1994.
